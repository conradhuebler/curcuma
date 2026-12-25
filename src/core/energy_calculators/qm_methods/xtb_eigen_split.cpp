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
 *   A = L^-1 F L^-T          two triangular products, L^-1 is made once per geometry
 *   A = Q T Q^T, T = Z e Z^T LAPACK sytrd, stedc
 *   C = L^-T Q Z             the columns with electrons only, Q as blocks I - V T V^T
 *   P = C f C^T              upper triangle, mirrored
 * The other orbitals are made on demand (completeOrbitals), W by weightedDensity(). In FP32 iterations every step is FP32.
 */

#include "xtb_native.h"
#include "xtb_eigen_split.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <type_traits>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(EIGEN_USE_BLAS) || defined(USE_BLAS) || defined(USE_MKL)
#define CURCUMA_EIGEN_SPLIT 1
extern "C" {
void dtrtri_(const char* uplo, const char* diag, const int* n, double* a, const int* lda, int* info);
#define CURCUMA_LAPACK(p, T) \
    void p##sytrd_(const char* uplo, const int* n, T* a, const int* lda, T* d, T* e, T* tau, T* work, const int* lwork, int* info); \
    void p##stedc_(const char* compz, const int* n, T* d, T* e, T* z, const int* ldz, T* work, const int* lwork, int* iwork, const int* liwork, int* info); \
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

/// Z <- Q Z on m columns, Q = H(0) H(1) .. of sytrd('L'): vector i starts with 1 in row i + 1, the rest is below the subdiagonal of A.
template <class T> bool applyQ(const Mat<T>& A, const std::vector<T>& tau, T* Z, int m)
{
    const int n = static_cast<int>(A.rows()), k = n - 1, nb = 128;
    if (m <= 0) return true;
    Mat<T> V(k, nb), H(nb, nb), W(nb, m), HW(nb, m);
    Packed<T> pv, ph;
    for (int i0 = (k - 1) / nb * nb; i0 >= 0; i0 -= nb) {
        const int b = std::min(nb, k - i0), r = k - i0;
        T* v = V.data();
        for (int j = 0; j < b; ++j, v += r) {
            std::fill(v, v + j, T(0));
            v[j] = T(1);
            if (r > j + 1) std::memcpy(v + j + 1, &A(i0 + j + 2, i0 + j), sizeof(T) * (r - j - 1));
        }
        H.setZero();
        if constexpr (std::is_same_v<T, double>) dlarft_("F", "C", &r, &b, V.data(), &r, tau.data() + i0, H.data(), &nb);
        else slarft_("F", "C", &r, &b, V.data(), &r, tau.data() + i0, H.data(), &nb);
        T* z = Z + i0 + 1;
        if (!pv.set(V.data(), r, true, b, r, run) || !pv.multiply(z, n, false, m, W.data(), nb, run)) return false;
        if (!ph.set(H.data(), nb, false, b, b, run) || !ph.multiply(W.data(), nb, false, m, HW.data(), nb, run)) return false;
        if (!pv.set(V.data(), r, false, r, b, run) || !pv.multiply(HW.data(), nb, false, m, z, n, run, false, T(-1), true)) return false;
    }
    return true;
}

/// Upper triangle of C diag(w) C^T for the first m columns, both triangles to out.
template <class T, class Out> bool weightedSquare(const Mat<T>& C, int m, const Eigen::VectorXd& w, Out& out)
{
    const int n = static_cast<int>(C.rows());
    Mat<T> Cw(n, m), U(n, n);
    onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) Cw.col(j) = static_cast<T>(w(j)) * C.col(j); });
    Packed<T> p;
    if (!p.set(Cw.data(), n, false, n, m, run) || !p.multiply(C.data(), n, true, n, U.data(), n, run, true)) return false;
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
    static const int min_nao = [] { const char* e = std::getenv("CURCUMA_SPLIT_MIN_NAO"); return e ? std::atoi(e) : 100; }();
    return m_basis.nao >= std::max(2, min_nao) && avx512::available<double>() && !m_pbc && !openShell() && !m_pseudo_cpu
        && m_eigensolver != "native" && m_eigensolver != "dnc" && m_eigensolver != "lobpcg" && m_eigensolver != "purify"
        && m_X.rows() == m_basis.nao;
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
    // A = L^-1 (L^-1 F)^T; F is symmetric, row-major = column-major
    p.A.resize(n, n);
    p.Z.resize(n, n);
    const T* f = nullptr;
    if constexpr (std::is_same_v<T, double>) f = F.data();
    else {
        onThreads([&](int tid, int nth) { for (int j = tid; j < n; j += nth) for (int i = 0; i < n; ++i) p.A(i, j) = static_cast<float>(F(j, i)); });
        f = p.A.data();
    }
    if (!p.inv.multiply(f, n, false, n, p.Z.data(), n, run, false, T(1), false, Shape::Lower)
        || !p.inv.multiply(p.Z.data(), n, true, n, p.A.data(), n, run, true, T(1), false, Shape::Lower)) return false;
    mirrorUpper(p.A, p.A);
    m_t_xfx += since(t);

    std::vector<T> e(n), d(n);
    p.tau.assign(n, T(0));
    int lwork = 1 + 4 * n + n * n, liwork = 3 + 5 * n;
    if (p.work.size() < static_cast<std::size_t>(lwork)) p.work.resize(lwork);
    if (s.iwork.size() < static_cast<std::size_t>(liwork)) s.iwork.resize(liwork);
    placed([&] {
        if constexpr (std::is_same_v<T, double>) dsytrd_("L", &n, p.A.data(), &n, d.data(), e.data(), p.tau.data(), p.work.data(), &lwork, &info);
        else ssytrd_("L", &n, p.A.data(), &n, d.data(), e.data(), p.tau.data(), p.work.data(), &lwork, &info);
    });
    if (info != 0) return false;
    if constexpr (std::is_same_v<T, double>) dstedc_("I", &n, d.data(), e.data(), p.Z.data(), &n, p.work.data(), &lwork, s.iwork.data(), &liwork, &info);
    else sstedc_("I", &n, d.data(), e.data(), p.Z.data(), &n, p.work.data(), &lwork, s.iwork.data(), &liwork, &info);
    if (info != 0) return false;
    m_t_diag += since(t);

    Vector eps(n);
    for (int i = 0; i < n; ++i) eps(i) = d[i];
    Eigen::VectorXd occ;
    int m = 0;
    occupationsFromEps(eps, occ, m);
    if (m <= 0) return false;
    p.C.resize(n, m);
    if (!applyQ(p.A, p.tau, p.Z.data(), m) || !p.inv_t.multiply(p.Z.data(), n, false, m, p.C.data(), n, run, false, T(1), false, Shape::Upper)) return false;
    m_t_back += since(t);

    if (!weightedSquare(p.C, m, occ, m_wfn.P)) return false;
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
    return m_eig_fp32 ? splitEigensolveT<float>(F, placed) : splitEigensolveT<double>(F, placed);
}

/// W = sum f eps c c^T of the last split eigensolve; false = there is none.
bool XTB::splitWeightedDensity(Matrix& W) const
{
    if (!m_split || !m_split->valid || m_split->pending_f) return false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    return weightedSquare(m_split->d.C, m_split->ncol, Eigen::VectorXd(m_wfn.focc.cwiseProduct(m_wfn.eps)), W);
}

/// All orbitals of the last split eigensolve to m_wfn.C and m_mo.
void XTB::completeOrbitals()
{
    if (!m_split || !m_split->pending) return;
    m_split->pending = false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    const auto form = [&](auto& p) {
        using T = typename std::decay_t<decltype(p.Z)>::Scalar;
        const int n = static_cast<int>(p.Z.rows()), m = m_split->ncol;
        Mat<T> C(n, n);
        C.leftCols(m) = p.C;
        if (m < n && (!applyQ(p.A, p.tau, p.Z.data() + static_cast<std::size_t>(m) * n, n - m)
                || !p.inv_t.multiply(p.Z.data() + static_cast<std::size_t>(m) * n, n, false, n - m, C.data() + static_cast<std::size_t>(m) * n, n, run, false, T(1), false, Shape::Upper)))
            throw std::bad_alloc();
        m_wfn.C = C.template cast<double>();
    };
    if (m_split->pending_f) form(m_split->f); else form(m_split->d);
    m_mo = m_wfn.C;
}

void XTB::splitNewOverlap() { m_split.reset(); }
void XTB::splitDrop() { if (m_split) m_split->pending = m_split->valid = false; }
#else
bool XTB::splitEigensolveAllowed() const { return false; }
bool XTB::splitEigensolve(const Matrix&, const std::function<void(const std::function<void()>&)>&) { return false; }
bool XTB::splitWeightedDensity(Matrix&) const { return false; }
void XTB::completeOrbitals() {}
void XTB::splitNewOverlap() {}
void XTB::splitDrop() {}
#endif

} // namespace curcuma::xtb
