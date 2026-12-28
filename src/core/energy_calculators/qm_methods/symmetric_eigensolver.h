/*
 * <Symmetric eigenproblems in parts, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). F C = S C eps with S = L L^T, or A C = C eps, for processors with own matrix products (avx512_product.h):
 *   A = L^-1 F L^-T          load(), standardForm(): two triangular products
 *   A = Q T Q^T              reduce(), avx512_tridiagonal.h
 *   T = Z e Z^T              vectors(), avx512_divide_conquer.h, only the wanted columns
 *   C = (L^-T) Q Z           orbitals(), Q as blocks I - V T V^T
 *   P = C f C^T              weightedSquare(): upper triangle, mirrored
 * Nothing here knows a method: matrices go in, matrices come out. Users: native GFN1/GFN2 (xtb_eigen_split.cpp, FP64 and FP32) and
 * eigsolver::solveSymmetric (HF/DFT, NDDO, EHT). The threads are those of the next OpenMP region, the caller sets their number.
 */
#pragma once

#include "avx512_divide_conquer.h"
#include "avx512_product.h"
#include "avx512_tridiagonal.h"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <atomic>
#include <cstring>
#include <type_traits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(CURCUMA_AVX512_KERNEL) && (defined(EIGEN_USE_BLAS) || defined(USE_BLAS) || defined(USE_MKL))
#define CURCUMA_SYMMETRIC_EIGENSOLVER 1
extern "C" {
#define CURCUMA_LAPACK(p, T) \
    void p##larft_(const char* direct, const char* storev, const int* n, const int* k, const T* v, const int* ldv, const T* tau, T* t, const int* ldt);
CURCUMA_LAPACK(d, double)
CURCUMA_LAPACK(s, float)
#undef CURCUMA_LAPACK
}

namespace curcuma::eig {

template <class T> using Mat = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
using avx512::Packed;
using avx512::Shape;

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
inline const auto run = [](auto&& f) { onThreads(f); };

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

template <class T> class SymmetricSolver {
public:
    Packed<T> inv, inv_t;   // L^-1 and L^-T
    Packed<T> left;         // workspace of the density
    bool ready = false;     // inv and inv_t are set
    Mat<T> A, Z, C;         // Householder vectors; workspace n x n; the orbitals
    Mat<T> Y, W, HW;        // workspace, kept: new pages in every iteration cost time
    std::vector<T> tau, d, e;   // tridiagonal matrix
    std::vector<std::array<Packed<T>, 3>> blocks;   // applyQ: V^T, H, V of every block of Householder vectors

    /// L^-1, lower triangular with zeros above the diagonal.
    bool setInverseFactor(const Eigen::MatrixXd& Linv)
    {
        const int n = static_cast<int>(Linv.rows());
        const Mat<T> x = Linv.template cast<T>();
        return ready = inv.set(x.data(), n, false, n, n, run) && inv_t.set(x.data(), n, true, n, n, run);
    }
    /// Space for A (n x n, more rows than n).
    void resize(int n) { A.resize(avx512::paddedRows<T>(n), n); Z.resize(n, n); }
    /// A holds the lower triangle T of F with half the diagonal, F = T + T^T, and zeros above it. A = Y + Y^T with Y = L^-1 (L^-1 T)^T,
    /// n^3 operations instead of 4/3 n^3.
    bool standardForm()
    {
        const int n = static_cast<int>(A.cols()), lda = static_cast<int>(A.rows());
        if (!inv.multiply(A.data(), lda, false, n, Z.data(), n, run, false, T(1), false, Shape::Lower, Shape::Lower)
            || !inv.multiply(Z.data(), n, true, n, A.data(), lda, run, false, T(1), false, Shape::Lower, Shape::Upper)) return false;
        onThreads([&](int tid, int nth) {   // upper triangle of the sum; the lower one is only read
            const int nb = 64, count = (n + nb - 1) / nb;
            for (int bj = tid; bj < count; bj += nth)
                for (int bi = 0; bi <= bj; ++bi)
                    for (int j = bj * nb; j < std::min(n, (bj + 1) * nb); ++j)
                        for (int i = bi * nb; i < std::min(j + 1, (bi + 1) * nb); ++i) A(i, j) += A(j, i);
        });
        return true;
    }
    /// A = Q T Q^T from the upper triangle of A. parts > 0: bits independent of the number of threads, see reduceToTridiagonal().
    bool reduce(int parts = 0)
    {
        const int n = static_cast<int>(A.cols());
        d.assign(n, T(0));
        e.assign(n, T(0));
        tau.assign(n, T(0));
        return avx512::reduceToTridiagonal(n, A.data(), static_cast<int>(A.rows()), d.data(), e.data(), tau.data(), parts);
    }
    /// All eigenvalues, ascending, and the eigenvectors of T for the want lowest ones (in X, n x want); parts: as in reduce().
    template <class Values> bool vectors(int want, Values& eps, Mat<T>& X, int parts = 0)
    {
        static thread_local avx512::DivideConquer<T> dc;
        const int n = static_cast<int>(A.cols());
        std::vector<T> values = d;
        X.resize(n, want);
        if (!dc.solve(n, values.data(), e.data(), want, Z.data(), X.data(), parts)) return false;
        for (int i = 0; i < n; ++i) eps(i) = values[i];
        return true;
    }
    /// C = L^-T Q Y for the first m columns of Y.
    bool orbitals(int m)
    {
        const int n = static_cast<int>(A.cols());
        C.resize(n, m);
        return applyQ(Y.data(), m) && inv_t.multiply(Y.data(), n, false, m, C.data(), n, run, false, T(1), false, Shape::Upper);
    }
    /// Z <- Q Z on m columns of n rows, Q = H(0) H(1) .. of sytrd('L'): vector i starts with 1 in row i + 1, the rest is below the subdiagonal of A.
    /// Blocks Q = 1 - V H V^T: the factors first, one block per thread, then the products on all threads.
    bool applyQ(T* Z, int m)
    {
        const int n = static_cast<int>(A.cols()), k = n - 1, nb = 96, count = (k + nb - 1) / nb;
        if (m <= 0) return true;
        blocks.resize(count);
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
                    if (r > j + 1) std::memcpy(v + j + 1, &A(i0 + j + 2, i0 + j), sizeof(T) * (r - j - 1));
                }
                std::fill(H.begin(), H.end(), T(0));
                if constexpr (std::is_same_v<T, double>) dlarft_("F", "C", &r, &b, V.data(), &r, tau.data() + i0, H.data(), &nb);
                else slarft_("F", "C", &r, &b, V.data(), &r, tau.data() + i0, H.data(), &nb);
                auto& [vt, h, vn] = blocks[q];
                if (!vt.set(V.data(), r, true, b, r, alone) || !h.set(H.data(), nb, false, b, b, alone) || !vn.set(V.data(), r, false, r, b, alone)) ok = false;
            }
        });
        if (!ok) return false;
        W.resize(nb, m);
        HW.resize(nb, m);
        for (int q = count - 1; q >= 0; --q) {
            auto& [vt, h, vn] = blocks[q];
            T* z = Z + q * nb + 1;
            if (!vt.multiply(z, n, false, m, W.data(), nb, run) || !h.multiply(W.data(), nb, false, m, HW.data(), nb, run)
                || !vn.multiply(HW.data(), nb, false, m, z, n, run, false, T(-1), true)) return false;
        }
        return true;
    }
    /// Z = upper triangle of C diag(w) C^T for the first m columns; tiles: see Packed::multiply.
    bool upperSquare(int m, const Eigen::VectorXd& w, const unsigned char* tiles = nullptr)
    {
        const int n = static_cast<int>(C.rows());
        Mat<T>& Cw = Y;
        Z.resize(n, n);
        const bool given = w.size() == 0;   // C G is in Y already
        const bool twice = !given && (w.head(m).array() == 2.0).all();   // the usual density: factor 2 is exact, no weighted copy of C
        if (!twice && !given) {
            if (Cw.rows() != n || Cw.cols() < m) Cw.resize(n, m);
            onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) Cw.col(j) = static_cast<T>(w(j)) * C.col(j); });
        }
        return left.set(twice ? C.data() : Cw.data(), n, false, n, m, run)
            && left.multiply(C.data(), n, true, n, Z.data(), n, run, true, twice ? T(2) : T(1), false, Shape::Full, Shape::Full, tiles);
    }
    /// out = C diag(w) C^T, the whole matrix.
    template <class Out> bool weightedSquare(int m, const Eigen::VectorXd& w, Out& out)
    {
        if (!upperSquare(m, w)) return false;
        const int n = static_cast<int>(Z.rows());
        out.resize(n, n);
        mirrorUpper(Z, out);
        return true;
    }
};

} // namespace curcuma::eig
#endif
