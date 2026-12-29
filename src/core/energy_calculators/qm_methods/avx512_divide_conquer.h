/*
 * <Lowest eigenvectors of a symmetric tridiagonal matrix by divide and conquer, products with AVX-512>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). T is torn into 2, 4 or 8 parts, T = diag(T1, T2) + rho u u^T. The parts are solved by LAPACK stedc, one
 * thread each. A merge finds the eigenvalues of D + rho z z^T (secular equation) and multiplies its eigenvectors with those of the
 * halves. As in LAPACK laed0-laed3 (Gu and Eisenstat, SIAM J. Matrix Anal. Appl. 16, 172 (1995)), whose laed2 (deflation) and laed4 (one
 * root) are called here. Differences: roots and vectors on all threads, own products, and the last merge, the most expensive one,
 * makes only the eigenvectors that are wanted.
 *
 * Include only where LAPACK is linked.
 */
#pragma once

#include "avx512_product.h"

#ifdef CURCUMA_AVX512_KERNEL

#ifdef _OPENMP
#include <omp.h>
#endif

#include <vector>

extern "C" {
#define CURCUMA_LAPACK(p, T) \
    void p##stedc_(const char* compz, const int* n, T* d, T* e, T* z, const int* ldz, T* work, const int* lwork, int* iwork, const int* liwork, int* info); \
    void p##laed2_(int* k, const int* n, const int* n1, T* d, T* q, const int* ldq, int* indxq, T* rho, const T* z, T* dlamda, T* w, T* q2, int* indx, int* indxc, int* indxp, int* coltyp, int* info); \
    void p##laed4_(const int* n, const int* i, const T* d, const T* z, T* delta, const T* rho, T* dlam, int* info); \
    void p##lamrg_(const int* n1, const int* n2, const T* a, const int* dtrd1, const int* dtrd2, int* index);
CURCUMA_LAPACK(d, double)
CURCUMA_LAPACK(s, float)
#undef CURCUMA_LAPACK
}

namespace curcuma::avx512 {

template <class T> class DivideConquer {
public:
    /// Eigenvalues of the tridiagonal matrix (d, e) ascending to d, the eigenvectors of the want lowest to Z (n x want, n). e is kept.
    /// Q: workspace n x n. Runs on the threads of the next OpenMP region. false = LAPACK failure or no memory.
    /// slots: as parts of reduceToTridiagonal(), > 0 makes the bits independent of the number of threads.
    bool solve(int n, T* d, const T* e, int want, T* Q, T* Z, int slots = 0)
    {
        m_slots = slots;
        const int levels = n >= 400 ? 3 : n >= 200 ? 2 : n >= 100 ? 1 : 0, parts = 1 << levels;
        const std::size_t nn = static_cast<std::size_t>(n) * n;
        T* const Q2 = static_cast<T*>(m_q2.get(sizeof(T) * nn));
        T* const S = static_cast<T*>(m_s.get(sizeof(T) * static_cast<std::size_t>(n) * std::max(want, n / 2 + 1)));
        if (!Q2 || !S) return false;
        std::vector<int> b(parts + 1), order(n);
        for (int i = 0; i <= parts; ++i) b[i] = static_cast<int>(static_cast<std::int64_t>(n) * i / parts);
        for (int i = 1; i < parts; ++i) {
            const T a = std::fabs(e[b[i] - 1]);
            d[b[i] - 1] -= a;
            d[b[i]] -= a;
        }
        std::atomic<bool> ok { true };
        run([&](int id, int nth) {
            for (int j = id; j < n; j += nth) std::memset(Q + static_cast<std::size_t>(j) * n, 0, sizeof(T) * n);   // laed2 reads whole columns
        });
        const auto part = [&](int i) {
            const int m = b[i + 1] - b[i], lwork = 1 + 4 * m + m * m, liwork = 3 + 5 * m;
            std::vector<T> work(lwork), off(e + b[i], e + b[i] + m - 1);
            std::vector<int> iwork(liwork);
            off.push_back(T(0));
            int info = 0;
            T* q = Q + b[i] + static_cast<std::size_t>(b[i]) * n;
            if constexpr (sizeof(T) == 8) dstedc_("I", &m, d + b[i], off.data(), q, &n, work.data(), &lwork, iwork.data(), &liwork, &info);
            else sstedc_("I", &m, d + b[i], off.data(), q, &n, work.data(), &lwork, iwork.data(), &liwork, &info);
            if (info != 0) ok = false;
            for (int j = 0; j < m; ++j) order[b[i] + j] = j + 1;
        };
        if (parts == 1) part(0);
        // LAPACK is serial inside a parallel region. Fixed threads: MKL rounds differently on different threads, and with the next part
        // to the free thread two equal runs differed in the last digits
        else run([&](int id, int nth) { for (int i = id; i < parts; i += nth) part(i); });
        for (int s = 1; s < parts && ok; s *= 2)
            for (int i = 0; i < parts && ok; i += 2 * s) {
                const int lo = b[i], mid = b[i + s], hi = b[i + 2 * s];
                if (!merge(hi - lo, mid - lo, d + lo, Q + lo + static_cast<std::size_t>(lo) * n, n, order.data() + lo, e[mid - 1], Q2, S, 2 * s == parts ? want : hi - lo)) ok = false;
            }
        if (!ok) return false;
        const std::vector<T> x(d, d + n);
        for (int i = 0; i < n; ++i) d[i] = x[order[i] - 1];
        run([&](int id, int nth) {
            for (int i = id; i < want; i += nth) std::memcpy(Z + static_cast<std::size_t>(i) * n, Q + static_cast<std::size_t>(order[i] - 1) * n, sizeof(T) * n);
        });
        return true;
    }

private:
    Buffer m_q2, m_s;
    Packed<T> m_product;
    int m_slots = 0;

    template <class F> static void onThreads(F& f)
    {
#ifdef _OPENMP
#pragma omp parallel
        f(omp_get_thread_num(), omp_get_num_threads());
#else
        f(0, 1);
#endif
    }
    struct Run { template <class F> void operator()(F&& f) const { onThreads(f); } };
    static constexpr Run run {};

    /// The eigenproblem of two solved halves (n1 and n - n1) coupled by rho. Only the eigenvectors among the want lowest are made.
    bool merge(int n, int n1, T* d, T* Q, int ldq, int* order, T rho, T* Q2, T* S, int want)
    {
        const std::size_t ld = ldq;
        int K = 0, info = 0;
        std::vector<T> z(n), pole(n), w(n);
        std::vector<int> indx(n), indxc(n), indxp(n), type(std::max(4, n));
        for (int j = 0; j < n1; ++j) z[j] = Q[n1 - 1 + j * ld];
        for (int j = n1; j < n; ++j) z[j] = Q[n1 + j * ld];
        if constexpr (sizeof(T) == 8) dlaed2_(&K, &n, &n1, d, Q, &ldq, order, &rho, z.data(), pole.data(), w.data(), Q2, indx.data(), indxc.data(), indxp.data(), type.data(), &info);
        else slaed2_(&K, &n, &n1, d, Q, &ldq, order, &rho, z.data(), pole.data(), w.data(), Q2, indx.data(), indxc.data(), indxp.data(), type.data(), &info);
        if (info != 0) return false;
        if (K == 0) {
            for (int i = 0; i < n; ++i) order[i] = i + 1;
            return true;
        }
        // roots; column j of Q = distances of root j from the poles
        std::atomic<bool> ok { true };
        run([&](int id, int nth) {
            for (int j = id; j < K; j += nth) {
                const int one = j + 1;
                int bad = 0;
                if constexpr (sizeof(T) == 8) dlaed4_(&K, &one, pole.data(), w.data(), Q + j * ld, &rho, d + j, &bad);
                else slaed4_(&K, &one, pole.data(), w.data(), Q + j * ld, &rho, d + j, &bad);
                if (bad != 0) ok = false;
            }
        });
        if (!ok) return false;
        const int rest = n - K, up = 1, down = -1;
        if constexpr (sizeof(T) == 8) dlamrg_(&K, &rest, d, &up, &down, order);
        else slamrg_(&K, &rest, d, &up, &down, order);
        const int made = static_cast<int>(std::count_if(order, order + want, [&](int i) { return i <= K; }));
        // eigenvectors of D + rho z z^T, rows in the order of Q2
        if (K == 1) S[0] = T(1);
        else if (K == 2) {
            for (int j = 0; j < made; ++j)
                for (int i = 0; i < 2; ++i) S[i + 2 * j] = Q[indxc[i] - 1 + j * ld];
        } else {
            // z recomputed from the roots (Gu and Eisenstat): orthogonal vectors
#ifdef _OPENMP
            const int most = m_slots > 0 ? m_slots : omp_get_max_threads();
#else
            const int most = std::max(1, m_slots);
#endif
            const std::size_t stride = K + 16;
            std::vector<double> factor(stride * most, 1.0);
            run([&](int tid, int threads) {
                const int nth = m_slots > 0 ? m_slots : threads;
                for (int id = tid; id < nth; id += threads) {
                    double* const f = factor.data() + stride * id;
                    for (int j = id; j < K; j += nth) {
                        const T *q = Q + j * ld, pj = pole[j];
                        for (int i = 0; i < j; ++i) f[i] *= static_cast<double>(q[i] / (pole[i] - pj));
                        f[j] *= q[j];
                        for (int i = j + 1; i < K; ++i) f[i] *= static_cast<double>(q[i] / (pole[i] - pj));
                    }
                }
            });
            std::vector<T> zn(K);
            for (int i = 0; i < K; ++i) {
                double f = 1.0;
                for (int t = 0; t < most; ++t) f *= factor[stride * t + i];
                zn[i] = std::copysign(static_cast<T>(std::sqrt(std::max(0.0, -f))), w[i]);
            }
            run([&](int id, int nth) {
                std::vector<T> s(K);
                for (int j = id; j < made; j += nth) {
                    const T* q = Q + j * ld;
                    double norm = 0.0;
                    for (int i = 0; i < K; ++i) { s[i] = zn[i] / q[i]; norm += static_cast<double>(s[i]) * s[i]; }
                    const T scale = static_cast<T>(1.0 / std::sqrt(norm));
                    T* o = S + static_cast<std::size_t>(j) * K;
                    for (int i = 0; i < K; ++i) o[i] = s[indxc[i] - 1] * scale;
                }
            });
        }
        if (made == 0) return true;
        // Q2: the vectors of the halves without the deflated ones, upper half (n12) then lower half (n23)
        const int n2 = n - n1, n12 = type[0] + type[1], n23 = type[1] + type[2];
        const auto half = [&](const T* vectors, int rows, int cols, const T* s, T* out) {
            if (cols > 0) return m_product.set(vectors, rows, false, rows, cols, run) && m_product.multiply(s, K, false, made, out, ldq, run);
            for (int j = 0; j < made; ++j) std::fill_n(out + j * ld, rows, T(0));
            return true;
        };
        return half(Q2 + static_cast<std::size_t>(n1) * n12, n2, n23, S + type[0], Q + n1) && half(Q2, n1, n12, S, Q);
    }
};
} // namespace curcuma::avx512
#endif
