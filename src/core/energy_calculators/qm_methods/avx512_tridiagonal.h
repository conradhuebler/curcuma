/*
 * <Reduction of a symmetric matrix to tridiagonal form with AVX-512>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). A = Q T Q^T, Q = H(0) H(1) .., H(c) = 1 - tau v v^T, the blocked method of LAPACK sytrd/latrd:
 * in a panel every column c gets the changes of the panel's earlier columns, v(c) from its part below the diagonal and
 *     w = tau (A v - V W^T v - W V^T v),  w <- w - 1/2 tau (w^T v) v;
 * after the panel A <- A - V W^T - W V^T.
 * Half of the operations are the products A v with the whole remaining matrix, limited by the memory. Here only the upper triangle is
 * read, once per product, for A and A^T together, eight columns at a time; the threads own fixed groups of columns, so in the last
 * steps these stay in their L2 caches. The tridiagonal matrix and the vectors v have the format of LAPACK sytrd('L').
 */
#pragma once

#include "avx512_product.h"

#ifdef CURCUMA_AVX512_KERNEL

#ifdef _OPENMP
#include <omp.h>
#endif

#include <vector>

namespace curcuma::avx512 {
namespace tridiagonal {

template <class T> struct Vec { typedef T type __attribute__((vector_size(64))); static constexpr int lanes = 64 / sizeof(T); };
template <class T> CURCUMA_AVX512 inline typename Vec<T>::type load(const T* p)
{
    typename Vec<T>::type v;
    std::memcpy(&v, p, 64);
    return v;
}

/// y += A x for columns j .. j + w - 1 (w <= 8) of the upper triangle and, for the same elements, of its transpose. Rows from ra on.
template <class T> CURCUMA_AVX512 void symmetricColumns(const T* a, std::int64_t lda, int ra, int j, int w, const T* x, T* y)
{
    using V = typename Vec<T>::type;
    constexpr int L = Vec<T>::lanes;
    T s[8] = {};
    int end = ra;
    if (w == 8) {
        end = ra + std::max(0, j - ra) / L * L;
        V t[8], S[8];
        for (int k = 0; k < 8; ++k) { t[k] = V {} + x[j + k]; S[k] = V {}; }
        for (int i = ra; i < end; i += L) {
            const V X = load(x + i);
            V Y = load(y + i);
#pragma GCC unroll 8
            for (int k = 0; k < 8; ++k) {
                const V A = load(a + i + k * lda);
                Y += A * t[k];
                S[k] += A * X;
            }
            std::memcpy(y + i, &Y, 64);
        }
        for (int k = 0; k < 8; ++k) for (int l = 0; l < L; ++l) s[k] += S[k][l];
    }
    for (int k = 0; k < w; ++k) {
        const T *c = a + k * lda, t = x[j + k];
        T u = s[k];
        for (int i = end; i < j + k; ++i) { y[i] += c[i] * t; u += c[i] * x[i]; }
        y[j + k] += u + c[j + k] * t;
    }
}

/// y -= P u, rows lo .. hi - 1, k columns
template <class T> CURCUMA_AVX512 void subtractColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* u, T* y)
{
    using V = typename Vec<T>::type;
    constexpr int L = Vec<T>::lanes;
    int c = 0;
    for (; c + 4 <= k; c += 4) {
        const T* p = P + c * ld;
        const V t0 = V {} + u[c], t1 = V {} + u[c + 1], t2 = V {} + u[c + 2], t3 = V {} + u[c + 3];
        int i = lo;
        for (; i + L <= hi; i += L) {
            V Y = load(y + i);
            Y -= load(p + i) * t0 + load(p + i + ld) * t1 + load(p + i + 2 * ld) * t2 + load(p + i + 3 * ld) * t3;
            std::memcpy(y + i, &Y, 64);
        }
        for (; i < hi; ++i) y[i] -= p[i] * u[c] + p[i + ld] * u[c + 1] + p[i + 2 * ld] * u[c + 2] + p[i + 3 * ld] * u[c + 3];
    }
    for (; c < k; ++c) for (int i = lo; i < hi; ++i) y[i] -= P[i + c * ld] * u[c];
}

/// q = P^T v over the rows lo .. hi - 1, k columns
template <class T> CURCUMA_AVX512 void projectColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* v, T* q)
{
    using V = typename Vec<T>::type;
    constexpr int L = Vec<T>::lanes;
    int c = 0;
    for (; c + 4 <= k; c += 4) {
        const T* p = P + c * ld;
        V s[4] = {};
        int i = lo;
        for (; i + L <= hi; i += L) {
            const V X = load(v + i);
#pragma GCC unroll 4
            for (int l = 0; l < 4; ++l) s[l] += load(p + i + l * ld) * X;
        }
        for (int l = 0; l < 4; ++l) {
            T u = 0;
            for (int m = 0; m < L; ++m) u += s[l][m];
            for (int r = i; r < hi; ++r) u += p[r + l * ld] * v[r];
            q[c + l] = u;
        }
    }
    for (; c < k; ++c) {
        T u = 0;
        for (int i = lo; i < hi; ++i) u += P[i + c * ld] * v[i];
        q[c] = u;
    }
}

template <class T> CURCUMA_AVX512 double dot(const T* a, const T* b, int lo, int hi)
{
    using V = typename Vec<T>::type;
    constexpr int L = Vec<T>::lanes;
    V s {};
    int i = lo;
    for (; i + L <= hi; i += L) s += load(a + i) * load(b + i);
    double u = 0.0;
    for (int l = 0; l < L; ++l) u += s[l];
    for (; i < hi; ++i) u += static_cast<double>(a[i]) * b[i];
    return u;
}
} // namespace tridiagonal

/// Leading dimension for reduceToTridiagonal: whole cache lines, no multiple of a page.
template <class T> int paddedRows(int n)
{
    const int lda = (n + 15) / 16 * 16;
    return lda * sizeof(T) % 4096 == 0 ? lda + 16 : lda;
}

/// Reduces the upper triangle of A (n x n, lda); diagonal d[n], off-diagonal e[n - 1], tau[n]. Afterwards v(c)[c + 2 ..] is in A(c + 2 .., c),
/// v(c)[c + 1] = 1; the upper triangle is overwritten. Threads: those of the next OpenMP region. false = no memory.
template <class T> bool reduceToTridiagonal(int n, T* A, std::int64_t lda, T* d, T* e, T* tau)
{
    using namespace tridiagonal;
    constexpr int nb = 32, L = Vec<T>::lanes, step = 2 * nb + 64;
    if (n < 1) return true;
#ifdef _OPENMP
    const int most = omp_get_max_threads();
#else
    const int most = 1;
#endif
    const std::int64_t ld = (n + 31) / 16 * 16;
    Buffer panels, sums, vector;
    T* const V = static_cast<T*>(panels.get(sizeof(T) * ld * 3 * nb));   // V, W and V again: [V W] [W V]^T is the update
    T* const Y = static_cast<T*>(sums.get(sizeof(T) * ld * most));        // A v, one column per thread
    T* const x = static_cast<T*>(vector.get(sizeof(T) * ld));
    if (!V || !Y || !x) return false;
    std::memset(V, 0, sizeof(T) * ld * 3 * nb);
    std::memset(x, 0, sizeof(T) * ld);
    T *const W = V + ld * nb, *const V2 = V + 2 * ld * nb;
    std::vector<double> part(static_cast<std::size_t>(most) * 32);
    std::vector<T> q(static_cast<std::size_t>(most) * step);
    Packed<T> left;
    const auto run = [](auto&& f) {
#ifdef _OPENMP
#pragma omp parallel
        f(omp_get_thread_num(), omp_get_num_threads());
#else
        f(0, 1);
#endif
    };

    for (int j0 = 0; j0 < n - 1; j0 += nb) {
        const int b = std::min(nb, n - 1 - j0);
        run([&](int id, int nth) {
            const auto barrier = [] {
#ifdef _OPENMP
#pragma omp barrier
#endif
            };
            T* const y = Y + id * ld;
            T g[nb], h[nb];
            // the panel: rows j0 .. of the upper triangle, one column of V each
            for (int i = j0 + static_cast<int>(static_cast<std::int64_t>(n - j0) * id / nth); i < j0 + static_cast<int>(static_cast<std::int64_t>(n - j0) * (id + 1) / nth); ++i)
                for (int k = 0; k < b; ++k) V[i + k * ld] = i >= j0 + k ? A[j0 + k + i * lda] : T(0);
            barrier();
            for (int k = 0; k < b; ++k) {
                const int c = j0 + k, ra = (c + 1) / L * L;
                T *const v = V + k * ld, *const w = W + k * ld;
                const auto cut = [&](int t) { return t == 0 ? c + 1 : t == nth ? n : std::max(c + 1, ra + static_cast<int>(static_cast<std::int64_t>(n - ra) * t / nth) / L * L); };
                const int lo = cut(id), hi = cut(id + 1), below = std::max(lo, c + 2);
                // 1. column c with the earlier reflectors of the panel
                for (int l = 0; l < k; ++l) { g[l] = W[c + l * ld]; h[l] = V[c + l * ld]; }
                subtractColumns(V, ld, id == 0 ? c : lo, hi, k, g, v);
                subtractColumns(W, ld, id == 0 ? c : lo, hi, k, h, v);
                part[id * 32] = dot(v, v, below, hi);
                barrier();
                double s = 0.0;
                for (int t = 0; t < nth; ++t) s += part[t * 32];
                const double alpha = v[c + 1], beta = s > 0.0 ? -std::copysign(std::sqrt(alpha * alpha + s), alpha) : alpha;
                const double tc = s > 0.0 ? (beta - alpha) / beta : 0.0;
                const T scale = static_cast<T>(s > 0.0 ? 1.0 / (alpha - beta) : 0.0);
                barrier();
                for (int i = below; i < hi; ++i) v[i] *= scale;
                if (id == 0) {
                    d[c] = v[c];
                    e[c] = static_cast<T>(beta);
                    tau[c] = static_cast<T>(tc);
                    v[c] = T(0);
                    v[c + 1] = T(1);
                }
                for (int i = id == 0 ? ra : lo; i < hi; ++i) x[i] = i < c + 1 ? T(0) : i == c + 1 ? T(1) : v[i];
                barrier();
                // 2. y = A v from this thread's columns, h = V^T v, g = W^T v
                std::memset(y + ra, 0, sizeof(T) * (n - ra));
                const int first = (c + 1) / 8;
                for (int group = first + ((id - first) % nth + nth) % nth; group * 8 < n; group += nth) {
                    const int j = group * 8;
                    if (j >= c + 1) symmetricColumns(A + j * lda, lda, ra, j, std::min(8, n - j), x, y);
                    else for (int z = c + 1; z < std::min(n, j + 8); ++z) symmetricColumns(A + z * lda, lda, c + 1, z, 1, x, y);
                }
                T* const mine = q.data() + static_cast<std::size_t>(id) * step;
                projectColumns(V, ld, lo, hi, k, x, mine);
                projectColumns(W, ld, lo, hi, k, x, mine + nb);
                barrier();
                for (int l = 0; l < k; ++l) {
                    h[l] = g[l] = T(0);
                    for (int t = 0; t < nth; ++t) { h[l] += q[static_cast<std::size_t>(t) * step + l]; g[l] += q[static_cast<std::size_t>(t) * step + nb + l]; }
                }
                // 3. w
                for (int i = lo; i < hi; ++i) w[i] = Y[i];
                for (int t = 1; t < nth; ++t) for (int i = lo; i < hi; ++i) w[i] += Y[i + t * ld];
                subtractColumns(V, ld, lo, hi, k, g, w);
                subtractColumns(W, ld, lo, hi, k, h, w);
                part[id * 32 + 16] = dot(w, x, lo, hi);
                barrier();
                double wv = 0.0;
                for (int t = 0; t < nth; ++t) wv += part[t * 32 + 16];
                const T a1 = static_cast<T>(tc), a2 = static_cast<T>(-0.5 * tc * tc * wv);
                for (int i = lo; i < hi; ++i) w[i] = a1 * w[i] + a2 * x[i];
                barrier();
            }
            for (int k = id; k < b; k += nth) {
                const int c = j0 + k;
                std::memcpy(V2 + k * ld, V + k * ld, sizeof(T) * n);
                if (n > c + 2) std::memcpy(A + c + 2 + c * lda, V + c + 2 + k * ld, sizeof(T) * (n - c - 2));
            }
        });
        const int jn = j0 + b, m = n - jn;
        if (b == nb) {
            if (!left.set(V + jn, ld, false, m, 2 * nb, run) || !left.multiply(W + jn, ld, true, m, A + jn + jn * lda, lda, run, true, T(-1), true)) return false;
        } else {   // last panel: one element is left
            for (int k = 0; k < b; ++k) A[jn + jn * lda] -= 2 * V[jn + k * ld] * W[jn + k * ld];
        }
    }
    d[n - 1] = A[n - 1 + (n - 1) * lda];
    tau[n - 1] = T(0);
    return true;
}
} // namespace curcuma::avx512
#endif
