/*
 * <Reduction of a symmetric matrix to tridiagonal form with AVX-512 or AVX2>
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

namespace v4 {
#define CURCUMA_TRI_TARGET CURCUMA_AVX512
#define CURCUMA_TRI_BYTES 64
#define CURCUMA_TRI_COLUMNS 8
#include "avx512_tridiagonal_kernels.h"
#undef CURCUMA_TRI_TARGET
#undef CURCUMA_TRI_BYTES
#undef CURCUMA_TRI_COLUMNS
}
namespace v3 {   // AVX2
#define CURCUMA_TRI_TARGET CURCUMA_AVX2
#define CURCUMA_TRI_BYTES 32
#define CURCUMA_TRI_COLUMNS 4
#include "avx512_tridiagonal_kernels.h"
#undef CURCUMA_TRI_TARGET
#undef CURCUMA_TRI_BYTES
#undef CURCUMA_TRI_COLUMNS
}
inline bool avx2() { static const bool on = simd::productLevel() == simd::Level::Avx2; return on; }
template <class T> void symmetricColumns(const T* a, std::int64_t lda, int ra, int j, int w, const T* x, T* y)
{
    if (avx2()) v3::symmetricColumns(a, lda, ra, j, w, x, y); else v4::symmetricColumns(a, lda, ra, j, w, x, y);
}
template <class T> void subtractColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* u, T* y)
{
    if (avx2()) v3::subtractColumns(P, ld, lo, hi, k, u, y); else v4::subtractColumns(P, ld, lo, hi, k, u, y);
}
template <class T> void projectColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* v, T* q)
{
    if (avx2()) v3::projectColumns(P, ld, lo, hi, k, v, q); else v4::projectColumns(P, ld, lo, hi, k, v, q);
}
template <class T> double dot(const T* a, const T* b, int lo, int hi) { return avx2() ? v3::dot(a, b, lo, hi) : v4::dot(a, b, lo, hi); }
} // namespace tridiagonal

/// Leading dimension for reduceToTridiagonal: whole cache lines, no multiple of a page.
template <class T> int paddedRows(int n)
{
    const int lda = (n + 15) / 16 * 16;
    return lda * sizeof(T) % 4096 == 0 ? lda + 16 : lda;
}

/// Reduces the upper triangle of A (n x n, lda); diagonal d[n], off-diagonal e[n - 1], tau[n]. Afterwards v(c)[c + 2 ..] is in A(c + 2 .., c),
/// v(c)[c + 1] = 1; the upper triangle is overwritten. Threads: those of the next OpenMP region. false = no memory.
/// parts: the sums are made in that many parts, whatever the number of threads, so the bits do not depend on it; 0 = one part per thread.
template <class T> bool reduceToTridiagonal(int n, T* A, std::int64_t lda, T* d, T* e, T* tau, int parts = 0)
{
    using namespace tridiagonal;
    constexpr int nb = 32, L = 64 / static_cast<int>(sizeof(T)), step = 2 * nb + 64;
    if (n < 1) return true;
#ifdef _OPENMP
    const int most = parts > 0 ? parts : omp_get_max_threads();
#else
    const int most = std::max(1, parts);
#endif
    const std::int64_t ld = (n + 31) / 16 * 16;
    Buffer panels, sums, vector;
    T* const V = static_cast<T*>(panels.get(sizeof(T) * ld * 3 * nb));   // V, W and V again: [V W] [W V]^T is the update
    T* const Y = static_cast<T*>(sums.get(sizeof(T) * ld * most));        // A v, one column per part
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
        run([&](int tid, int threads) {
            const auto barrier = [] {
#ifdef _OPENMP
#pragma omp barrier
#endif
            };
            const int nth = parts > 0 ? parts : threads;   // parts of every sum, this thread makes mine0 .. mine1 - 1
            const int mine0 = static_cast<int>(static_cast<std::int64_t>(nth) * tid / threads), mine1 = static_cast<int>(static_cast<std::int64_t>(nth) * (tid + 1) / threads);
            T g[nb], h[nb];
            // the panel: rows j0 .. of the upper triangle, one column of V each
            for (int i = j0 + static_cast<int>(static_cast<std::int64_t>(n - j0) * tid / threads); i < j0 + static_cast<int>(static_cast<std::int64_t>(n - j0) * (tid + 1) / threads); ++i)
                for (int k = 0; k < b; ++k) V[i + k * ld] = i >= j0 + k ? A[j0 + k + i * lda] : T(0);
            barrier();
            for (int k = 0; k < b; ++k) {
                const int c = j0 + k, ra = (c + 1) / L * L;
                T *const v = V + k * ld, *const w = W + k * ld;
                const auto cut = [&](int t) { return t == 0 ? c + 1 : t == nth ? n : std::max(c + 1, ra + static_cast<int>(static_cast<std::int64_t>(n - ra) * t / nth) / L * L); };
                // 1. column c with the earlier reflectors of the panel
                for (int l = 0; l < k; ++l) { g[l] = W[c + l * ld]; h[l] = V[c + l * ld]; }
                for (int id = mine0; id < mine1; ++id) {
                    const int lo = cut(id), hi = cut(id + 1);
                    subtractColumns(V, ld, id == 0 ? c : lo, hi, k, g, v);
                    subtractColumns(W, ld, id == 0 ? c : lo, hi, k, h, v);
                    part[id * 32] = dot(v, v, std::max(lo, c + 2), hi);
                }
                barrier();
                double s = 0.0;
                for (int t = 0; t < nth; ++t) s += part[t * 32];
                const double alpha = v[c + 1], beta = s > 0.0 ? -std::copysign(std::sqrt(alpha * alpha + s), alpha) : alpha;
                const double tc = s > 0.0 ? (beta - alpha) / beta : 0.0;
                const T scale = static_cast<T>(s > 0.0 ? 1.0 / (alpha - beta) : 0.0);
                barrier();
                for (int id = mine0; id < mine1; ++id) {
                    const int lo = cut(id), hi = cut(id + 1);
                    for (int i = std::max(lo, c + 2); i < hi; ++i) v[i] *= scale;
                    if (id == 0) {
                        d[c] = v[c];
                        e[c] = static_cast<T>(beta);
                        tau[c] = static_cast<T>(tc);
                        v[c] = T(0);
                        v[c + 1] = T(1);
                    }
                    for (int i = id == 0 ? ra : lo; i < hi; ++i) x[i] = i < c + 1 ? T(0) : i == c + 1 ? T(1) : v[i];
                }
                barrier();
                // 2. y = A v from the columns of a part, h = V^T v, g = W^T v
                const int first = (c + 1) / 8;
                for (int id = mine0; id < mine1; ++id) {
                    T* const y = Y + id * ld;
                    std::memset(y + ra, 0, sizeof(T) * (n - ra));
                    for (int group = first + ((id - first) % nth + nth) % nth; group * 8 < n; group += nth) {
                        const int j = group * 8;
                        if (j >= c + 1) symmetricColumns(A + j * lda, lda, ra, j, std::min(8, n - j), x, y);
                        else for (int z = c + 1; z < std::min(n, j + 8); ++z) symmetricColumns(A + z * lda, lda, c + 1, z, 1, x, y);
                    }
                    T* const mine = q.data() + static_cast<std::size_t>(id) * step;
                    projectColumns(V, ld, cut(id), cut(id + 1), k, x, mine);
                    projectColumns(W, ld, cut(id), cut(id + 1), k, x, mine + nb);
                }
                barrier();
                for (int l = 0; l < k; ++l) {
                    h[l] = g[l] = T(0);
                    for (int t = 0; t < nth; ++t) { h[l] += q[static_cast<std::size_t>(t) * step + l]; g[l] += q[static_cast<std::size_t>(t) * step + nb + l]; }
                }
                // 3. w
                for (int id = mine0; id < mine1; ++id) {
                    const int lo = cut(id), hi = cut(id + 1);
                    for (int i = lo; i < hi; ++i) w[i] = Y[i];
                    for (int t = 1; t < nth; ++t) for (int i = lo; i < hi; ++i) w[i] += Y[i + t * ld];
                    subtractColumns(V, ld, lo, hi, k, g, w);
                    subtractColumns(W, ld, lo, hi, k, h, w);
                    part[id * 32 + 16] = dot(w, x, lo, hi);
                }
                barrier();
                double wv = 0.0;
                for (int t = 0; t < nth; ++t) wv += part[t * 32 + 16];
                const T a1 = static_cast<T>(tc), a2 = static_cast<T>(-0.5 * tc * tc * wv);
                for (int i = cut(mine0); i < cut(mine1); ++i) w[i] = a1 * w[i] + a2 * x[i];
                barrier();
            }
            for (int k = tid; k < b; k += threads) {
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
