/*
 * < Symmetric eigensolver of the SYCL backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): A Z = Z diag(w) for a dense symmetric matrix, in three steps:
 *   1. T = Q^T A Q tridiagonal, blocked Householder reduction on the device (LAPACK dsytrd/dlatrd, lower triangle). One
 *      reflector per column, H = I - tau v v^T; w = tau (A v - V W^T v - W V^T v) - 1/2 tau (w^T v) v collects the update, which
 *      is applied to the trailing matrix once per panel: A <- A - V W^T - W V^T (one matrix product).
 *   2. T = S diag(w) S^T on the host (LAPACK divide and conquer, dstedc).
 *   3. Z = Q S on the device, NBT reflectors at a time: (I - V T V^T) Z (compact WY form, LAPACK dlarft/dlarfb).
 * Reason: oneMKL 2026.2 needs 21 s for n = 5800 on an Arc Pro B70 (docs/SQM_SYCL.md). The whole trailing matrix is stored, not
 * only a triangle, so the product A v reads contiguous columns.
 */
#pragma once

#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <vector>

namespace syclrt::eig {
namespace bl = oneapi::mkl::blas::column_major;
constexpr auto NT = oneapi::mkl::transpose::nontrans;
constexpr auto TR = oneapi::mkl::transpose::trans;

/// Sum over the work items of a group in a fixed order of the partial sums: same bits in every run.
template <class T, class F> inline T group_sum(const sycl::nd_item<1>& it, int m, F f)
{
    const int L = static_cast<int>(it.get_local_range(0));
    T s = 0;
    for (int r = static_cast<int>(it.get_local_id(0)); r < m; r += L) s += f(r);
    return sycl::reduce_over_group(it.get_group(), s, sycl::plus<T>());
}

/// Reduction to tridiagonal form. A: n x n, full symmetric matrix; on exit column c holds the reflector v_c (rows c+1.., unit first
/// element, zeros above). d, e, tau: device arrays of length n. U, Q: device buffers n x 2 NB, x: length n, s: length 2 NB + 4.
template <class T, int NB = 64>
void reduce(sycl::queue& q, int n, T* A, std::int64_t lda, T* d, T* e, T* tau, T* U, T* Q, T* x, T* s)
{
    const std::int64_t ld = n;
    for (int j = 0; j < n; j += NB) {
        const int nb = std::min(NB, n - j);
        for (int i = 0; i < nb; ++i) {
            const int c = j + i, m = n - c - 1;
            // column c with the updates of this panel; U = [V W], Q = [W V]
            q.parallel_for(sycl::range<1>(m + 1), [=](sycl::id<1> id) {
                const std::int64_t r = c + static_cast<std::int64_t>(id[0]);
                T a = A[r + c * lda];
                for (int k = 0; k < i; ++k) a -= U[r + k * ld] * Q[c + k * ld] + U[r + (NB + k) * ld] * Q[c + (NB + k) * ld];
                x[r] = a;
            });
            if (m == 0) {
                q.single_task([=] { d[c] = x[c]; e[c] = 0; tau[c] = 0; U[c + i * ld] = 0; });
                break;
            }
            // reflector: x -> beta e_1
            q.parallel_for(sycl::nd_range<1>(512, 512), [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(32)]] {
                const T* y = x + c + 1;
                const T alpha = y[0];
                const T xx = group_sum<T>(it, m, [=](int r) { return r ? y[r] * y[r] : T(0); });
                T beta = alpha, t = 0, scale = 0;
                if (xx > T(0)) {
                    beta = -sycl::copysign(sycl::sqrt(alpha * alpha + xx), alpha);
                    t = (beta - alpha) / beta;
                    scale = T(1) / (alpha - beta);
                }
                T* v = U + c + 1 + i * ld;
                T* v2 = Q + c + 1 + (NB + i) * ld;
                for (int r = static_cast<int>(it.get_local_id(0)); r < m; r += 512) v[r] = v2[r] = r ? y[r] * scale : T(1);
                if (it.get_local_id(0) == 0) { d[c] = x[c]; e[c] = beta; tau[c] = t; }
            });
            T* v = U + c + 1 + i * ld;
            T* w = U + c + 1 + (NB + i) * ld;
            T* w2 = Q + c + 1 + i * ld;
            // A is symmetric: the transposed form has the same bits in every run, oneMKL's plain one has not
            bl::gemv(q, TR, m, m, T(1), A + c + 1 + (c + 1) * lda, lda, v, 1, T(0), w, 1);
            if (i > 0) {
                q.parallel_for(sycl::nd_range<1>(2 * i * 256, 256), [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(32)]] {
                    const int g = static_cast<int>(it.get_group(0)), k = g < i ? g : g - i;
                    const T* col = Q + c + 1 + (g < i ? k : NB + k) * ld;    // W^T v, V^T v
                    const T sum = group_sum<T>(it, m, [=](int r) { return col[r] * v[r]; });
                    if (it.get_local_id(0) == 0) s[g] = sum;
                });
                q.parallel_for(sycl::range<1>(m), [=](sycl::id<1> id) {
                    const std::int64_t r = id[0];
                    T a = w[r];
                    for (int k = 0; k < i; ++k) a -= U[c + 1 + r + k * ld] * s[k] + U[c + 1 + r + (NB + k) * ld] * s[i + k];
                    w[r] = a;
                });
            }
            q.parallel_for(sycl::nd_range<1>(512, 512), [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(32)]] {
                const T t = tau[c];
                const T wv = group_sum<T>(it, m, [=](int r) { return w[r] * v[r]; });
                const T h = T(-0.5) * t * t * wv;
                for (int r = static_cast<int>(it.get_local_id(0)); r < m; r += 512) w[r] = w2[r] = t * w[r] + h * v[r];
            });
        }
        const int p = j + nb, m = n - p;
        if (m > 0) bl::gemm(q, NT, TR, m, m, 2 * NB, T(-1), U + p, ld, Q + p, ld, T(1), A + p + p * lda, lda);
        // reflectors to their place in A
        q.parallel_for(sycl::range<2>(nb, n), [=](sycl::id<2> id) {
            const int k = static_cast<int>(id[0]), r = static_cast<int>(id[1]), c = j + k;
            A[r + c * lda] = r > c ? U[r + k * ld] : T(0);
        });
        if ((j / NB) % 8 == 7) q.wait();   // bounds the number of commands in flight
    }
}

/// Z <- Q Z for the reflectors left by reduce(); Z: n x ncol.
template <class T, int NBT = 128>
void backTransform(sycl::queue& q, int n, int ncol, const T* A, std::int64_t lda, const std::vector<T>& tau, T* Z, std::int64_t ldz)
{
    const int nblk = (n + NBT - 1) / NBT;
    const std::size_t bs = static_cast<std::size_t>(NBT) * NBT;
    T* P = sycl::malloc_device<T>(static_cast<std::size_t>(NBT) * ncol * 2, q);
    T* R = P + static_cast<std::size_t>(NBT) * ncol;
    T* Gd = sycl::malloc_device<T>(bs * nblk, q);
    if (!P || !Gd) { sycl::free(P, q); sycl::free(Gd, q); throw std::runtime_error("eigensolver: device memory"); }
    std::vector<T> g(bs * nblk), t(bs * nblk, T(0));
    for (int b = 0; b < nblk; ++b) {
        const int j = b * NBT, kb = std::min(NBT, n - j);
        bl::gemm(q, TR, NT, kb, kb, n - j, T(1), A + j + j * lda, lda, A + j + j * lda, lda, T(0), Gd + b * bs, NBT);
    }
    q.memcpy(g.data(), Gd, sizeof(T) * g.size()).wait();
    for (int b = 0; b < nblk; ++b) {   // triangular factor of the block, forward columnwise (dlarft)
        const int j = b * NBT, kb = std::min(NBT, n - j);
        const T* gg = &g[b * bs];
        T* tt = &t[b * bs];
        for (int k = 0; k < kb; ++k) {
            const T tk = tau[j + k];
            for (int i = 0; i < k; ++i) {
                T a = 0;
                for (int l = i; l < k; ++l) a += tt[i + l * NBT] * gg[l + k * NBT];
                tt[i + k * NBT] = -tk * a;
            }
            tt[k + k * NBT] = tk;
        }
    }
    q.memcpy(Gd, t.data(), sizeof(T) * t.size()).wait();
    for (int b = nblk - 1; b >= 0; --b) {
        const int j = b * NBT, kb = std::min(NBT, n - j), m = n - j;
        const T* V = A + j + j * lda;
        bl::gemm(q, TR, NT, kb, ncol, m, T(1), V, lda, Z + j, ldz, T(0), P, NBT);
        bl::gemm(q, NT, NT, kb, ncol, kb, T(1), Gd + b * bs, NBT, P, NBT, T(0), R, NBT);
        bl::gemm(q, NT, NT, m, ncol, kb, T(-1), V, lda, R, NBT, T(1), Z + j, ldz);
    }
    q.wait_and_throw();
    sycl::free(P, q); sycl::free(Gd, q);
}

/// host_stedc(n, d, e, S): eigenvalues to d, eigenvectors of the tridiagonal matrix to S (n x n); false = failed.
/// A holds the lower triangle on entry, the first ncol eigenvectors on exit; w: device, n eigenvalues.
template <class T>
bool solve(sycl::queue& q, int n, int ncol, T* A, std::int64_t lda, T* w, const std::function<bool(int, T*, T*, T*)>& host_stedc,
           double* times = nullptr)
{
    const auto now = [] { return std::chrono::steady_clock::now(); };
    auto t0 = now();
    const auto lap = [&](int i) { const auto t = now(); if (times) times[i] = std::chrono::duration<double, std::milli>(t - t0).count(); t0 = t; };
    constexpr int NB = 64;
    const std::size_t nn = static_cast<std::size_t>(n);
    struct Buf {
        sycl::queue& q; T* dev; T* host;
        ~Buf() { q.wait(); if (dev) sycl::free(dev, q); if (host) sycl::free(host, q); }
    } b { q, sycl::malloc_device<T>(nn * 4 * NB + 4 * nn + 4 * NB, q), sycl::malloc_host<T>(nn * nn + 3 * nn, q) };
    if (!b.dev || !b.host) return false;
    T *d = b.dev, *e = d + n, *tau = e + n, *x = tau + n, *U = x + n, *Q = U + nn * 2 * NB, *s = Q + nn * 2 * NB;
    q.fill(U, T(0), nn * 4 * NB);
    q.parallel_for(sycl::range<2>(n, n), [=](sycl::id<2> id) {   // lower triangle -> full matrix
        const std::int64_t c = id[0], r = id[1];
        if (r < c) A[r + c * lda] = A[c + r * lda];
    });
    reduce<T, NB>(q, n, A, lda, d, e, tau, U, Q, x, s);
    q.memcpy(b.host + nn * nn, d, sizeof(T) * 3 * nn).wait_and_throw();
    lap(0);
    T *hd = b.host + nn * nn, *he = hd + n;
    const std::vector<T> ht(he + n, he + 2 * nn);
    if (!host_stedc(n, hd, he, b.host)) throw std::runtime_error("eigensolver: tridiagonal problem failed");
    lap(1);
    T* Z = sycl::malloc_device<T>(nn * ncol, q);
    if (!Z) throw std::runtime_error("eigensolver: device memory");
    q.memcpy(w, hd, sizeof(T) * nn);
    q.memcpy(Z, b.host, sizeof(T) * nn * ncol);
    try {
        backTransform<T>(q, n, ncol, A, lda, ht, Z, n);
    } catch (...) {
        sycl::free(Z, q);
        throw;
    }
    q.parallel_for(sycl::range<2>(ncol, n), [=](sycl::id<2> id) { A[id[1] + id[0] * lda] = Z[id[1] + id[0] * nn]; }).wait_and_throw();
    sycl::free(Z, q);
    lap(2);
    return true;
}
} // namespace syclrt::eig
