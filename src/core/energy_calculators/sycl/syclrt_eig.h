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
 *   2. T = S diag(w) S^T on the host (LAPACK divide and conquer, dstedc), its last merge on the device (syclrt_eig_dc.h).
 *   3. Z = Q S on the device, NBT reflectors at a time: (I - V T V^T) Z (compact WY form, LAPACK dlarft/dlarfb).
 * Reason: oneMKL 2026.2 needs 21 s for n = 5800 on an Arc Pro B70 (docs/SQM_SYCL.md). A v uses the lower triangle
 * only while the trailing matrix is large (symvLower), else the full one.
 */
#pragma once

#include "syclrt_eig_dc.h"

#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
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

/// Number of elements of the partial sums of symvLower.
inline std::size_t symvPartSize(int m)
{
    const std::size_t nt = (m + 127) / 128;
    return nt * (nt + 1) / 2 * 256;
}

/// y = A x from the lower triangle of A, m x m: tiles of 128 x 128, one group per tile, four sub-groups of 32 rows. A tile gives
/// a part of y for its rows and, transposed, one for its columns; the parts are added in a fixed order. It reads half of what gemv
/// reads. n = 5800, Arc Pro B70: FP32 160 us (gemv 239), FP64 370 us (467); gemv is faster below about 2000.
/// FP32 reads eight columns ahead and forms their eight transposed sums together; in FP64 this was slower.
template <class T> void symvLower(sycl::queue& q, int m, const T* A, std::int64_t lda, const T* x, T* y, T* part)
{
    namespace ex = sycl::ext::oneapi::experimental;
    constexpr int L = 32, SG = 4, B = L * SG, U = sizeof(T) == 4 ? 8 : 1;
    const int nt = (m + B - 1) / B, tiles = nt * (nt + 1) / 2;
    q.submit([&](sycl::handler& h) {
        sycl::local_accessor<T, 1> tr(sycl::range<1>(SG * B), h);
        h.parallel_for(sycl::nd_range<1>(static_cast<std::size_t>(tiles) * B, B), [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(32)]] {
            const auto sg = it.get_sub_group();
            const int g = static_cast<int>(it.get_group_linear_id()), s = static_cast<int>(sg.get_group_linear_id());
            const int l = static_cast<int>(sg.get_local_linear_id());
            int I = static_cast<int>((sycl::sqrt(8.0f * g + 1.0f) - 1.0f) * 0.5f);   // tile g = I (I + 1) / 2 + J, J <= I
            while ((I + 1) * (I + 2) / 2 <= g) ++I;
            while (I * (I + 1) / 2 > g) --I;
            const int J = g - I * (I + 1) / 2, rb = I * B + s * L, r = rb + l, c0 = J * B, c1 = sycl::min(c0 + B, m);
            const bool in = r < m, diag = I == J, full = rb + L <= m;
            const T xr = in ? x[r] : T(0);
            T sum = 0;
            T* t = &tr[s * B];
            for (int c = c0; c < c1; c += U) {
                T a[U], b[U];
                const int nu = sycl::min(U, c1 - c);
                if (full && nu == U) {
                    for (int u = 0; u < U; ++u)
                        ex::group_load(sg, sycl::address_space_cast<sycl::access::address_space::global_space, sycl::access::decorated::yes>(A + rb + (c + u) * lda),
                            a[u], ex::properties { ex::contiguous_memory });
                } else {
                    for (int u = 0; u < U; ++u) a[u] = in && u < nu ? A[r + (c + u) * lda] : T(0);
                }
                for (int u = 0; u < U; ++u) {
                    const T v = diag && r < c + u ? T(0) : a[u];
                    if (u < nu) sum += v * x[c + u];
                    b[u] = diag && r == c + u ? T(0) : v * xr;
                }
                if constexpr (U == 1) {
                    const T v = sycl::reduce_over_group(sg, b[0], sycl::plus<T>());
                    if (l == 0) t[c - c0] = v;
                } else {   // butterfly: lanes 0, 4, 8, .. end up with the sums of one column each
                    int off = L / 2;
                    for (int w = U / 2; w > 0; w /= 2, off /= 2)
                        for (int u = 0; u < w; ++u) {
                            const bool hi = (l & off) != 0;
                            const T keep = hi ? b[u + w] : b[u], give = hi ? b[u] : b[u + w];
                            b[u] = keep + sycl::permute_group_by_xor(sg, give, off);
                        }
                    T v = b[0];
                    int col = 0;
                    for (int bit = L / 2, w = U / 2; w > 0; bit /= 2, w /= 2)
                        if (l & bit) col += w;
                    for (; off > 0; off /= 2) v += sycl::permute_group_by_xor(sg, v, off);
                    if (l % (L / U) == 0 && col < nu) t[c - c0 + col] = v;
                }
            }
            sycl::group_barrier(it.get_group());
            const int i = s * L + l;
            T* p = part + static_cast<std::size_t>(g) * 2 * B;
            T z = 0;
            if (c0 + i < c1)
                for (int k = 0; k < SG; ++k) z += tr[k * B + i];
            p[i] = sum;
            p[B + i] = z;
        });
    });
    q.parallel_for(sycl::range<1>(m), [=](sycl::id<1> id) {
        const int r = static_cast<int>(id[0]), I = r / B, i = r - I * B;
        T s = 0;
        for (int J = 0; J <= I; ++J) s += part[static_cast<std::size_t>(I * (I + 1) / 2 + J) * 2 * B + i];
        for (int K = I; K < nt; ++K) s += part[static_cast<std::size_t>(K * (K + 1) / 2 + I) * 2 * B + B + i];
        y[r] = s;
    });
}

/// Upper triangle of the m x m matrix A from the lower one.
template <class T> void mirrorLower(sycl::queue& q, int m, T* A, std::int64_t lda)
{
    q.parallel_for(sycl::range<2>(m, m), [=](sycl::id<2> id) {
        const std::int64_t c = id[0], r = id[1];
        if (r < c) A[r + c * lda] = A[c + r * lda];
    });
}

/// Reduction to tridiagonal form. A: n x n, full symmetric matrix; on exit column c holds the reflector v_c (rows c+1.., unit first
/// element, zeros above). d, e, tau: device arrays of length n. part: symvPartSize(n) elements. U, Q: device buffers n x 2 NB, x: length n, s: length 2 NB + 4.
template <class T, int NB = 64>
void reduce(sycl::queue& q, int n, T* A, std::int64_t lda, T* d, T* e, T* tau, T* U, T* Q, T* x, T* s, T* part)
{
    // A remainder far below the rounding error of the matrix (largest element of order 1, see solve) is dropped: its square
    // loses digits near the smallest number and the reflector is then not orthogonal (rank 1: |Z^T Z - 1| up to 0.2 in FP32).
    constexpr T kTiny = sizeof(T) == 4 ? T(1e-20) : T(1e-40);
    constexpr int kHalf = 2000;   // trailing matrices above this size: lower triangle only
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
                if (xx > kTiny) {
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
            // below kHalf the transposed gemv: it has the same bits in every run, oneMKL's plain one has not
            if (n - j > kHalf) symvLower(q, m, A + c + 1 + (c + 1) * lda, lda, v, w, part);
            else bl::gemv(q, TR, m, m, T(1), A + c + 1 + (c + 1) * lda, lda, v, 1, T(0), w, 1);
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
        if (n - j > kHalf) {
            for (int k = 0; k < m; k += 1024)
                bl::gemm(q, NT, TR, m - k, std::min(1024, m - k), 2 * NB, T(-1), U + p + k, ld, Q + p + k, ld, T(1), A + p + k + (p + k) * lda, lda);
            if (m > 0 && m <= kHalf) mirrorLower(q, m, A + p + p * lda, lda);
        } else if (m > 0)
            bl::gemm(q, NT, TR, m, m, 2 * NB, T(-1), U + p, ld, Q + p, ld, T(1), A + p + p * lda, lda);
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
           int threads = 1, double* times = nullptr, int split_min = 1000)
{
    const auto now = [] { return std::chrono::steady_clock::now(); };
    auto t0 = now();
    const auto lap = [&](int i) { const auto t = now(); if (times) times[i] = std::chrono::duration<double, std::milli>(t - t0).count(); t0 = t; };
    constexpr int NB = 32;
    const std::size_t nn = static_cast<std::size_t>(n);
    struct Buf {
        sycl::queue& q; T* dev; T* host;
        ~Buf() { q.wait(); if (dev) sycl::free(dev, q); if (host) sycl::free(host, q); }
    } b { q, sycl::malloc_device<T>(nn * 4 * NB + 4 * nn + 4 * NB + symvPartSize(n), q), sycl::malloc_host<T>(nn * nn + 3 * nn, q) };
    if (!b.dev || !b.host) return false;
    T *d = b.dev, *e = d + n, *tau = e + n, *x = tau + n, *U = x + n, *Q = U + nn * 2 * NB, *s = Q + nn * 2 * NB;
    q.fill(U, T(0), nn * 4 * NB);
    // largest element of the lower triangle; far from 1: scale by a power of two (exact)
    T* amax = sycl::malloc_shared<T>(1, q);
    if (!amax) return false;
    q.parallel_for(sycl::range<2>(n, n), sycl::reduction(amax, sycl::maximum<T>(), sycl::property::reduction::initialize_to_identity {}),
        [=](sycl::id<2> id, auto& r) { if (id[1] >= id[0]) r.combine(sycl::fabs(A[id[1] + id[0] * lda])); }).wait_and_throw();
    const T big = *amax;
    sycl::free(amax, q);
    int ex = 0;
    if (std::isfinite(big) && big > T(0) && (big < T(1e-2) || big > T(1e4))) std::frexp(big, &ex);
    if (ex != 0) {
        const T f1 = std::ldexp(T(1), -ex / 2), f2 = std::ldexp(T(1), -ex + ex / 2);   // two factors: 2^-ex alone may overflow
        q.parallel_for(sycl::range<2>(n, n), [=](sycl::id<2> id) { A[id[1] + id[0] * lda] = A[id[1] + id[0] * lda] * f1 * f2; });
    }
    mirrorLower(q, n, A, lda);
    reduce<T, NB>(q, n, A, lda, d, e, tau, U, Q, x, s, s + 2 * NB + 4);
    q.memcpy(b.host + nn * nn, d, sizeof(T) * 3 * nn).wait_and_throw();
    lap(0);
    T *hd = b.host + nn * nn, *he = hd + n;
    const std::vector<T> ht(he + n, he + 2 * nn);
    T* Z = nullptr;
    if (n >= split_min && n >= 8) {
        std::vector<T> sd(hd, hd + n), se(he, he + n);
        Z = stedcSplit<T>(q, n, ncol, sd.data(), se.data(), b.host, threads, host_stedc);
        if (Z) std::copy(sd.begin(), sd.end(), hd);
    }
    if (!Z) {
        if (!host_stedc(n, hd, he, b.host)) throw std::runtime_error("eigensolver: tridiagonal problem failed");
        Z = sycl::malloc_device<T>(nn * ncol, q);
        if (!Z) throw std::runtime_error("eigensolver: device memory");
        q.memcpy(Z, b.host, sizeof(T) * nn * ncol);
    }
    if (ex != 0)
        for (int i = 0; i < n; ++i) hd[i] = std::ldexp(hd[i], ex);
    q.memcpy(w, hd, sizeof(T) * nn);
    lap(1);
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
