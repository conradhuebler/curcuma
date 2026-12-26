/*
 * < Last merge of the tridiagonal divide and conquer on the card >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): A Z = Z diag(w) for a dense symmetric matrix, in three steps:
 *
 * Claude Generated (Dec 2026): the tridiagonal matrix T is cut in the middle,
 *     T = diag(T1, T2) + |b| u u^T,   u = (0 .. 0 1 +-1 0 .. 0),   b = off-diagonal element at the cut,
 * T1 = Q1 D1 Q1^T and T2 = Q2 D2 Q2^T come from LAPACK on the host, and the rest is an eigenproblem D + rho z z^T, z = (last row of
 * Q1, first row of Q2) (J. J. M. Cuppen, Numer. Math. 36, 177 (1981); LAPACK dlaed1/2/3):
 *   1. deflation: a component of z below the rounding limit, or two (nearly) equal d_i, whose z components a plane rotation
 *      joins; these eigenpairs are final. The K others go on.
 *   2. secular equation 1 + rho sum_i z_i^2 / (d_i - lambda) = 0 for each eigenvalue (LAPACK dlaed4), z recomputed from the
 *      eigenvalues so that the vectors z_i / (d_i - lambda_j) are orthogonal (Gu, Eisenstat, SIAM J. Matrix Anal. Appl. 15, 1266 (1994)).
 *   3. products of Q1, Q2 with these vectors: nearly all of the work, on the card.
 */
#pragma once

#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#include <mkl_lapack.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <thread>
#include <vector>

namespace syclrt::eig {

inline void laed4(const MKL_INT* k, const MKL_INT* i, const double* d, const double* z, double* del, const double* rho, double* lam, MKL_INT* info)
{ dlaed4(k, i, d, z, del, rho, lam, info); }
inline void laed4(const MKL_INT* k, const MKL_INT* i, const float* d, const float* z, float* del, const float* rho, float* lam, MKL_INT* info)
{ slaed4(k, i, d, z, del, rho, lam, info); }

/// f(first, last) on up to `threads` host threads, blocks of 0..n; the result must not depend on the partition.
template <class F> void hostParallel(int threads, int n, F f)
{
    const int nt = std::max(1, std::min(threads, n / 64));
    std::vector<std::thread> pool;
    for (int t = 1; t < nt; ++t) pool.emplace_back([=] { f(static_cast<int>(1LL * n * t / nt), static_cast<int>(1LL * n * (t + 1) / nt)); });
    f(0, n / nt);
    for (auto& p : pool) p.join();
}

template <class T> struct Rotation { int a, b; T c, s; };   ///< columns: a <- c a + s b, b <- c b - s a

template <class T> struct Merge {
    std::vector<int> kept;            ///< source columns that take part, ordered: only top half, both halves, only bottom half
    int k1 = 0, k2 = 0;               ///< number of the first and of the second kind
    std::vector<int> deflated;        ///< source columns that are eigenvectors already
    std::vector<Rotation<T>> rot;     ///< to apply first, in this order
    std::vector<int> order;           ///< eigenpair p: order[p] < K: column of S, else deflated[order[p] - K]
    std::vector<T> w;                 ///< all eigenvalues, ascending
};

/// Steps 1 and 2 on the host. d: eigenvalues of both halves (the first m belong to the top one), z as above, rho = b.
/// S: K x K, column j = coefficients of eigenvector j for the columns `kept`. false: not applicable, use the plain solver.
template <class T> bool mergeHost(int n, int m, std::vector<T> d, std::vector<T> z, T rho, int threads, T* S, Merge<T>& out)
{
    for (int i = 0; i < n; ++i)
        if (!std::isfinite(d[i]) || !std::isfinite(z[i])) return false;
    if (rho < T(0))
        for (int i = m; i < n; ++i) z[i] = -z[i];
    for (T& x : z) x *= T(M_SQRT1_2);
    rho = std::fabs(T(2) * rho);
    std::vector<int> idx(n), type(n), keep;
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return d[a] < d[b]; });
    T dmax = 0, zmax = 0;
    for (int i = 0; i < n; ++i) { dmax = std::max(dmax, std::fabs(d[i])); zmax = std::max(zmax, std::fabs(z[i])); type[i] = i < m ? 1 : 3; }
    const T tol = T(8) * std::numeric_limits<T>::epsilon() / 2 * std::max(dmax, zmax);
    int pj = -1;
    for (const int nj : idx) {
        if (rho * std::fabs(z[nj]) <= tol) { out.deflated.push_back(nj); continue; }
        if (pj >= 0) {
            const T tau = std::hypot(z[nj], z[pj]), t = d[nj] - d[pj], c = z[nj] / tau, s = -z[pj] / tau;
            if (std::fabs(t * c * s) <= tol) {
                z[nj] = tau;
                z[pj] = 0;
                if (type[nj] != type[pj]) type[nj] = 2;
                out.rot.push_back({ pj, nj, c, s });
                const T a = d[pj] * (c * c) + d[nj] * (s * s);
                d[nj] = d[pj] * (s * s) + d[nj] * (c * c);
                d[pj] = a;
                out.deflated.push_back(pj);
            } else
                keep.push_back(pj);
        }
        pj = nj;
    }
    if (pj >= 0) keep.push_back(pj);
    const int K = static_cast<int>(keep.size());
    if (K < 3) return false;   // dlaed4 has another output format there, and the plain solver is fast when nearly all is deflated

    std::vector<T> dl(K), zk(K), lam(K), zn(K);
    for (int i = 0; i < K; ++i) { dl[i] = d[keep[i]]; zk[i] = z[keep[i]]; }
    std::vector<int> row(K);   // row of S for component i
    for (int kind = 1; kind <= 3; ++kind)
        for (int i = 0; i < K; ++i)
            if (type[keep[i]] == kind) { row[i] = static_cast<int>(out.kept.size()); out.kept.push_back(keep[i]); out.k1 += kind == 1; out.k2 += kind == 2; }
    std::vector<char> bad(K, 0);
    const std::size_t ld = K;
    hostParallel(threads, K, [&, rho](int a, int b) {
        const MKL_INT k = K;
        for (int j = a; j < b; ++j) {
            const MKL_INT jj = j + 1;
            MKL_INT info = 0;
            laed4(&k, &jj, dl.data(), zk.data(), S + j * ld, &rho, &lam[j], &info);   // S(i, j) = dl_i - lambda_j
            bad[j] = info != 0;
        }
    });
    if (std::any_of(bad.begin(), bad.end(), [](char c) { return c != 0; })) return false;
    hostParallel(threads, K, [&](int a, int b) {
        for (int i = a; i < b; ++i) zn[i] = S[i + i * ld];
        for (int j = 0; j < K; ++j)
            for (int i = a; i < b; ++i)
                if (i != j) zn[i] *= S[i + j * ld] / (dl[i] - dl[j]);
        for (int i = a; i < b; ++i) zn[i] = std::copysign(std::sqrt(std::max(T(0), -zn[i])), zk[i]);
    });
    hostParallel(threads, K, [&](int a, int b) {
        std::vector<T> v(K);
        for (int j = a; j < b; ++j) {
            T* s = S + j * ld;
            double nn = 0;
            for (int i = 0; i < K; ++i) { v[i] = zn[i] / s[i]; nn += static_cast<double>(v[i]) * v[i]; }
            const T f = static_cast<T>(1.0 / std::sqrt(nn));
            for (int i = 0; i < K; ++i) s[row[i]] = v[i] * f;
        }
    });
    std::vector<T> all(lam);
    for (const int c : out.deflated) all.push_back(d[c]);
    out.order.resize(n);
    std::iota(out.order.begin(), out.order.end(), 0);
    std::stable_sort(out.order.begin(), out.order.end(), [&](int a, int b) { return all[a] < all[b]; });
    out.w.resize(n);
    for (int p = 0; p < n; ++p) out.w[p] = all[out.order[p]];
    return std::all_of(out.w.begin(), out.w.end(), [](T x) { return std::isfinite(x); });
}

/// Device memory freed at the end of the scope.
struct DeviceMemory {
    sycl::queue& q;
    std::vector<void*> p;
    template <class U> U* get(std::size_t k)
    {
        U* r = sycl::malloc_device<U>(std::max<std::size_t>(k, 1), q);
        if (r) p.push_back(r);
        return r;
    }
    void drop(void* x) { q.wait(); p.erase(std::find(p.begin(), p.end(), x)); sycl::free(x, q); }
    ~DeviceMemory() { q.wait(); for (void* x : p) sycl::free(x, q); }
};

/// Tridiagonal eigenproblem with the last merge on the card. d, e: host, destroyed; eigenvalues to d. host: buffer of n x n elements
/// (USM). Returns the first ncol eigenvectors (device memory, n x ncol, to be freed by the caller) or nullptr: not applicable.
template <class T>
T* stedcSplit(sycl::queue& q, int n, int ncol, T* d, T* e, T* host, int threads, const std::function<bool(int, T*, T*, T*)>& host_stedc)
{
    namespace blas = oneapi::mkl::blas::column_major;
    constexpr auto N_ = oneapi::mkl::transpose::nontrans;
    const int m = n / 2, m2 = n - m;
    const std::size_t nn = static_cast<std::size_t>(n) * n, mm = static_cast<std::size_t>(m) * m, ld = n;
    T nrm = 0;
    for (int i = 0; i < n; ++i) nrm = std::max({ nrm, std::fabs(d[i]), i + 1 < n ? std::fabs(e[i]) : T(0) });
    if (!(nrm > T(0)) || !std::isfinite(nrm)) return nullptr;
    for (int i = 0; i < n; ++i) { d[i] /= nrm; e[i] /= nrm; }
    const T rho = e[m - 1];
    d[m - 1] -= std::fabs(rho);
    d[m] -= std::fabs(rho);
    if (!host_stedc(m, d, e, host) || !host_stedc(m2, d + m, e + m, host + mm)) return nullptr;
    std::vector<T> z(n);
    for (int i = 0; i < m; ++i) z[i] = host[m - 1 + static_cast<std::size_t>(i) * m];
    for (int i = 0; i < m2; ++i) z[m + i] = host[mm + static_cast<std::size_t>(i) * m2];

    DeviceMemory mem { q, {} };
    T* X = mem.template get<T>(nn);
    T* H = mem.template get<T>(mm + static_cast<std::size_t>(m2) * m2);
    if (!X || !H) return nullptr;
    q.memcpy(H, host, sizeof(T) * (mm + static_cast<std::size_t>(m2) * m2));
    q.parallel_for(sycl::range<2>(n, n), [=](sycl::id<2> id) {   // X = diag(Q1, Q2)
        const std::size_t c = id[0], r = id[1];
        const std::size_t M = m, M2 = m2;
        X[r + c * ld] = c < M ? (r < M ? H[r + c * M] : T(0)) : (r < M ? T(0) : H[mm + r - M + (c - M) * M2]);
    }).wait_and_throw();   // the host buffer takes S next
    mem.drop(H);

    Merge<T> g;
    if (!mergeHost<T>(n, m, std::vector<T>(d, d + n), z, rho, threads, host, g)) return nullptr;
    const int K = static_cast<int>(g.kept.size()), nd = n - K, k12 = g.k1 + g.k2, k23 = K - g.k1, k1 = g.k1, nr = static_cast<int>(g.rot.size());
    const int kk = static_cast<int>(std::count_if(g.order.begin(), g.order.begin() + ncol, [K](int s) { return s < K; }));   // wanted columns of S

    int* map = mem.template get<int>(static_cast<std::size_t>(K) + nd + ncol);
    Rotation<T>* rot = mem.template get<Rotation<T>>(nr);
    T* P = mem.template get<T>(static_cast<std::size_t>(m) * k12 + static_cast<std::size_t>(m2) * k23);
    T* S = mem.template get<T>(static_cast<std::size_t>(K) * std::max(kk, 1));
    T* D = mem.template get<T>(ld * nd);
    if (!map || !rot || !P || !S || !D) return nullptr;
    std::vector<int> hm(g.kept);
    hm.insert(hm.end(), g.deflated.begin(), g.deflated.end());
    hm.insert(hm.end(), g.order.begin(), g.order.begin() + ncol);
    q.memcpy(map, hm.data(), sizeof(int) * hm.size());
    if (nr > 0) {
        q.memcpy(rot, g.rot.data(), sizeof(Rotation<T>) * nr);
        q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> r) {
            for (int i = 0; i < nr; ++i) {
                const Rotation<T> o = rot[i];
                T &a = X[r[0] + o.a * ld], &b = X[r[0] + o.b * ld];
                const T x = a, y = b;
                a = o.c * x + o.s * y;
                b = o.c * y - o.s * x;
            }
        });
    }
    T* P2 = P + static_cast<std::size_t>(m) * k12;
    if (k12 > 0)
        q.parallel_for(sycl::range<2>(k12, m), [=](sycl::id<2> id) { P[id[1] + id[0] * m] = X[id[1] + map[id[0]] * ld]; });
    if (k23 > 0)
        q.parallel_for(sycl::range<2>(k23, m2), [=](sycl::id<2> id) { P2[id[1] + id[0] * m2] = X[m + id[1] + map[k1 + id[0]] * ld]; });
    if (nd > 0)
        q.parallel_for(sycl::range<2>(nd, n), [=](sycl::id<2> id) { D[id[1] + id[0] * ld] = X[id[1] + map[K + id[0]] * ld]; });
    if (kk > 0) {
        q.memcpy(S, host, sizeof(T) * K * static_cast<std::size_t>(kk));
        if (k12 == 0 || k23 == 0) q.fill(X, T(0), ld * kk);
        if (k12 > 0) blas::gemm(q, N_, N_, m, kk, k12, T(1), P, m, S, K, T(0), X, n);
        if (k23 > 0) blas::gemm(q, N_, N_, m2, kk, k23, T(1), P2, m2, S + k1, K, T(0), X + m, n);
    }
    q.wait_and_throw();
    mem.drop(P);
    mem.drop(S);
    T* Z = sycl::malloc_device<T>(ld * ncol, q);
    if (!Z) return nullptr;
    q.parallel_for(sycl::range<2>(ncol, n), [=](sycl::id<2> id) {
        const int s = map[K + nd + id[0]];
        Z[id[1] + id[0] * ld] = s < K ? X[id[1] + s * ld] : D[id[1] + (s - K) * ld];
    }).wait_and_throw();
    for (int p = 0; p < n; ++p) d[p] = g.w[p] * nrm;
    return Z;
}
} // namespace syclrt::eig
