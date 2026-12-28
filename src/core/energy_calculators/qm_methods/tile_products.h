/*
 * <Products of small dense blocks: one block A, packed once, times many blocks B>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). For xtb_local_density.cpp: blocks of about 80 x 80 and 80 x 35 numbers. A is copied to aligned panels of
 * three vectors; Y += alpha A B then keeps 3 vectors x 8 columns (AVX-512) or 3 vectors x 4 columns (AVX2 with FMA) in registers. Other
 * processors: plain loops. The kernel is chosen at run time; the results differ by rounding. CURCUMA_TILES=avx2|plain: diagnostic.
 */
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#define CURCUMA_TILES_X86 1
#define CURCUMA_TILES_AVX512 __attribute__((target("avx512f,avx512bw,avx512vl,avx512dq")))
#define CURCUMA_TILES_AVX2 __attribute__((target("avx2,fma")))
#endif

namespace curcuma::xtb::tiles {

enum class Kernel { Plain, Avx2, Avx512 };
inline Kernel kernel()
{
    static const Kernel k = [] {
#ifdef CURCUMA_TILES_X86
        const char* e = std::getenv("CURCUMA_TILES");
        const std::string want = e ? e : "";
        const bool v4 = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512dq");
        if (v4 && want != "avx2" && want != "plain") return Kernel::Avx512;
        if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && want != "plain") return Kernel::Avx2;
#endif
        return Kernel::Plain;
    }();
    return k;
}

template <typename T> constexpr int kVec = 64 / sizeof(T);     ///< numbers per AVX-512 vector
template <typename T> constexpr int kPanel = 3 * kVec<T>;      ///< rows per panel; AVX2: half of it

/// Block A (m x k) in panels, padded with zeros.
template <typename T> struct Packed {
    std::vector<T> raw;
    T* x = nullptr;
    int m = 0, k = 0;
    /// from column-major a (m x k), or from its transpose (k x m)
    void set(const T* a, int rows, int cols, bool transposed)
    {
        m = rows; k = cols;
        const int P = kernel() == Kernel::Avx2 ? kPanel<T> / 2 : kPanel<T>;
        const std::size_t need = static_cast<std::size_t>((m + P - 1) / P) * P * k + kVec<T>;
        if (raw.size() < need) raw.resize(need);
        x = reinterpret_cast<T*>((reinterpret_cast<std::size_t>(raw.data()) + 63) / 64 * 64);
        T* to = x;
        for (int r = 0; r < m; r += P) {
            const int n = std::min(P, m - r);
            for (int c = 0; c < k; ++c, to += P) {
                if (transposed) for (int i = 0; i < n; ++i) to[i] = a[c + static_cast<std::size_t>(r + i) * k];
                else for (int i = 0; i < n; ++i) to[i] = a[r + i + static_cast<std::size_t>(c) * m];
                for (int i = n; i < P; ++i) to[i] = T(0);
            }
        }
    }
};

#ifdef CURCUMA_TILES_X86
template <typename T> struct Reg;
template <> struct Reg<double> {
    using V = __m512d;
    using M = __mmask8;
    CURCUMA_TILES_AVX512 static inline V zero() { return _mm512_setzero_pd(); }
    CURCUMA_TILES_AVX512 static inline V load(const double* p) { return _mm512_load_pd(p); }
    CURCUMA_TILES_AVX512 static inline V all(double v) { return _mm512_set1_pd(v); }
    CURCUMA_TILES_AVX512 static inline V fma(V a, V b, V c) { return _mm512_fmadd_pd(a, b, c); }
    CURCUMA_TILES_AVX512 static inline void add(double* p, M m, V a, V v) { _mm512_mask_storeu_pd(p, m, _mm512_fmadd_pd(a, v, _mm512_maskz_loadu_pd(m, p))); }
};
template <> struct Reg<float> {
    using V = __m512;
    using M = __mmask16;
    CURCUMA_TILES_AVX512 static inline V zero() { return _mm512_setzero_ps(); }
    CURCUMA_TILES_AVX512 static inline V load(const float* p) { return _mm512_load_ps(p); }
    CURCUMA_TILES_AVX512 static inline V all(float v) { return _mm512_set1_ps(v); }
    CURCUMA_TILES_AVX512 static inline V fma(V a, V b, V c) { return _mm512_fmadd_ps(a, b, c); }
    CURCUMA_TILES_AVX512 static inline void add(float* p, M m, V a, V v) { _mm512_mask_storeu_ps(p, m, _mm512_fmadd_ps(a, v, _mm512_maskz_loadu_ps(m, p))); }
};

/// Y(rows, NC) += alpha a b, one panel with NV vectors in use
template <typename T, int NV, int NC> CURCUMA_TILES_AVX512 void micro(int k, int rows, const T* a, const T* b, std::size_t ldb, T alpha, T* y, std::size_t ldy)
{
    using R = Reg<T>;
    typename R::V s[NC][NV];
#pragma GCC unroll 8
    for (int j = 0; j < NC; ++j)
#pragma GCC unroll 3
        for (int v = 0; v < NV; ++v) s[j][v] = R::zero();
    for (int l = 0; l < k; ++l, a += kPanel<T>) {
        typename R::V x[NV];
#pragma GCC unroll 3
        for (int v = 0; v < NV; ++v) x[v] = R::load(a + v * kVec<T>);
#pragma GCC unroll 8
        for (int j = 0; j < NC; ++j) {
            const typename R::V f = R::all(b[l + j * ldb]);
#pragma GCC unroll 3
            for (int v = 0; v < NV; ++v) s[j][v] = R::fma(x[v], f, s[j][v]);
        }
    }
    const typename R::V f = R::all(alpha);
    const int last = rows - (NV - 1) * kVec<T>;
    const typename R::M full = static_cast<typename R::M>(~0u), part = static_cast<typename R::M>((1u << last) - 1u);
#pragma GCC unroll 8
    for (int j = 0; j < NC; ++j)
#pragma GCC unroll 3
        for (int v = 0; v < NV; ++v) R::add(y + v * kVec<T> + j * ldy, v + 1 < NV ? full : part, f, s[j][v]);
}

template <typename T, int NV> CURCUMA_TILES_AVX512 void columns(int nc, int k, int rows, const T* a, const T* b, T alpha, T* y, std::size_t ldy)
{
    const std::size_t ldb = k;
    for (; nc >= 8; nc -= 8, b += 8 * ldb, y += 8 * ldy) micro<T, NV, 8>(k, rows, a, b, ldb, alpha, y, ldy);
    switch (nc) {
    case 7: micro<T, NV, 7>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 6: micro<T, NV, 6>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 5: micro<T, NV, 5>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 4: micro<T, NV, 4>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 3: micro<T, NV, 3>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 2: micro<T, NV, 2>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 1: micro<T, NV, 1>(k, rows, a, b, ldb, alpha, y, ldy); break;
    default: break;
    }
}

/// The same with AVX2: 16 registers, so 3 vectors x 4 columns.
template <typename T> struct Reg2;
template <> struct Reg2<double> {
    using V = __m256d;
    static constexpr int W = 4;
    CURCUMA_TILES_AVX2 static inline V zero() { return _mm256_setzero_pd(); }
    CURCUMA_TILES_AVX2 static inline V load(const double* p) { return _mm256_load_pd(p); }
    CURCUMA_TILES_AVX2 static inline V all(double v) { return _mm256_set1_pd(v); }
    CURCUMA_TILES_AVX2 static inline V fma(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }
    CURCUMA_TILES_AVX2 static inline void add(double* p, V a, V v) { _mm256_storeu_pd(p, _mm256_fmadd_pd(a, v, _mm256_loadu_pd(p))); }
    CURCUMA_TILES_AVX2 static inline void store(double* p, V v) { _mm256_store_pd(p, v); }
};
template <> struct Reg2<float> {
    using V = __m256;
    static constexpr int W = 8;
    CURCUMA_TILES_AVX2 static inline V zero() { return _mm256_setzero_ps(); }
    CURCUMA_TILES_AVX2 static inline V load(const float* p) { return _mm256_load_ps(p); }
    CURCUMA_TILES_AVX2 static inline V all(float v) { return _mm256_set1_ps(v); }
    CURCUMA_TILES_AVX2 static inline V fma(V a, V b, V c) { return _mm256_fmadd_ps(a, b, c); }
    CURCUMA_TILES_AVX2 static inline void add(float* p, V a, V v) { _mm256_storeu_ps(p, _mm256_fmadd_ps(a, v, _mm256_loadu_ps(p))); }
    CURCUMA_TILES_AVX2 static inline void store(float* p, V v) { _mm256_store_ps(p, v); }
};

template <typename T, int NV, int NC> CURCUMA_TILES_AVX2 void micro2(int k, int rows, const T* a, const T* b, std::size_t ldb, T alpha, T* y, std::size_t ldy)
{
    using R = Reg2<T>;
    typename R::V s[NC][NV];
#pragma GCC unroll 4
    for (int j = 0; j < NC; ++j)
#pragma GCC unroll 3
        for (int v = 0; v < NV; ++v) s[j][v] = R::zero();
    for (int l = 0; l < k; ++l, a += 3 * R::W) {
        typename R::V x[NV];
#pragma GCC unroll 3
        for (int v = 0; v < NV; ++v) x[v] = R::load(a + v * R::W);
#pragma GCC unroll 4
        for (int j = 0; j < NC; ++j) {
            const typename R::V f = R::all(b[l + j * ldb]);
#pragma GCC unroll 3
            for (int v = 0; v < NV; ++v) s[j][v] = R::fma(x[v], f, s[j][v]);
        }
    }
    const typename R::V f = R::all(alpha);
    const int last = rows - (NV - 1) * R::W;
#pragma GCC unroll 4
    for (int j = 0; j < NC; ++j) {
        T* to = y + j * ldy;
#pragma GCC unroll 3
        for (int v = 0; v + 1 < NV; ++v) R::add(to + v * R::W, f, s[j][v]);
        to += (NV - 1) * R::W;
        if (last == R::W) { R::add(to, f, s[j][NV - 1]); continue; }
        alignas(32) T part[R::W];
        R::store(part, s[j][NV - 1]);
        for (int i = 0; i < last; ++i) to[i] += alpha * part[i];
    }
}

template <typename T, int NV> CURCUMA_TILES_AVX2 void columns2(int nc, int k, int rows, const T* a, const T* b, T alpha, T* y, std::size_t ldy)
{
    const std::size_t ldb = k;
    for (; nc >= 4; nc -= 4, b += 4 * ldb, y += 4 * ldy) micro2<T, NV, 4>(k, rows, a, b, ldb, alpha, y, ldy);
    switch (nc) {
    case 3: micro2<T, NV, 3>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 2: micro2<T, NV, 2>(k, rows, a, b, ldb, alpha, y, ldy); break;
    case 1: micro2<T, NV, 1>(k, rows, a, b, ldb, alpha, y, ldy); break;
    default: break;
    }
}
#endif

/// Y (m x nc) += alpha A B, B (k x nc), all column-major without gaps
template <typename T> void multiply(const Packed<T>& A, const T* b, int nc, T alpha, T* y)
{
    const Kernel use = kernel();
    const int P = use == Kernel::Avx2 ? kPanel<T> / 2 : kPanel<T>;
    const T* a = A.x;
    for (int r = 0; r < A.m; r += P, a += static_cast<std::size_t>(P) * A.k) {
        const int rows = std::min(P, A.m - r);
#ifdef CURCUMA_TILES_X86
        const int nv = (3 * rows + P - 1) / P;   // vectors in use
        if (use == Kernel::Avx512) {
            if (nv == 3) columns<T, 3>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            else if (nv == 2) columns<T, 2>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            else columns<T, 1>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            continue;
        }
        if (use == Kernel::Avx2) {
            if (nv == 3) columns2<T, 3>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            else if (nv == 2) columns2<T, 2>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            else columns2<T, 1>(nc, A.k, rows, a, b, alpha, y + r, A.m);
            continue;
        }
#endif
        for (int j = 0; j < nc; ++j) {
            T s[kPanel<T>] = {};
            const T* bj = b + static_cast<std::size_t>(j) * A.k;
            for (int l = 0; l < A.k; ++l) for (int i = 0; i < P; ++i) s[i] += a[i + static_cast<std::size_t>(l) * P] * bj[l];
            for (int i = 0; i < rows; ++i) y[r + i + static_cast<std::size_t>(j) * A.m] += alpha * s[i];
        }
    }
}

} // namespace curcuma::xtb::tiles
