/*
 * <Row kernels of the EEQ matrix-vector product, vector instructions chosen at run time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). One stored row of the symmetric product y = A x of the projected CG (eeq_solver.cpp):
 *   returns s = sum_j a_j x_j (8 lanes, lane l takes j = l mod 8, fixed lane sum, scalar tail) and
 *   updates t_j = fma(a_j, x_i, t_j) for the columns after the diagonal tile.
 *
 * Reason: without -march flags std::fma is a call into the math library, about 17 times slower than the instruction. The same
 * statements are compiled here for AVX-512, AVX2 and the build's own flags; every sum is an explicit fused multiply-add in a
 * fixed order, so all three give the same bits. CURCUMA_SIMD=avx2|plain selects a lower level (simd_level.h).
 */
#pragma once

#include "src/core/energy_calculators/qm_methods/simd_level.h"

#include <cmath>
#include <vector>

namespace curcuma_eeq_rows {

/// Exact far field: element 1/r where r*r >= X2 (alpha_i + alpha_j). Row i of the matrix-free product, eight columns per step.
struct FreeRow {
    const double *X, *Y, *Z, *alpha;
    int i;
    double diag, far_x2;
    /// Elements of the lanes outside the far field (bit l of far not set), columns j0..j0+7; scalar code of the caller.
    void (*near)(const FreeRow& row, int j0, unsigned far, double* a);
};

#if defined(__GNUC__) || defined(__clang__)
#define CURCUMA_ROW_INLINE inline __attribute__((always_inline))
#define CURCUMA_ROW_NOINLINE __attribute__((noinline))
#define CURCUMA_ROW_RESTRICT __restrict__
#else
#define CURCUMA_ROW_INLINE inline
#define CURCUMA_ROW_NOINLINE
#define CURCUMA_ROW_RESTRICT
#endif

/// @param nd columns of the diagonal tile (dot product only); @param nr columns after it (dot product and update of t)
template <class T>
CURCUMA_ROW_INLINE double storedRowBody(const T* CURCUMA_ROW_RESTRICT ar, int nd, int nr, const double* CURCUMA_ROW_RESTRICT xd,
                                        double xv, double* CURCUMA_ROW_RESTRICT t)
{
    double acc[8] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    const int nd8 = nd & ~7, nr8 = nr & ~7;
    for (int j = 0; j < nd8; j += 8)
        for (int l = 0; l < 8; ++l) acc[l] = std::fma(static_cast<double>(ar[j + l]), xd[j + l], acc[l]);
    const T* CURCUMA_ROW_RESTRICT br = ar + nd;
    const double* CURCUMA_ROW_RESTRICT xr = xd + nd;
    for (int j = 0; j < nr8; j += 8)
        for (int l = 0; l < 8; ++l) {
            const double a = static_cast<double>(br[j + l]);
            acc[l] = std::fma(a, xr[j + l], acc[l]);
            t[j + l] = std::fma(a, xv, t[j + l]);
        }
    double s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (int j = nd8; j < nd; ++j) s = std::fma(static_cast<double>(ar[j]), xd[j], s);
    for (int j = nr8; j < nr; ++j) {
        const double a = static_cast<double>(br[j]);
        s = std::fma(a, xr[j], s);
        t[j] = std::fma(a, xv, t[j]);
    }
    return s;
}

template <class T> CURCUMA_ROW_NOINLINE double storedRowPlain(const T* ar, int nd, int nr, const double* xd, double xv, double* t)
{ return storedRowBody(ar, nd, nr, xd, xv, t); }

#ifdef CURCUMA_SIMD_X86
#define CURCUMA_ROW_AVX512 __attribute__((noinline, target("avx512f,avx512bw,avx512vl,avx512dq,avx2,fma")))
#define CURCUMA_ROW_AVX2 __attribute__((noinline, target("avx2,fma")))

#define CURCUMA_ROW_LOAD __attribute__((always_inline, target("avx512f,avx512bw,avx512vl,avx512dq,avx2,fma")))
CURCUMA_ROW_LOAD inline __m512d load8(const double* p) { return _mm512_loadu_pd(p); }
CURCUMA_ROW_LOAD inline __m512d load8(const float* p) { return _mm512_cvtps_pd(_mm256_loadu_ps(p)); }

/// The lane loops of storedRowBody written with one register (GCC vectorises the FP32 form only in part).
template <class T> CURCUMA_ROW_AVX512 double storedRowAvx512(const T* ar, int nd, int nr, const double* xd, double xv, double* t)
{
    __m512d sum = _mm512_setzero_pd();
    const int nd8 = nd & ~7, nr8 = nr & ~7;
    for (int j = 0; j < nd8; j += 8) sum = _mm512_fmadd_pd(load8(ar + j), _mm512_loadu_pd(xd + j), sum);
    const T* br = ar + nd;
    const double* xr = xd + nd;
    const __m512d v = _mm512_set1_pd(xv);
    for (int j = 0; j < nr8; j += 8) {
        const __m512d a = load8(br + j);
        sum = _mm512_fmadd_pd(a, _mm512_loadu_pd(xr + j), sum);
        _mm512_storeu_pd(t + j, _mm512_fmadd_pd(a, v, _mm512_loadu_pd(t + j)));
    }
    alignas(64) double acc[8];
    _mm512_store_pd(acc, sum);
    double s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (int j = nd8; j < nd; ++j) s = std::fma(static_cast<double>(ar[j]), xd[j], s);
    for (int j = nr8; j < nr; ++j) {
        const double a = static_cast<double>(br[j]);
        s = std::fma(a, xr[j], s);
        t[j] = std::fma(a, xv, t[j]);
    }
    return s;
}
template <class T> CURCUMA_ROW_AVX2 double storedRowAvx2(const T* ar, int nd, int nr, const double* xd, double xv, double* t)
{ return storedRowBody(ar, nd, nr, xd, xv, t); }

/// Matrix-free row, whole groups of eight columns only: nd and nr are multiples of 8, the caller adds the tail. Distances in the FMA
/// order of the matrix build, square root and division correctly rounded: same bits as the scalar element. acc: the eight lane sums.
CURCUMA_ROW_AVX512 inline void freeRowAvx512(const FreeRow& w, int j0, int nd, int nr, const double* x, double xv, double* t, double* acc)
{
    const __m512d xi = _mm512_set1_pd(w.X[w.i]), yi = _mm512_set1_pd(w.Y[w.i]), zi = _mm512_set1_pd(w.Z[w.i]);
    const __m512d ai = _mm512_set1_pd(w.alpha[w.i]), x2 = _mm512_set1_pd(w.far_x2), one = _mm512_set1_pd(1.0), v = _mm512_set1_pd(xv);
    __m512d sum = _mm512_loadu_pd(acc);
    for (int j = 0; j < nd + nr; j += 8) {
        const int c = j0 + j;
        const __m512d dx = _mm512_sub_pd(xi, _mm512_loadu_pd(w.X + c)), dy = _mm512_sub_pd(yi, _mm512_loadu_pd(w.Y + c));
        const __m512d dz = _mm512_sub_pd(zi, _mm512_loadu_pd(w.Z + c));
        const __m512d r = _mm512_sqrt_pd(_mm512_fmadd_pd(dz, dz, _mm512_fmadd_pd(dy, dy, _mm512_mul_pd(dx, dx))));
        const unsigned far = _mm512_cmp_pd_mask(_mm512_mul_pd(r, r), _mm512_mul_pd(x2, _mm512_add_pd(ai, _mm512_loadu_pd(w.alpha + c))), _CMP_GE_OQ);
        __m512d a = _mm512_div_pd(one, r);
        if (far != 0xFFu) {
            alignas(64) double b[8];
            _mm512_store_pd(b, a);
            w.near(w, c, far, b);
            a = _mm512_load_pd(b);
        }
        sum = _mm512_fmadd_pd(a, _mm512_loadu_pd(x + j), sum);
        if (j >= nd) _mm512_storeu_pd(t + j - nd, _mm512_fmadd_pd(a, v, _mm512_loadu_pd(t + j - nd)));
    }
    _mm512_storeu_pd(acc, sum);
}
CURCUMA_ROW_AVX2 inline void freeRowAvx2(const FreeRow& w, int j0, int nd, int nr, const double* x, double xv, double* t, double* acc)
{
    const __m256d xi = _mm256_set1_pd(w.X[w.i]), yi = _mm256_set1_pd(w.Y[w.i]), zi = _mm256_set1_pd(w.Z[w.i]);
    const __m256d ai = _mm256_set1_pd(w.alpha[w.i]), x2 = _mm256_set1_pd(w.far_x2), one = _mm256_set1_pd(1.0), v = _mm256_set1_pd(xv);
    __m256d sum[2] = { _mm256_loadu_pd(acc), _mm256_loadu_pd(acc + 4) };
    for (int j = 0; j < nd + nr; j += 8) {
        __m256d a[2];
        unsigned far = 0;
        for (int h = 0; h < 2; ++h) {
            const int c = j0 + j + 4 * h;
            const __m256d dx = _mm256_sub_pd(xi, _mm256_loadu_pd(w.X + c)), dy = _mm256_sub_pd(yi, _mm256_loadu_pd(w.Y + c));
            const __m256d dz = _mm256_sub_pd(zi, _mm256_loadu_pd(w.Z + c));
            const __m256d r = _mm256_sqrt_pd(_mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx))));
            const __m256d m = _mm256_cmp_pd(_mm256_mul_pd(r, r), _mm256_mul_pd(x2, _mm256_add_pd(ai, _mm256_loadu_pd(w.alpha + c))), _CMP_GE_OQ);
            far |= static_cast<unsigned>(_mm256_movemask_pd(m)) << (4 * h);
            a[h] = _mm256_div_pd(one, r);
        }
        if (far != 0xFFu) {
            alignas(64) double b[8];
            _mm256_store_pd(b, a[0]); _mm256_store_pd(b + 4, a[1]);
            w.near(w, j0 + j, far, b);
            a[0] = _mm256_load_pd(b); a[1] = _mm256_load_pd(b + 4);
        }
        for (int h = 0; h < 2; ++h) {
            sum[h] = _mm256_fmadd_pd(a[h], _mm256_loadu_pd(x + j + 4 * h), sum[h]);
            if (j >= nd) { double* p = t + j - nd + 4 * h; _mm256_storeu_pd(p, _mm256_fmadd_pd(a[h], v, _mm256_loadu_pd(p))); }
        }
    }
    _mm256_storeu_pd(acc, sum[0]); _mm256_storeu_pd(acc + 4, sum[1]);
}
#endif

template <class T> inline double storedRow(const T* ar, int nd, int nr, const double* xd, double xv, double* t)
{
#ifdef CURCUMA_SIMD_X86
    switch (curcuma::simd::level()) {
    case curcuma::simd::Level::Avx512: return storedRowAvx512(ar, nd, nr, xd, xv, t);
    case curcuma::simd::Level::Avx2: return storedRowAvx2(ar, nd, nr, xd, xv, t);
    default: break;
    }
#endif
    return storedRowPlain(ar, nd, nr, xd, xv, t);
}

/// @return false = no vector instructions, nothing done
inline bool freeRow(const FreeRow& w, int j0, int nd, int nr, const double* x, double xv, double* t, double* acc)
{
#ifdef CURCUMA_SIMD_X86
    switch (curcuma::simd::level()) {
    case curcuma::simd::Level::Avx512: freeRowAvx512(w, j0, nd, nr, x, xv, t, acc); return true;
    case curcuma::simd::Level::Avx2: freeRowAvx2(w, j0, nd, nr, x, xv, t, acc); return true;
    default: break;
    }
#endif
    return false;
}

// ---------------------------------------------------------------------------------------------------------------------------
// Claude Generated (Dec 29, 2026): block row of the matrix-free FP32 product, element 1/r for every pair (r > 0). The difference
// to erf(gamma r)/r of the near pairs and the diagonal are added by the caller. kBlock32 rows i0.., all columns j >= i0:
//   own[i - i0] = sum_{j >= i0} x_j / r_ij        (fixed lanes, independent of the thread count)
//   t[j]       += sum_i x_i / r_ij  for j >= i0 + kBlock32
// Arrays are padded to a multiple of kBlock32 with x = 0 and far coordinates; coordinates relative to the block (small numbers,
// so near distances keep their digits). 1/sqrt: estimate plus one Newton step, so the last bit depends on the instruction set.
// ---------------------------------------------------------------------------------------------------------------------------
inline constexpr int kBlock32 = 64;

inline void farBlockPlain(const float* X, const float* Y, const float* Z, const float* x, int i0, int npad, float* t, float* own)
{
    for (int i = i0; i < i0 + kBlock32; ++i) {
        float sum[16] = {};
        for (int j = i0; j < npad; j += 16) {
            float a[16];
            for (int l = 0; l < 16; ++l) {
                const float dx = X[i] - X[j + l], dy = Y[i] - Y[j + l], dz = Z[i] - Z[j + l];
                const float r2 = dx * dx + dy * dy + dz * dz;
                a[l] = r2 > 0.0f ? 1.0f / std::sqrt(r2) : 0.0f;
            }
            for (int l = 0; l < 16; ++l) sum[l] += a[l] * x[j + l];
            if (j >= i0 + kBlock32) for (int l = 0; l < 16; ++l) t[j + l] += a[l] * x[i];
        }
        float s = 0.0f;
        for (int l = 0; l < 16; ++l) s += sum[l];
        own[i - i0] = s;
    }
}

#ifdef CURCUMA_SIMD_X86
CURCUMA_ROW_LOAD inline __m512 inverseR(__m512 dx, __m512 dy, __m512 dz)
{
    const __m512 r2 = _mm512_fmadd_ps(dx, dx, _mm512_fmadd_ps(dy, dy, _mm512_mul_ps(dz, dz)));
    const __m512 y = _mm512_maskz_rsqrt14_ps(_mm512_cmp_ps_mask(r2, _mm512_setzero_ps(), _CMP_GT_OQ), r2);
    const __m512 e = _mm512_fnmadd_ps(_mm512_mul_ps(r2, y), y, _mm512_set1_ps(1.0f));
    return _mm512_fmadd_ps(_mm512_mul_ps(y, _mm512_set1_ps(0.5f)), e, y);
}
CURCUMA_ROW_AVX512 inline void farBlockAvx512(const float* X, const float* Y, const float* Z, const float* x, int i0, int npad, float* t, float* own)
{
    constexpr int R = 4;
    for (int i = i0; i < i0 + kBlock32; i += R) {
        __m512 xi[R], yi[R], zi[R], qi[R], sum[R];
        for (int r = 0; r < R; ++r) {
            xi[r] = _mm512_set1_ps(X[i + r]); yi[r] = _mm512_set1_ps(Y[i + r]); zi[r] = _mm512_set1_ps(Z[i + r]);
            qi[r] = _mm512_set1_ps(x[i + r]); sum[r] = _mm512_setzero_ps();
        }
        for (int j = i0; j < npad; j += 16) {
            const __m512 xj = _mm512_loadu_ps(X + j), yj = _mm512_loadu_ps(Y + j), zj = _mm512_loadu_ps(Z + j), qj = _mm512_loadu_ps(x + j);
            const bool both = j >= i0 + kBlock32;
            __m512 tj = both ? _mm512_loadu_ps(t + j) : _mm512_setzero_ps();
#pragma GCC unroll 4
            for (int r = 0; r < R; ++r) {
                const __m512 a = inverseR(_mm512_sub_ps(xi[r], xj), _mm512_sub_ps(yi[r], yj), _mm512_sub_ps(zi[r], zj));
                sum[r] = _mm512_fmadd_ps(a, qj, sum[r]);
                tj = _mm512_fmadd_ps(a, qi[r], tj);
            }
            if (both) _mm512_storeu_ps(t + j, tj);
        }
        for (int r = 0; r < R; ++r) own[i + r - i0] = _mm512_reduce_add_ps(sum[r]);
    }
}
CURCUMA_ROW_AVX2 inline void farBlockAvx2(const float* X, const float* Y, const float* Z, const float* x, int i0, int npad, float* t, float* own)
{
    constexpr int R = 2;
    const __m256 one = _mm256_set1_ps(1.0f), half = _mm256_set1_ps(0.5f);
    for (int i = i0; i < i0 + kBlock32; i += R) {
        __m256 xi[R], yi[R], zi[R], qi[R], sum[R];
        for (int r = 0; r < R; ++r) {
            xi[r] = _mm256_set1_ps(X[i + r]); yi[r] = _mm256_set1_ps(Y[i + r]); zi[r] = _mm256_set1_ps(Z[i + r]);
            qi[r] = _mm256_set1_ps(x[i + r]); sum[r] = _mm256_setzero_ps();
        }
        for (int j = i0; j < npad; j += 8) {
            const bool both = j >= i0 + kBlock32;
            __m256 tj = both ? _mm256_loadu_ps(t + j) : _mm256_setzero_ps();
#pragma GCC unroll 2
            for (int r = 0; r < R; ++r) {
                const __m256 dx = _mm256_sub_ps(xi[r], _mm256_loadu_ps(X + j)), dy = _mm256_sub_ps(yi[r], _mm256_loadu_ps(Y + j));
                const __m256 dz = _mm256_sub_ps(zi[r], _mm256_loadu_ps(Z + j));
                const __m256 r2 = _mm256_fmadd_ps(dx, dx, _mm256_fmadd_ps(dy, dy, _mm256_mul_ps(dz, dz)));
                const __m256 y = _mm256_and_ps(_mm256_rsqrt_ps(r2), _mm256_cmp_ps(r2, _mm256_setzero_ps(), _CMP_GT_OQ));
                const __m256 a = _mm256_fmadd_ps(_mm256_mul_ps(y, half), _mm256_fnmadd_ps(_mm256_mul_ps(r2, y), y, one), y);
                sum[r] = _mm256_fmadd_ps(a, _mm256_loadu_ps(x + j), sum[r]);
                tj = _mm256_fmadd_ps(a, qi[r], tj);
            }
            if (both) _mm256_storeu_ps(t + j, tj);
        }
        for (int r = 0; r < R; ++r) {
            alignas(32) float v[8];
            _mm256_store_ps(v, sum[r]);
            own[i + r - i0] = ((v[0] + v[4]) + (v[2] + v[6])) + ((v[1] + v[5]) + (v[3] + v[7]));
        }
    }
}
/// Columns of row i that may lie outside the exact far field (test with a margin, the caller decides).
CURCUMA_ROW_AVX2 inline void nearCandidates(const FreeRow& w, int j_begin, int j_end, std::vector<int>& out)
{
    const __m256d xi = _mm256_set1_pd(w.X[w.i]), yi = _mm256_set1_pd(w.Y[w.i]), zi = _mm256_set1_pd(w.Z[w.i]);
    const __m256d ai = _mm256_set1_pd(w.alpha[w.i]), x2 = _mm256_set1_pd(w.far_x2 * (1.0 + 1e-9));
    int j = j_begin;
    for (; j + 4 <= j_end; j += 4) {
        const __m256d dx = _mm256_sub_pd(xi, _mm256_loadu_pd(w.X + j)), dy = _mm256_sub_pd(yi, _mm256_loadu_pd(w.Y + j));
        const __m256d dz = _mm256_sub_pd(zi, _mm256_loadu_pd(w.Z + j));
        const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
        unsigned m = static_cast<unsigned>(_mm256_movemask_pd(_mm256_cmp_pd(r2, _mm256_mul_pd(x2, _mm256_add_pd(ai, _mm256_loadu_pd(w.alpha + j))), _CMP_LE_OQ)));
        for (; m; m &= m - 1) out.push_back(j + __builtin_ctz(m));
    }
    for (; j < j_end; ++j) out.push_back(j);
}
#endif

inline void farBlock(const float* X, const float* Y, const float* Z, const float* x, int i0, int npad, float* t, float* own)
{
#ifdef CURCUMA_SIMD_X86
    switch (curcuma::simd::level()) {
    case curcuma::simd::Level::Avx512: farBlockAvx512(X, Y, Z, x, i0, npad, t, own); return;
    case curcuma::simd::Level::Avx2: farBlockAvx2(X, Y, Z, x, i0, npad, t, own); return;
    default: break;
    }
#endif
    farBlockPlain(X, Y, Z, x, i0, npad, t, own);
}

/// Appends the columns j_begin <= j < j_end of row i that may be near (a superset; every column without vector instructions).
inline void nearColumns(const FreeRow& w, int j_begin, int j_end, std::vector<int>& out)
{
#ifdef CURCUMA_SIMD_X86
    if (curcuma::simd::level() != curcuma::simd::Level::Plain) { nearCandidates(w, j_begin, j_end, out); return; }
#endif
    for (int j = j_begin; j < j_end; ++j) out.push_back(j);
}

} // namespace curcuma_eeq_rows
