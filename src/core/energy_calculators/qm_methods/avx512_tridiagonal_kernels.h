/*
 * <Loops of the reduction to tridiagonal form>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). No include guard: avx512_tridiagonal.h includes this file once per instruction set, with CURCUMA_TRI_TARGET,
 * CURCUMA_TRI_BYTES (vector) and CURCUMA_TRI_COLUMNS (columns of the matrix at a time) defined.
 */
template <class T> struct Vec { typedef T type __attribute__((vector_size(CURCUMA_TRI_BYTES))); static constexpr int lanes = CURCUMA_TRI_BYTES / sizeof(T); };
template <class T> CURCUMA_TRI_TARGET inline typename Vec<T>::type load(const T* p)
{
    typename Vec<T>::type v;
    std::memcpy(&v, p, CURCUMA_TRI_BYTES);
    return v;
}

/// y += A x for columns j .. j + w - 1 (w <= 8) of the upper triangle and, for the same elements, of its transpose. Rows from ra on.
template <class T> CURCUMA_TRI_TARGET void symmetricColumns(const T* a, std::int64_t lda, int ra, int j, int w, const T* x, T* y)
{
    using V = typename Vec<T>::type;
    constexpr int L = Vec<T>::lanes;
    T s[8] = {};
    int end = ra;
    if (w == 8) {
        end = ra + std::max(0, j - ra) / L * L;
        for (int g = 0; g < 8; g += CURCUMA_TRI_COLUMNS) {   // as many columns at a time as the registers hold
            V t[CURCUMA_TRI_COLUMNS], S[CURCUMA_TRI_COLUMNS];
            for (int k = 0; k < CURCUMA_TRI_COLUMNS; ++k) { t[k] = V {} + x[j + g + k]; S[k] = V {}; }
            for (int i = ra; i < end; i += L) {
                const V X = load(x + i);
                V Y = load(y + i);
#pragma GCC unroll 8
                for (int k = 0; k < CURCUMA_TRI_COLUMNS; ++k) {
                    const V A = load(a + i + (g + k) * lda);
                    Y += A * t[k];
                    S[k] += A * X;
                }
                std::memcpy(y + i, &Y, CURCUMA_TRI_BYTES);
            }
            for (int k = 0; k < CURCUMA_TRI_COLUMNS; ++k) for (int l = 0; l < L; ++l) s[g + k] += S[k][l];
        }
    }
    for (int k = 0; k < w; ++k) {
        const T *c = a + k * lda, t = x[j + k];
        T u = s[k];
        for (int i = end; i < j + k; ++i) { y[i] += c[i] * t; u += c[i] * x[i]; }
        y[j + k] += u + c[j + k] * t;
    }
}

/// y -= P u, rows lo .. hi - 1, k columns
template <class T> CURCUMA_TRI_TARGET void subtractColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* u, T* y)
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
            std::memcpy(y + i, &Y, CURCUMA_TRI_BYTES);
        }
        for (; i < hi; ++i) y[i] -= p[i] * u[c] + p[i + ld] * u[c + 1] + p[i + 2 * ld] * u[c + 2] + p[i + 3 * ld] * u[c + 3];
    }
    for (; c < k; ++c) for (int i = lo; i < hi; ++i) y[i] -= P[i + c * ld] * u[c];
}

/// q = P^T v over the rows lo .. hi - 1, k columns
template <class T> CURCUMA_TRI_TARGET void projectColumns(const T* P, std::int64_t ld, int lo, int hi, int k, const T* v, T* q)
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

template <class T> CURCUMA_TRI_TARGET double dot(const T* a, const T* b, int lo, int hi)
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
