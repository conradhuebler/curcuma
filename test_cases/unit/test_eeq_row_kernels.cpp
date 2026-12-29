/*
 * <Row kernels of the EEQ matrix-vector product: AVX-512, AVX2 and plain code give the same bits>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026)
 */
#include "src/core/energy_calculators/ff_methods/eeq_row_kernels.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <vector>

using namespace curcuma_eeq_rows;
static int s_failed = 0;
static void check(bool ok, const char* what, int nd, int nr) { if (!ok) { std::printf("FAIL %s nd %d nr %d\n", what, nd, nr); ++s_failed; } }

#ifdef CURCUMA_SIMD_X86
template <class T> static void stored(int nd, int nr, bool v3, bool v4)
{
    std::vector<T> a(nd + nr + 1);
    std::vector<double> x(nd + nr + 1), t0(nr + 1, 0.1), t1 = t0, t2 = t0;
    for (int i = 0; i < nd + nr; ++i) { a[i] = static_cast<T>(1.0 / (1.3 + (i * 7919) % 101)); x[i] = std::sin(0.37 * i); }
    const double s = storedRowPlain(a.data(), nd, nr, x.data(), 0.7, t0.data());
    if (v3) { const double r = storedRowAvx2(a.data(), nd, nr, x.data(), 0.7, t1.data()); check(r == s && t1 == t0, "stored row AVX2", nd, nr); }
    if (v4) { const double r = storedRowAvx512(a.data(), nd, nr, x.data(), 0.7, t2.data()); check(r == s && t2 == t0, "stored row AVX-512", nd, nr); }
}

/// Near lanes and diagonal: any fixed function of the pair does, here erf(r)/r.
static void near(const FreeRow& w, int j0, unsigned far, double* a)
{
    for (int l = 0; l < 8; ++l) {
        const int j = j0 + l;
        const double dx = w.X[w.i] - w.X[j], dy = w.Y[w.i] - w.Y[j], dz = w.Z[w.i] - w.Z[j];
        const double r = std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
        if (j == w.i) a[l] = w.diag;
        else if (!((far >> l) & 1u)) a[l] = std::erf(r) / r;
    }
}

static void freeRows(int i, int nd, int nr, bool v3, bool v4)
{
    const int n = nd + nr;
    std::vector<double> X(n + 8), Y(n + 8), Z(n + 8), al(n + 8), x(n + 8), t0(nr + 1, 0.1), t1 = t0, t2 = t0;
    for (int k = 0; k < n; ++k) { X[k] = 2.1 * (k % 11); Y[k] = 1.9 * ((k / 11) % 13); Z[k] = 2.3 * (k / 143) + 0.1 * (k % 3); al[k] = 0.3 + 0.2 * (k % 4); x[k] = std::sin(0.37 * k); }
    const FreeRow w { X.data(), Y.data(), Z.data(), al.data(), i, 1.7, 42.25, near };
    double a0[8] = {}, a1[8] = {}, a2[8] = {};
    int far_lanes = 0;
    for (int j = 0; j < n; j += 8) {   // the scalar statements of the element
        double v[8]; unsigned far = 0;
        for (int l = 0; l < 8; ++l) {
            const double dx = X[i] - X[j + l], dy = Y[i] - Y[j + l], dz = Z[i] - Z[j + l];
            const double r = std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
            if (r * r >= 42.25 * (al[i] + al[j + l])) { far |= 1u << l; v[l] = 1.0 / r; ++far_lanes; }
        }
        near(w, j, far, v);
        for (int l = 0; l < 8; ++l) {
            a0[l] = std::fma(v[l], x[j + l], a0[l]);
            if (j >= nd) t0[j - nd + l] = std::fma(v[l], 0.7, t0[j - nd + l]);
        }
    }
    check(far_lanes > 0 && far_lanes < n, "test geometry has near and far pairs", nd, nr);
    if (v3) { freeRowAvx2(w, 0, nd, nr, x.data(), 0.7, t1.data(), a1); check(!std::memcmp(a0, a1, sizeof a0) && t1 == t0, "matrix-free row AVX2", nd, nr); }
    if (v4) { freeRowAvx512(w, 0, nd, nr, x.data(), 0.7, t2.data(), a2); check(!std::memcmp(a0, a2, sizeof a0) && t2 == t0, "matrix-free row AVX-512", nd, nr); }
}
/// 1/r block row in FP32 against FP64 sums: relative error of the sums below 2e-6.
static void farBlocks(bool v3, bool v4)
{
    const int n = 640, i0 = 128;
    std::vector<float> X(n), Y(n), Z(n), x(n);
    for (int k = 0; k < n; ++k) { X[k] = 2.1f * (k % 11); Y[k] = 1.9f * ((k / 11) % 13); Z[k] = 2.3f * (k / 143); x[k] = 0.2f + 0.1f * (k % 5); }
    std::vector<double> t0(n, 0.0), own0(kBlock32, 0.0);
    for (int i = i0; i < i0 + kBlock32; ++i)
        for (int j = i0; j < n; ++j) {
            if (i == j) continue;
            const double dx = double(X[i]) - X[j], dy = double(Y[i]) - Y[j], dz = double(Z[i]) - Z[j], a = 1.0 / std::sqrt(dx * dx + dy * dy + dz * dz);
            own0[i - i0] += a * x[j];
            if (j >= i0 + kBlock32) t0[j] += a * x[i];
        }
    const auto run = [&](void (*f)(const float*, const float*, const float*, const float*, int, int, float*, float*), const char* what) {
        std::vector<float> t(n, 0.0f);
        float own[kBlock32];
        f(X.data(), Y.data(), Z.data(), x.data(), i0, n, t.data(), own);
        double e = 0.0;
        for (int k = 0; k < kBlock32; ++k) e = std::max(e, std::abs(own[k] / own0[k] - 1.0));
        for (int j = i0 + kBlock32; j < n; ++j) e = std::max(e, std::abs(t[j] / t0[j] - 1.0));
        check(e < 2e-6, what, kBlock32, n);
    };
    run(farBlockPlain, "FP32 block plain");
    if (v3) run(farBlockAvx2, "FP32 block AVX2");
    if (v4) run(farBlockAvx512, "FP32 block AVX-512");
}
#endif

int main()
{
#ifdef CURCUMA_SIMD_X86
    const bool v3 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    const bool v4 = curcuma::simd::level() == curcuma::simd::Level::Avx512;
    for (int nd : { 64, 61, 8, 3 })
        for (int nr : { 0, 5, 8, 1003 })
            if (nd % 8 == 0 || nr == 0) { stored<double>(nd, nr, v3, v4); stored<float>(nd, nr, v3, v4); }
    for (int i : { 0, 13, 63 }) { freeRows(i, 64, 0, v3, v4); freeRows(i, 64, 1400, v3, v4); }
    farBlocks(v3, v4);
    std::printf("AVX2 %s, AVX-512 %s\n", v3 ? "checked" : "not available", v4 ? "checked" : "not available");
#endif
    if (!s_failed) std::printf("ALL EEQ ROW KERNEL CHECKS PASSED\n");
    return s_failed != 0;
}
