/*
 * <Two-body dispersion of D4 with charge dependent references, eight atom pairs at a time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). With the reference weights W(i, a) of the atoms and A = s6 / (r^6 + R0^6) + s8 r4r2_ij / (r^8 + R0^8):
 *     E = - 1/2 sum_ij C6_ij A(r_ij),   C6_ij = sum_ab W(i, a) C6ref(a, b) W(j, b),   R0 = a1 sqrt(r4r2_ij) + a2.
 * The atoms are sorted by element, so everything that depends on a pair of elements is constant in a run over j. The places of an element
 * are filled up to a multiple of 8 with atoms far away and without weights.
 */
#pragma once

#include "src/core/energy_calculators/vector_select.h"

// Dec 2026: no clones in a build that targets AVX-512 anyway (-march=native): there GCC 16.2.1 stops with an internal
// compiler error (expand_fn_using_insn) in the "default" clone of gradient().
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && !defined(__AVX512F__)
#define CURCUMA_D4_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
#else
#define CURCUMA_D4_CLONES
#endif

namespace curcuma::d4pair {

typedef double V __attribute__((vector_size(64), aligned(8), may_alias));
typedef long long L __attribute__((vector_size(64), aligned(8), may_alias));

/// Constants of a pair of elements.
struct Kind {
    double s6, s8r4r2, r06, r08, cutoff2;   ///< s6, s8 r4r2_ij, R0^6, R0^8, squared cutoff
};

/// A(r) for the pairs of the point p with the places [0, n) of one element; 0 beyond the cutoff and for the atom itself.
CURCUMA_D4_CLONES inline void damping(int n, const double* x, const double* y, const double* z, const double* p, const Kind& k, double* A)
{
    for (int j = 0; j < n; j += 8) {
        const V dx = *reinterpret_cast<const V*>(x + j) - p[0], dy = *reinterpret_cast<const V*>(y + j) - p[1], dz = *reinterpret_cast<const V*>(z + j) - p[2];
        const V r2 = dx * dx + dy * dy + dz * dz, r6 = r2 * r2 * r2;
        const V a = r6 + k.r06, b = r6 * r2 + k.r08;
        const V d = (k.s6 * b + k.s8r4r2 * a) / (a * b);
        const L use = ~vec::below<L>(V {} + k.cutoff2, r2) & ~vec::below<L>(r2, V {} + 1.0e-20);
        *reinterpret_cast<V*>(A + j) = (V)((L)d & use);
    }
}

/// sum[b] = sum_j A[j] W(j, b); W has one column of length stride per reference b < refs <= 7.
CURCUMA_D4_CLONES inline void contract(int n, int refs, const double* A, const double* W, long stride, double* sum)
{
    V s[7] = {};
    for (int j = 0; j < n; j += 8) {
        const V a = *reinterpret_cast<const V*>(A + j);
#pragma GCC unroll 7
        for (int b = 0; b < refs; ++b) s[b] += a * *reinterpret_cast<const V*>(W + b * stride + j);
    }
    for (int b = 0; b < refs; ++b) {
        sum[b] = 0.0;
        for (int l = 0; l < 8; ++l) sum[b] += s[b][l];
    }
}

/// The sums of contract() without a stored A and, added to g, sum_j C6_ij (dA/dr / r) (r_j - r_i) with C6_ij = sum_b u[b] W(j, b), which is
/// the gradient of E with respect to atom i.
CURCUMA_D4_CLONES inline void gradient(int n, int refs, const double* x, const double* y, const double* z, const double* p, const Kind& k, const double* W,
    long stride, const double* u, double* sum, double* g)
{
    V s[7] = {}, gx = {}, gy = {}, gz = {};
    for (int j = 0; j < n; j += 8) {
        const V dx = *reinterpret_cast<const V*>(x + j) - p[0], dy = *reinterpret_cast<const V*>(y + j) - p[1], dz = *reinterpret_cast<const V*>(z + j) - p[2];
        const V r2 = dx * dx + dy * dy + dz * dz, r4 = r2 * r2, r6 = r4 * r2;
        const V a = r6 + k.r06, b8 = r6 * r2 + k.r08, inv = 1.0 / (a * b8);
        const L use = ~vec::below<L>(V {} + k.cutoff2, r2) & ~vec::below<L>(r2, V {} + 1.0e-20);
        const V t6 = b8 * inv, t8 = a * inv;
        const V A = (V)((L)(k.s6 * t6 + k.s8r4r2 * t8) & use);
        V c6 = {};
#pragma GCC unroll 7
        for (int b = 0; b < refs; ++b) {
            const V w = *reinterpret_cast<const V*>(W + b * stride + j);
            c6 += u[b] * w;
            s[b] += A * w;
        }
        const V f = (V)((L)(c6 * (-6.0 * k.s6 * r4 * t6 * t6 - 8.0 * k.s8r4r2 * r6 * t8 * t8)) & use);
        gx += f * dx;
        gy += f * dy;
        gz += f * dz;
    }
    for (int b = 0; b < refs; ++b) {
        sum[b] = 0.0;
        for (int l = 0; l < 8; ++l) sum[b] += s[b][l];
    }
    for (int l = 0; l < 8; ++l) { g[0] += gx[l]; g[1] += gy[l]; g[2] += gz[l]; }
}
} // namespace curcuma::d4pair
