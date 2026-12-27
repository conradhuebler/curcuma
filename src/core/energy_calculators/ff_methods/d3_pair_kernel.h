/*
 * <Two-body D3(BJ) dispersion of one atom with all atoms of one element, eight pairs at a time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). C6(i, j) = sum_ab w_i(a) w_j(b) C6ref(a, b). For one atom i and one element of j the sum over a is the same:
 *     A(b) = sum_a w_i(a) C6ref(a, b),  C6(i, j) = sum_b A(b) w_j(b),   and with dw_i/dCN in place of w_i: dC6(i, j)/dCN_i.
 * E = - 1/2 sum_i sum_j C6 (s6 / (r^6 + r0^6) + s8 q / (r^8 + r0^8)),  q = C8 / C6 and r0 = a1 sqrt(q) + a2 belong to the two elements.
 * Every atom collects its own gradient only, so threads need no copies and the result does not depend on their number.
 */
#pragma once

#include "src/core/energy_calculators/vector_select.h"

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__)
#define CURCUMA_D3_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
#else
#define CURCUMA_D3_CLONES
#endif

namespace curcuma::d3 {

/// Atoms of one element: coordinates in Bohr and w[b * stride + k]; n and stride multiples of 8, the rest of the last eight has w = 0.
struct ElementAtoms {
    int n, stride, nref;
    const double *x, *y, *z, *w;
};

/// Damping of an element pair: s6, s8 q, r0^6, r0^8.
struct Damping { double s6, s8q, r06, r08; };

/// Adds to out: energy (half of every pair), gradient of atom i (Eh/Bohr), dE/dCN_i. A, dA: see above. The atom itself (r = 0) is left out,
/// and so is a pair with C6 <= 0.
CURCUMA_D3_CLONES inline void pairs(const ElementAtoms& t, const double* A, const double* dA, const Damping& p, const double* xi, double* out)
{
    typedef double V __attribute__((vector_size(64), aligned(8), may_alias));
    typedef long long L __attribute__((vector_size(64), aligned(8), may_alias));
    const auto at = [](const double* q) -> const V& { return *reinterpret_cast<const V*>(q); };
    const V zero {};
    V e {}, gx {}, gy {}, gz {}, cn {};
    for (int k = 0; k < t.n; k += 8) {
        const V dx = xi[0] - at(t.x + k), dy = xi[1] - at(t.y + k), dz = xi[2] - at(t.z + k);
        const V r2 = dx * dx + dy * dy + dz * dz;
        V c6 {}, dc6 {};
        for (int b = 0; b < t.nref; ++b) {
            const V w = at(t.w + static_cast<long>(b) * t.stride + k);
            c6 += A[b] * w;
            dc6 += dA[b] * w;
        }
        const L use = vec::below<L>(zero + 3.5e-12, r2) & vec::below<L>(zero, c6);   // 1e-6 Angstrom
        c6 = (V)((L)c6 & use);
        dc6 = (V)((L)dc6 & use);
        const V r4 = r2 * r2, r6 = r4 * r2, t6 = 1.0 / (r6 + p.r06), t8 = 1.0 / (r4 * r4 + p.r08);
        const V edisp = p.s6 * t6 + p.s8q * t8;
        const V g = c6 * (6.0 * p.s6 * r4 * t6 * t6 + 8.0 * p.s8q * r6 * t8 * t8);
        e -= 0.5 * c6 * edisp;
        gx += g * dx; gy += g * dy; gz += g * dz;
        cn -= dc6 * edisp;
    }
    for (int l = 0; l < 8; ++l) { out[0] += e[l]; out[1] += gx[l]; out[2] += gy[l]; out[3] += gz[l]; out[4] += cn[l]; }
}
} // namespace curcuma::d3
