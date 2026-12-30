/*
 * <Three-body dispersion energy of D4, 16 atom triples at a time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Axilrod-Teller-Muto term as in dftd4 atm.f90, atoms i > j > k:
 *     E = - c9 f (3/8 (A + C - B)(A - C + B)(C + B - A) / r^5 + 1 / r^3),   A, B, C = r_ij^2, r_ik^2, r_jk^2,  r = r_ij r_ik r_jk,
 *     f = 1 / (1 + 6 (r0 / r)^(alpha / 3)),   c9 = - s9 sqrt|c6_ij c6_ik c6_jk|.
 * All factors of a pair are in tables, one division per triple is left. A pair outside the cutoff has sqrt|c6| = 0 in the table and so
 * adds zero: no test per triple.
 */
#pragma once

#include "src/core/energy_calculators/vector_select.h"

// no clones in a build that targets AVX-512 anyway: internal compiler error of GCC 16.2.1, see d4_pair_kernel.h
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && !defined(__AVX512F__)
#define CURCUMA_ATM_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
#else
#define CURCUMA_ATM_CLONES
#endif

#if defined(__has_builtin)
#if __has_builtin(__builtin_shufflevector)
#define CURCUMA_ATM_SHUFFLE 1
#endif
#endif

namespace curcuma::atm {

/// One pair (a, b), b < a, FP32: half a cache line, so that the values of a pair (j, k) come with one access.
struct alignas(32) Pair {
    float s;      ///< sqrt|c6|, 0 outside the cutoff
    float pw;     ///< (r0 / r)^(alpha / 3)
    float inv;    ///< 1 / r
    float own;    ///< dC6/dCN of atom a / C6
    float other;  ///< dC6/dCN of atom b / C6
    float unused[3];
};

/// Values of the pairs (i, k) in the order of the neighbours k of i, padded with zeros to a multiple of 16. x, y, z, r2: r_k - r_i and its square.
struct Row { const float *x, *y, *z, *r2, *s, *pw, *inv, *own, *other; };

/// Adds the triples (i, j, k), k = 0 .. n - 1, for one pair (i, j) = ij at d = r_j - r_i, d[3] = its square. row[index[k]]: the pair (j, k); blocks
/// of 16 with all s = 0 are left out. g[4][k]: gradient and dE/dCN of the atoms k, gj[4]: of j, dcn_i of i. Returns the energy.
/// FP32 throughout: every value is a difference or a pair quantity, the sums run over the neighbours of one atom only.
CURCUMA_ATM_CLONES inline double triples(int n, const Row& ik, const int* index, const Pair* row, const Pair& ij, float s9, const float* d, float alpha,
    float* const* g, double* gj, double* dcn_i)
{
    typedef float V __attribute__((vector_size(64), aligned(4), may_alias));
    static const Pair none {};
    const auto at = [](const float* p) -> const V& { return *reinterpret_cast<const V*>(p); };
    const float A = d[3], iA = ij.inv * ij.inv, sij = -s9 * ij.s;
    V e {}, jx {}, jy {}, jz {}, jd {}, id {};
    for (int k = 0; k < n; k += 16) {
        const Pair* q[16];
        for (int l = 0; l < 16; ++l) q[l] = k + l < n ? row + index[k + l] : &none;
        V js, jpw, jinv, jown, jother;
#if CURCUMA_ATM_SHUFFLE
        typedef float H __attribute__((vector_size(32)));   // 8 x 8 transposition, twice
        const auto columns = [&](int o, H* c) __attribute__((always_inline)) {
            const auto load = [&](int l) __attribute__((always_inline)) { return *reinterpret_cast<const H*>(q[o + l]); };
            H t[4], h[4];
            for (int m = 0; m < 4; ++m) {
                const H a = load(2 * m), b = load(2 * m + 1);
                t[m] = __builtin_shufflevector(a, b, 0, 8, 1, 9, 4, 12, 5, 13);
                h[m] = __builtin_shufflevector(a, b, 2, 10, 3, 11, 6, 14, 7, 15);
            }
            const H a0 = __builtin_shufflevector(t[0], t[1], 0, 1, 8, 9, 4, 5, 12, 13), b0 = __builtin_shufflevector(t[2], t[3], 0, 1, 8, 9, 4, 5, 12, 13);
            const H a1 = __builtin_shufflevector(t[0], t[1], 2, 3, 10, 11, 6, 7, 14, 15), b1 = __builtin_shufflevector(t[2], t[3], 2, 3, 10, 11, 6, 7, 14, 15);
            const H a2 = __builtin_shufflevector(h[0], h[1], 0, 1, 8, 9, 4, 5, 12, 13), b2 = __builtin_shufflevector(h[2], h[3], 0, 1, 8, 9, 4, 5, 12, 13);
            const H a3 = __builtin_shufflevector(h[0], h[1], 2, 3, 10, 11, 6, 7, 14, 15), b3 = __builtin_shufflevector(h[2], h[3], 2, 3, 10, 11, 6, 7, 14, 15);
            c[0] = __builtin_shufflevector(a0, b0, 0, 1, 2, 3, 8, 9, 10, 11);
            c[1] = __builtin_shufflevector(a1, b1, 0, 1, 2, 3, 8, 9, 10, 11);
            c[2] = __builtin_shufflevector(a2, b2, 0, 1, 2, 3, 8, 9, 10, 11);
            c[3] = __builtin_shufflevector(a3, b3, 0, 1, 2, 3, 8, 9, 10, 11);
            c[4] = __builtin_shufflevector(a0, b0, 4, 5, 6, 7, 12, 13, 14, 15);
        };
        H lo[5], hi[5];
        columns(0, lo);
        columns(8, hi);
        const auto join = [&](int m) __attribute__((always_inline)) { return __builtin_shufflevector(lo[m], hi[m], 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15); };
        js = join(0); jpw = join(1); jinv = join(2); jown = join(3); jother = join(4);
#else
        for (int l = 0; l < 16; ++l) { js[l] = q[l]->s; jpw[l] = q[l]->pw; jinv[l] = q[l]->inv; jown[l] = q[l]->own; jother[l] = q[l]->other; }
#endif
        float any = 0.0f;
        for (int l = 0; l < 16; ++l) any += js[l];
        if (any == 0.0f) continue;
        const V dx = at(ik.x + k) - d[0], dy = at(ik.y + k) - d[1], dz = at(ik.z + k) - d[2];
        const V B = at(ik.r2 + k), C = dx * dx + dy * dy + dz * dz;
        const V inv_ik = at(ik.inv + k);
        const V u = ij.inv * inv_ik * jinv, u2 = u * u, u3 = u2 * u, u5 = 0.375f * u3 * u2;
        const V c9 = sij * at(ik.s + k) * js, pw = ij.pw * at(ik.pw + k) * jpw;
        const V f = 1.0f / (1.0f + 6.0f * pw);
        const V ang = (A + C - B) * (A - C + B) * (C + B - A) * u5 + u3;
        const V dE = ang * f * c9;
        e += dE;
        const V h = -2.0f * alpha * ang * pw * f * f, w = f * u5;   // - d(angular part) f + (angular part) df, each over r^2
        const float AA = A * A;
        const V BB = B * B, CC = C * C;
        const V gij = c9 * iA * (h + w * (A * AA + AA * (C + B) + A * (3.0f * CC + 2.0f * C * B + 3.0f * BB) - 5.0f * (C - B) * (C - B) * (C + B)));
        const V gik = c9 * inv_ik * inv_ik * (h + w * (B * BB + BB * (C + A) + B * (3.0f * CC + 2.0f * C * A + 3.0f * AA) - 5.0f * (C - A) * (C - A) * (C + A)));
        const V gjk = c9 * jinv * jinv * (h + w * (C * CC + CC * (B + A) + C * (3.0f * BB + 2.0f * B * A + 3.0f * AA) - 5.0f * (B - A) * (B - A) * (B + A)));
        jx += gij * d[0] - gjk * dx;
        jy += gij * d[1] - gjk * dy;
        jz += gij * d[2] - gjk * dz;
        const auto add = [&](float* p, const V& v) { *reinterpret_cast<V*>(p) += v; };
        add(g[0] + k, gik * at(ik.x + k) + gjk * dx);
        add(g[1] + k, gik * at(ik.y + k) + gjk * dy);
        add(g[2] + k, gik * at(ik.z + k) + gjk * dz);
        const V half = 0.5f * dE;
        id -= half * (ij.own + at(ik.own + k));
        jd -= half * (ij.other + jown);
        add(g[3] + k, -half * (at(ik.other + k) + jother));
    }
    double sum = 0.0;
    for (int l = 0; l < 16; ++l) {
        sum -= e[l];
        gj[0] += jx[l]; gj[1] += jy[l]; gj[2] += jz[l]; gj[3] += jd[l];
        *dcn_i += id[l];
    }
    return sum;
}

/// Values of a pair of atoms (a, b) that do not depend on their images: sqrt|c6|, r0^(16/3), dC6/dCN_a / C6, dC6/dCN_b / C6.
struct alignas(16) AtomPair { float s, r0p, own, other; };
/// The atom of every image k, the row j of the table of pairs, the weight of the triple per image.
struct Images { const int* atom; const AtomPair* row; const float* weight; };

/// (r0 / r)^(16/3) from r0^(16/3), and 1 / r, for n images
CURCUMA_ATM_CLONES inline void imageDistances(int n, const float* r2, const float* r0p, float* pw, float* inv)
{
    typedef float V __attribute__((vector_size(64), aligned(4), may_alias));
    typedef int I __attribute__((vector_size(64), aligned(4), may_alias));
    for (int k = 0; k < n; k += 16) {
        const V r = *reinterpret_cast<const V*>(r2 + k), C = vec::pick<I, V>(vec::below<I>(V {} + 1.0e-4f, r), r, V {} + 1.0f), y = 1.0f / C;   // padding: 0
        V t = (V)(__builtin_convertvector(__builtin_convertvector((I)y, V) * (1.0f / 3.0f), I) + 709921077);   // y^(1/3), see imageTriples()
        for (int q = 0; q < 2; ++q) { const V t3 = t * t * t; t = t * (t3 + 2.0f * y) / (2.0f * t3 + y); }
        V q = (V)(0x5f375a86 - ((I)C >> 1));
        for (int l = 0; l < 3; ++l) q *= 1.5f - 0.5f * C * q * q;
        *reinterpret_cast<V*>(pw + k) = *reinterpret_cast<const V*>(r0p + k) * y * y * t * t;
        *reinterpret_cast<V*>(inv + k) = q;
    }
}

/// The same with periodic images, alpha = 16: k runs over n images of atoms (arrays padded with zeros to a multiple of 16), ij is one image of j. The
/// quantities that depend on r_jk are computed here, as there is no table for pairs of images. virial: - sum dE/dv_a v_b for xx, xy, xz, yy, yz, zz.
CURCUMA_ATM_CLONES inline double imageTriples(int n, const Row& ik, const Images& jk, const Pair& ij, float s9, const float* d, float cutoff2,
    float* const* g, double* gj, double* dcn_i, double* virial)
{
    typedef float V __attribute__((vector_size(64), aligned(4), may_alias));
    typedef int I __attribute__((vector_size(64), aligned(4), may_alias));
    const auto at = [](const float* p) -> const V& { return *reinterpret_cast<const V*>(p); };
    const float A = d[3], iA = ij.inv * ij.inv, AA = A * A, sij = -s9 * ij.s;
    V e {}, jx {}, jy {}, jz {}, jd {}, id {}, vir[6] {};
    for (int k = 0; k < n; k += 16) {
        const V dx = at(ik.x + k) - d[0], dy = at(ik.y + k) - d[1], dz = at(ik.z + k) - d[2];
        const V B = at(ik.r2 + k), r2 = dx * dx + dy * dy + dz * dz;
        const I in = ~vec::below<I>(V {} + cutoff2, r2) & vec::below<I>(V {} + 1.0e-4f, r2);      // not the image itself
        if (!vec::any(in)) continue;
        const V C = vec::pick<I, V>(in, r2, V {} + 1.0f), y = 1.0f / C;
        // t = y^(1/3): exponent divided by three, then Halley's iteration twice (error 5e-2, 1e-5, rounding)
        V t = (V)(__builtin_convertvector(__builtin_convertvector((I)y, V) * (1.0f / 3.0f), I) + 709921077);
        for (int q = 0; q < 2; ++q) { const V t3 = t * t * t; t = t * (t3 + 2.0f * y) / (2.0f * t3 + y); }
        V js, jr0p, jown, jother;
        {
#if CURCUMA_ATM_SHUFFLE
            typedef float X __attribute__((vector_size(16)));   // z[m]: the images m, m + 4, m + 8, m + 12
            V z[4];
            for (int m = 0; m < 4; ++m) {
                const auto load = [&](int l) __attribute__((always_inline)) { return *reinterpret_cast<const X*>(jk.row + jk.atom[k + l]); };
                const auto lo = __builtin_shufflevector(load(m), load(m + 4), 0, 1, 2, 3, 4, 5, 6, 7), hi = __builtin_shufflevector(load(m + 8), load(m + 12), 0, 1, 2, 3, 4, 5, 6, 7);
                z[m] = __builtin_shufflevector(lo, hi, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
            }
            const V a0 = __builtin_shufflevector(z[0], z[1], 0, 16, 1, 17, 4, 20, 5, 21, 8, 24, 9, 25, 12, 28, 13, 29);
            const V a1 = __builtin_shufflevector(z[0], z[1], 2, 18, 3, 19, 6, 22, 7, 23, 10, 26, 11, 27, 14, 30, 15, 31);
            const V b0 = __builtin_shufflevector(z[2], z[3], 0, 16, 1, 17, 4, 20, 5, 21, 8, 24, 9, 25, 12, 28, 13, 29);
            const V b1 = __builtin_shufflevector(z[2], z[3], 2, 18, 3, 19, 6, 22, 7, 23, 10, 26, 11, 27, 14, 30, 15, 31);
            js = __builtin_shufflevector(a0, b0, 0, 1, 16, 17, 4, 5, 20, 21, 8, 9, 24, 25, 12, 13, 28, 29);
            jr0p = __builtin_shufflevector(a0, b0, 2, 3, 18, 19, 6, 7, 22, 23, 10, 11, 26, 27, 14, 15, 30, 31);
            jown = __builtin_shufflevector(a1, b1, 0, 1, 16, 17, 4, 5, 20, 21, 8, 9, 24, 25, 12, 13, 28, 29);
            jother = __builtin_shufflevector(a1, b1, 2, 3, 18, 19, 6, 7, 22, 23, 10, 11, 26, 27, 14, 15, 30, 31);
#else
            for (int l = 0; l < 16; ++l) { const AtomPair& q = jk.row[jk.atom[k + l]]; js[l] = q.s; jr0p[l] = q.r0p; jown[l] = q.own; jother[l] = q.other; }
#endif
        }
        const V y2 = y * y, jpw = jr0p * y2 * t * t;           // (r0 / r)^(16/3) = r0^(16/3) y^(8/3)
        const V iB = at(ik.inv + k) * at(ik.inv + k), u2 = iA * iB * y;
        V q = (V)(0x5f375a86 - ((I)C >> 1));                              // 1 / r_jk, Newton (error 2e-3, 5e-6, rounding)
        for (int l = 0; l < 3; ++l) q *= 1.5f - 0.5f * C * q * q;
        const V u = ij.inv * at(ik.inv + k) * q;
        const V u3 = u2 * u, u5 = 0.375f * u3 * u2;
        const V c9 = (V)((I)(sij * at(ik.s + k) * js * at(jk.weight + k)) & in), pw = ij.pw * at(ik.pw + k) * jpw;
        const V f = 1.0f / (1.0f + 6.0f * pw);
        const V ang = (A + C - B) * (A - C + B) * (C + B - A) * u5 + u3;
        const V dE = ang * f * c9;
        e += dE;
        const V h = -32.0f * ang * pw * f * f, w = f * u5;
        const V BB = B * B, CC = C * C;
        const V gij = c9 * iA * (h + w * (A * AA + AA * (C + B) + A * (3.0f * CC + 2.0f * C * B + 3.0f * BB) - 5.0f * (C - B) * (C - B) * (C + B)));
        const V gik = c9 * iB * (h + w * (B * BB + BB * (C + A) + B * (3.0f * CC + 2.0f * C * A + 3.0f * AA) - 5.0f * (C - A) * (C - A) * (C + A)));
        const V gjk = c9 * y * (h + w * (C * CC + CC * (B + A) + C * (3.0f * BB + 2.0f * B * A + 3.0f * AA) - 5.0f * (B - A) * (B - A) * (B + A)));
        const V jkx = gjk * dx, jky = gjk * dy, jkz = gjk * dz, ikx = gik * at(ik.x + k), iky = gik * at(ik.y + k), ikz = gik * at(ik.z + k);
        jx += gij * d[0] - jkx;
        jy += gij * d[1] - jky;
        jz += gij * d[2] - jkz;
        const auto add = [&](float* p, const V& v) { *reinterpret_cast<V*>(p) += v; };
        add(g[0] + k, ikx + jkx);
        add(g[1] + k, iky + jky);
        add(g[2] + k, ikz + jkz);
        const V half = 0.5f * dE;
        id -= half * (ij.own + at(ik.own + k));
        jd -= half * (ij.other + jown);
        add(g[3] + k, -half * (at(ik.other + k) + jother));
        if (virial) {
            vir[0] -= gij * d[0] * d[0] + ikx * at(ik.x + k) + jkx * dx;
            vir[1] -= gij * d[0] * d[1] + ikx * at(ik.y + k) + jkx * dy;
            vir[2] -= gij * d[0] * d[2] + ikx * at(ik.z + k) + jkx * dz;
            vir[3] -= gij * d[1] * d[1] + iky * at(ik.y + k) + jky * dy;
            vir[4] -= gij * d[1] * d[2] + iky * at(ik.z + k) + jky * dz;
            vir[5] -= gij * d[2] * d[2] + ikz * at(ik.z + k) + jkz * dz;
        }
    }
    double sum = 0.0;
    for (int l = 0; l < 16; ++l) {
        sum -= e[l];
        gj[0] += jx[l]; gj[1] += jy[l]; gj[2] += jz[l]; gj[3] += jd[l];
        *dcn_i += id[l];
        if (virial) for (int q = 0; q < 6; ++q) virial[q] += vir[q][l];
    }
    return sum;
}
} // namespace curcuma::atm
