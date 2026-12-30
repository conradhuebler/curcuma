/*
 * <Native GFN1/GFN2: integrals and H0/Pulay gradient by shell pairs, s, p and d shells, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). CPU counterpart of k_grad_h0_shellpair in cuda/xtb_gpu_context.cu, same formulas:
 *
 * All terms with an integral derivative are d/dA of one integral per shell pair. With r = position relative to atom B, dR = B - A,
 * u = 1.5 v_qp(A) - 0.5 tr v_qp(A) and Q(v) the traceless transform:
 *     sum_ab <a| w_ab - P_ab (c.r + r q r) |b>,
 *     w_ab = 2 P h_av - 2 W - P (v_a + v_b) - P (dR.v_dp(A) + dR u dR),
 *     c    = v_dp(A) + v_dp(B) + 2 u dR (off-diagonal elements of u stored once),  q = Q(v_qp(A) + v_qp(B)).
 * The rest needs no derivative: sum P S and the first moments sum P <a| r |b>.
 *
 * Everything that depends only on the two kinds of shells (element, angular momentum, contraction) is tabulated once: H0 scale and,
 * sorted by eta = a_i a_j / (a_i + a_j), the primitive pairs. The pairs with exp(-eta r^2) < 1e-20 are then the end of the
 * list and are skipped. Eight primitive pairs are computed at a time.
 *
 * d shells: six Cartesian functions (xx, yy, zz, xy, xz, yz) in the kernels, the matrix dtrafo of xtb_ao_utils.hpp outside of them.
 */
#pragma once

#include "src/core/energy_calculators/vector_select.h"
#include "xtb_ao_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#if defined(__GNUC__) && defined(__x86_64__) && defined(__linux__)
#define CURCUMA_SHELLPAIR_KERNEL 1
#define CURCUMA_SHELLPAIR_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
#define CURCUMA_SHELLPAIR_INLINE inline __attribute__((always_inline))
#endif

namespace curcuma::xtb::shellpair {

/// Primitive pairs of two kinds of shells, padded with zeros to a multiple of 8.
struct KindPair {
    int la = 0, lb = 0, n = 0;
    double hs = 0.0;                              // H0 scale without the shell polynomials
    std::vector<double> eta, ai, aj, ig, pre;     // a_i a_j / g, exponents, 1 / g, c_i c_j (pi / g)^(3/2)
};

inline KindPair makeKindPair(int la, const std::vector<double>& aa, const std::vector<double>& ca, int na,
    int lb, const std::vector<double>& ab, const std::vector<double>& cb, int nb, double hs)
{
    KindPair k;
    k.la = la; k.lb = lb; k.n = na * nb; k.hs = hs;
    std::vector<std::pair<double, int>> order;
    for (int i = 0; i < na; ++i)
        for (int j = 0; j < nb; ++j) order.emplace_back(aa[i] * ab[j] / (aa[i] + ab[j]), i * nb + j);
    std::sort(order.begin(), order.end());
    const std::size_t len = (k.n + 7) / 8 * 8;
    for (auto* v : { &k.eta, &k.ai, &k.aj, &k.ig, &k.pre }) v->assign(len, 0.0);
    for (int p = 0; p < k.n; ++p) {
        const int i = order[p].second / nb, j = order[p].second % nb;
        const double ig = 1.0 / (aa[i] + ab[j]), pg = M_PI * ig;
        k.eta[p] = order[p].first; k.ai[p] = aa[i]; k.aj[p] = ab[j]; k.ig[p] = ig;
        k.pre[p] = ca[i] * cb[j] * pg * std::sqrt(pg);
    }
    return k;
}

constexpr double kMaxExponent = 36.0;   // exp(-36) = 2e-16, the rounding of a sum of order 1

/// What the integrals of one shell pair need and give.
/// Position of AO i of a shell in the tables below: p in the order x, y, z, d as in the basis (m = -2 .. 2).
inline int functionIndex(int l, int i) { return l == 1 ? ao_to_type(1, i) - 1 : i; }

struct PairWork {
    const KindPair* k;
    double r2, dR[3];             // B - A
    double c[3], q[6];            // operator at B, order xx, xy, yy, xz, yz, zz
    double w[25], p[25];          // weights of the functions, a + na b in the order of functionIndex(); p = -P
    double G[3], D[3];            // d/dA of the contracted integral, -sum P <a| r |b>
};

#ifdef CURCUMA_SHELLPAIR_KERNEL
typedef double V8 __attribute__((vector_size(64), aligned(8), may_alias));
typedef std::int64_t I8 __attribute__((vector_size(64)));

/// exp(x) for -700 <= x <= 0: 2^n exp(r), |r| <= ln2 / 2, Taylor series to r^13.
CURCUMA_SHELLPAIR_INLINE void exp8(const V8& x, V8& y)
{
    const V8 shift = x * 0.0 + 0x1.8p52;
    const V8 t = x * 1.4426950408889634 + shift, n = t - shift;
    const V8 r = (x - n * 0x1.62e42fefa3800p-1) - n * 0x1.ef35793c76730p-45;
    V8 s = r * (1.0 / 6227020800.0) + 1.0 / 479001600.0;
    s = s * r + 1.0 / 39916800.0; s = s * r + 1.0 / 3628800.0; s = s * r + 1.0 / 362880.0; s = s * r + 1.0 / 40320.0;
    s = s * r + 1.0 / 5040.0; s = s * r + 1.0 / 720.0; s = s * r + 1.0 / 120.0; s = s * r + 1.0 / 24.0;
    s = s * r + 1.0 / 6.0; s = s * r + 0.5; s = s * r + 1.0; s = s * r + 1.0;
    I8 e;
    std::memcpy(&e, &t, sizeof(e));
    e = (e + 1023) << 52;
    V8 f;
    std::memcpy(&f, &e, sizeof(f));
    y = s * f;
}

/// Powers of x, y, z of the Cartesian functions of a shell.
template <int L> constexpr int powers[L == 2 ? 6 : 2 * L + 1][3] = {};
template <> inline constexpr int powers<1>[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
template <> inline constexpr int powers<2>[6][3] = { { 2, 0, 0 }, { 0, 2, 0 }, { 0, 0, 2 }, { 1, 1, 0 }, { 1, 0, 1 }, { 0, 1, 1 } };
constexpr int cartesians(int l) { return l == 2 ? 6 : 2 * l + 1; }
/// Coefficient of the Cartesian function c in the function i of functionIndex().
inline double coefficient(int l, int i, int c) { return l == 2 ? dsh::dtrafo[i][c] : i == c ? 1.0 : 0.0; }

template <int LA, int LB, bool MP> CURCUMA_SHELLPAIR_INLINE void integrals(PairWork& s)
{
    constexpr int CA = cartesians(LA), CB = cartesians(LB), TB = LB + 1 + (MP ? 2 : 0);   // TB: powers at B
    const KindPair& k = *s.k;
    const V8 none = V8 {} * 0.0;
    V8 G0 = none, G1 = none, G2 = none, D0 = none, D1 = none, D2 = none;
    const double *c = s.c, *q = s.q, *weight = s.w, *density = s.p;
    double wc[LA == 2 || LB == 2 ? CA * CB : 1], pc[LA == 2 || LB == 2 ? CA * CB : 1];
    if constexpr (LA == 2 || LB == 2) {
        for (int b = 0; b < CB; ++b)
            for (int a = 0; a < CA; ++a) {
                double w = 0.0, p = 0.0;
                for (int j = 0; j < 2 * LB + 1; ++j)
                    for (int i = 0; i < 2 * LA + 1; ++i) {
                        const double t = coefficient(LA, i, a) * coefficient(LB, j, b);
                        w += t * s.w[i + (2 * LA + 1) * j];
                        p += t * s.p[i + (2 * LA + 1) * j];
                    }
                wc[a + CA * b] = w;
                pc[a + CA * b] = p;
            }
        weight = wc;
        density = pc;
    }
    for (int first = 0; first < k.n && k.eta[first] * s.r2 < kMaxExponent; first += 8) {
        V8 eta, ai, aj, ig, pre, ex;
        std::memcpy(&eta, &k.eta[first], 64); std::memcpy(&ai, &k.ai[first], 64); std::memcpy(&aj, &k.aj[first], 64);
        std::memcpy(&ig, &k.ig[first], 64); std::memcpy(&pre, &k.pre[first], 64);
        V8 x = -s.r2 * eta;
        x = vec::pick<I8, V8>(vec::below<I8, V8>(x, none - 600.0), none - 600.0, x);   // no denormal numbers
        exp8(x, ex);
        const V8 fac = pre * ex, h = 0.5 * ig;
        V8 o[3][LA + 2][TB], d[3][LA + 1][TB];   // 1-D overlaps and their derivatives with respect to A
        for (int xyz = 0; xyz < 3; ++xyz) {
            const V8 PA = aj * ig * s.dR[xyz], PB = -ai * ig * s.dR[xyz];
            auto& t = o[xyz];
            t[0][0] = none + 1.0;
            t[1][0] = PA;
            if constexpr (LA > 0) t[2][0] = PA * PA + h;
            if constexpr (LA > 1) t[3][0] = PA * t[2][0] + 2.0 * h * PA;
            for (int j = 0; j + 1 < TB; ++j)
                for (int i = 0; i <= LA + 1; ++i) {
                    t[i][j + 1] = PB * t[i][j];
                    if (i > 0) t[i][j + 1] += static_cast<double>(i) * h * t[i - 1][j];
                    if (j > 0) t[i][j + 1] += static_cast<double>(j) * h * t[i][j - 1];
                }
            for (int j = 0; j < TB; ++j) {
                d[xyz][0][j] = 2.0 * ai * t[1][j];
                if constexpr (LA > 0) d[xyz][1][j] = 2.0 * ai * t[2][j] - t[0][j];
                if constexpr (LA > 1) d[xyz][2][j] = 2.0 * ai * t[3][j] - 2.0 * t[1][j];
            }
        }
        V8 g0 = none, g1 = none, g2 = none, d0 = none, d1 = none, d2 = none;
        for (int b = 0; b < CB; ++b)
            for (int a = 0; a < CA; ++a) {
                const int ax = powers<LA>[a][0], ay = powers<LA>[a][1], az = powers<LA>[a][2], bx = powers<LB>[b][0], by = powers<LB>[b][1], bz = powers<LB>[b][2];
                const double W = weight[a + CA * b], Q = density[a + CA * b];
                const V8 *X = &o[0][ax][bx], *Y = &o[1][ay][by], *Z = &o[2][az][bz];
                const V8 *dX = &d[0][ax][bx], *dY = &d[1][ay][by], *dZ = &d[2][az][bz];
                if constexpr (!MP) {
                    g0 += W * dX[0] * Y[0] * Z[0];
                    g1 += W * X[0] * dY[0] * Z[0];
                    g2 += W * X[0] * Y[0] * dZ[0];
                } else {
                    // polynomial in z for each power of x and y: x^0 y^0, y^1, y^2, x^1 y^0
                    const V8 z00 = W * Z[0] + Q * (c[2] * Z[1] + q[5] * Z[2]), z01 = Q * (c[1] * Z[0] + q[4] * Z[1]);
                    const V8 z10 = Q * (c[0] * Z[0] + q[3] * Z[1]), qz = Q * Z[0];
                    const V8 e00 = W * dZ[0] + Q * (c[2] * dZ[1] + q[5] * dZ[2]), e01 = Q * (c[1] * dZ[0] + q[4] * dZ[1]);
                    const V8 e10 = Q * (c[0] * dZ[0] + q[3] * dZ[1]), qe = Q * dZ[0];
                    const V8 x0 = Y[0] * z00 + Y[1] * z01 + Y[2] * q[2] * qz, x1 = Y[0] * z10 + Y[1] * q[1] * qz, x2 = Y[0] * q[0] * qz;
                    g0 += dX[0] * x0 + dX[1] * x1 + dX[2] * x2;
                    g1 += X[0] * (dY[0] * z00 + dY[1] * z01 + dY[2] * q[2] * qz) + X[1] * (dY[0] * z10 + dY[1] * q[1] * qz)
                        + X[2] * dY[0] * q[0] * qz;
                    g2 += X[0] * (Y[0] * e00 + Y[1] * e01 + Y[2] * q[2] * qe) + X[1] * (Y[0] * e10 + Y[1] * q[1] * qe)
                        + X[2] * Y[0] * q[0] * qe;
                    d0 += X[1] * Y[0] * qz;
                    d1 += X[0] * Y[1] * qz;
                    d2 += X[0] * Y[0] * Q * Z[1];
                }
            }
        G0 += fac * g0; G1 += fac * g1; G2 += fac * g2;
        D0 += fac * d0; D1 += fac * d1; D2 += fac * d2;
    }
    const auto sum = [](const V8& v) __attribute__((always_inline)) { return ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7])); };
    s.G[0] = sum(G0); s.G[1] = sum(G1); s.G[2] = sum(G2);
    s.D[0] = sum(D0); s.D[1] = sum(D1); s.D[2] = sum(D2);
}

/// <a| 1, x, y, z, xx, xy, yy, xz, yz, zz |b> with the operator relative to atom B: out[op][a + na b], functions in the order of functionIndex().
/// MP false: overlap only.
template <int LA, int LB, bool MP> CURCUMA_SHELLPAIR_INLINE void moments(const KindPair& k, double r2, const double* dR, double (*out)[25])
{
    constexpr int CA = cartesians(LA), CB = cartesians(LB), TB = LB + 1 + (MP ? 2 : 0), OPS = MP ? 10 : 1;
    const V8 none = V8 {} * 0.0;
    V8 sum[OPS][CA * CB];
    for (auto& op : sum) for (auto& v : op) v = none;
    for (int first = 0; first < k.n && k.eta[first] * r2 < kMaxExponent; first += 8) {
        V8 eta, ai, aj, ig, pre, ex;
        std::memcpy(&eta, &k.eta[first], 64); std::memcpy(&ai, &k.ai[first], 64); std::memcpy(&aj, &k.aj[first], 64);
        std::memcpy(&ig, &k.ig[first], 64); std::memcpy(&pre, &k.pre[first], 64);
        V8 x = -r2 * eta;
        x = vec::pick<I8, V8>(vec::below<I8, V8>(x, none - 600.0), none - 600.0, x);
        exp8(x, ex);
        const V8 fac = pre * ex, h = 0.5 * ig;
        V8 o[3][LA + 1][TB];
        for (int xyz = 0; xyz < 3; ++xyz) {
            const V8 PB = -ai * ig * dR[xyz];
            auto& t = o[xyz];
            t[0][0] = none + 1.0;
            if constexpr (LA > 0) t[1][0] = aj * ig * dR[xyz];
            if constexpr (LA > 1) t[2][0] = t[1][0] * t[1][0] + h;
            for (int j = 0; j + 1 < TB; ++j)
                for (int i = 0; i <= LA; ++i) {
                    t[i][j + 1] = PB * t[i][j];
                    if (i > 0) t[i][j + 1] += static_cast<double>(i) * h * t[i - 1][j];
                    if (j > 0) t[i][j + 1] += static_cast<double>(j) * h * t[i][j - 1];
                }
        }
        for (int b = 0; b < CB; ++b)
            for (int a = 0; a < CA; ++a) {
                const V8 *X = &o[0][powers<LA>[a][0]][powers<LB>[b][0]], *Y = &o[1][powers<LA>[a][1]][powers<LB>[b][1]], *Z = &o[2][powers<LA>[a][2]][powers<LB>[b][2]];
                const int e = a + CA * b;
                const V8 x0 = fac * X[0], xy = x0 * Y[0];
                sum[0][e] += xy * Z[0];
                if constexpr (MP) {
                    const V8 yz = Y[0] * Z[0], x1 = fac * X[1];
                    sum[1][e] += x1 * yz;            sum[2][e] += x0 * Y[1] * Z[0];   sum[3][e] += xy * Z[1];
                    sum[4][e] += fac * X[2] * yz;    sum[5][e] += x1 * Y[1] * Z[0];   sum[6][e] += x0 * Y[2] * Z[0];
                    sum[7][e] += x1 * Y[0] * Z[1];   sum[8][e] += x0 * Y[1] * Z[1];   sum[9][e] += xy * Z[2];
                }
            }
    }
    for (int op = 0; op < OPS; ++op) {
        double cart[CA * CB];
        double* to = LA == 2 || LB == 2 ? cart : out[op];
        for (int e = 0; e < CA * CB; ++e) {
            const V8& v = sum[op][e];
            to[e] = ((v[0] + v[4]) + (v[1] + v[5])) + ((v[2] + v[6]) + (v[3] + v[7]));
        }
        if constexpr (LA == 2 || LB == 2)
            for (int j = 0; j < 2 * LB + 1; ++j)
                for (int i = 0; i < 2 * LA + 1; ++i) {
                    double x = 0.0;
                    for (int b = 0; b < CB; ++b)
                        for (int a = 0; a < CA; ++a) x += coefficient(LA, i, a) * coefficient(LB, j, b) * cart[a + CA * b];
                    out[op][i + (2 * LA + 1) * j] = x;
                }
    }
}
#endif

/// Shells sorted into kinds with the tables of all pairs of kinds.
struct Kinds {
    std::vector<int> of;
    int n = 0;
    std::vector<KindPair> pairs;  // [kind_a * n + kind_b]
    const KindPair& at(int sh_a, int sh_b) const { return pairs[of[sh_a] * n + of[sh_b]]; }
};

/// <a| 1, r, r r |b> of one shell pair, see the template. Defined in xtb_pair_blocks.cpp.
void moments(const KindPair& k, double r2, const double* dR, double (*out)[25], bool mp);
/// f[e] = sum_k w[k] block[k][e] and s[k] = sum_e p[e] block[k][e] (k > 0) for a block of ten integrals of ne function pairs.
void contract(int ne, const double* w, const double* block, double* f);
void sums(int ne, const double* p, const double* block, double* s);
void contractFar(int ne, const double* w, const double* S, double* f);   // FP32 dipole and quadrupole integrals
void sumsFar(int ne, const double* p, const double* S, double* s);

/// The integrals of n shell pairs; mp: with the dipole and quadrupole operator. Compiled for x86-64-v4 (AVX-512),
/// v3 (AVX2) and the baseline, chosen at run time. Defined in xtb_pair_blocks.cpp.
void integrals(PairWork* work, int n, bool mp);
bool available();
/// One row of the Coulomb gradient, see xtb_pair_blocks.cpp.
void symmetricColumn(int n, const double* m, double qj, const double* q, double* y, double& dot);   // y += m qj, dot += m.q
void coulombRow(int n, const double* x, const double* y, const double* z, const double* q, const double* g, double xi, double yi, double zi, double gi, bool harmonic, double* t);
} // namespace curcuma::xtb::shellpair
