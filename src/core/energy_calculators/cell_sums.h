/*
 * <Sums over the images of all atoms in a box, 8 atoms at a time>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). One atom i against every atom j of an orthorhombic cell and every translation T of a list:
 *     d = minimum image of (x_i - x_j) - T,   r = |d| < cutoff,   the atom itself (r = 0) left out.
 * Every atom collects its own values over all partners, so a pair is computed twice, but the result has the same bits for any number of
 * threads and no two threads write to the same place. Energies and virials of a row carry the factor 1/2 of the double count; images of
 * the atom itself fit in without a special case.
 */
#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#include "src/core/energy_calculators/vector_select.h"
#include "src/tools/pbc_utils.h"

// no clones in a build that targets AVX-512 anyway: internal compiler error of GCC 16.2.1, see d4_pair_kernel.h
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && !defined(__AVX512F__)
#define CURCUMA_CELL_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default"))) inline
#else
#define CURCUMA_CELL_CLONES inline
#endif
#define CURCUMA_CELL_INLINE inline __attribute__((always_inline))

namespace curcuma::cellsum {

typedef double V __attribute__((vector_size(64), aligned(8), may_alias));
typedef std::int64_t L __attribute__((vector_size(64), aligned(8), may_alias));

CURCUMA_CELL_INLINE const V& at(const double* p) { return *reinterpret_cast<const V*>(p); }
CURCUMA_CELL_INLINE void add(double* p, const V& v) { *reinterpret_cast<V*>(p) += v; }
CURCUMA_CELL_INLINE double total(const V& v) { return ((v[0] + v[1]) + (v[2] + v[3])) + ((v[4] + v[5]) + (v[6] + v[7])); }

/// y = 1 / sqrt(x) for normal x > 0 (Newton from the exponent; there is no vector sqrt without -fno-math-errno)
CURCUMA_CELL_INLINE void rsqrt8(const V& x, V& y)
{
    L i;
    std::memcpy(&i, &x, sizeof(i));
    i = 0x5fe6eb50c7b537a9ll - (i >> 1);
    std::memcpy(&y, &i, sizeof(y));
    for (int n = 0; n < 4; ++n) y = y * (1.5 - 0.5 * x * y * y);
}

/// y = exp(x), x limited to [-700, 700]: 2^n exp(r), |r| <= ln2 / 2, Taylor series to r^13
CURCUMA_CELL_INLINE void exp8(const V& x0, V& y)
{
    const V lo = x0 * 0.0 - 700.0, hi = x0 * 0.0 + 700.0;
    V x = vec::pick(vec::below<L>(x0, lo), lo, x0);
    x = vec::pick(vec::below<L>(hi, x), hi, x);
    const V shift = x * 0.0 + 0x1.8p52;
    const V t = x * 1.4426950408889634 + shift, n = t - shift;
    const V r = (x - n * 0x1.62e42fefa3800p-1) - n * 0x1.ef35793c76730p-45;
    V s = r * (1.0 / 6227020800.0) + 1.0 / 479001600.0;
    s = s * r + 1.0 / 39916800.0; s = s * r + 1.0 / 3628800.0; s = s * r + 1.0 / 362880.0; s = s * r + 1.0 / 40320.0;
    s = s * r + 1.0 / 5040.0; s = s * r + 1.0 / 720.0; s = s * r + 1.0 / 120.0; s = s * r + 1.0 / 24.0;
    s = s * r + 1.0 / 6.0; s = s * r + 0.5; s = s * r + 1.0; s = s * r + 1.0;
    L e;
    std::memcpy(&e, &t, sizeof(e));
    e = (e + 1023) << 52;
    V f;
    std::memcpy(&f, &e, sizeof(f));
    y = s * f;
}

/// Chebyshev series of erfc(x) exp(x^2), x >= 0, in u = (x - 2) / (x + 2), made from the long double functions of the C library.
struct ErfcSeries {
    static constexpr int N = 32;
    double c[N];
    ErfcSeries()
    {
        const long double pi = 3.14159265358979323846264338327950288L;
        long double f[64];
        for (int k = 0; k < 64; ++k) {
            const long double u = std::cos(pi * (k + 0.5L) / 64), x = 2 * (1 + u) / (1 - u), i2 = 1 / (x * x);
            f[k] = x < 12 ? std::erfc(x) * std::exp(x * x) : (1 - 0.5L * i2 * (1 - 1.5L * i2 * (1 - 2.5L * i2 * (1 - 3.5L * i2 * (1 - 4.5L * i2 * (1 - 5.5L * i2 * (1 - 6.5L * i2))))))) / (x * std::sqrt(pi));
        }
        for (int n = 0; n < N; ++n) {
            long double s = 0;
            for (int k = 0; k < 64; ++k) s += f[k] * std::cos(pi * n * (k + 0.5L) / 64);
            c[n] = static_cast<double>(s * (n == 0 ? 1 : 2) / 64);
        }
    }
    static const ErfcSeries& get() { static const ErfcSeries s; return s; }
};

/// erfc(x), given e = exp(-x^2), x >= 0
CURCUMA_CELL_INLINE void erfc8(const double* c, const V& x, const V& e, V& y)
{
    const V u = (x - 2.0) / (x + 2.0), u2 = 2.0 * u;
    V b1 = x * 0.0, b2 = b1;
#pragma GCC unroll 32
    for (int n = ErfcSeries::N - 1; n > 0; --n) {
        const V b = u2 * b1 - b2 + c[n];
        b2 = b1;
        b1 = b;
    }
    y = (u * b1 - b2 + c[0]) * e;
}

/// Atoms (or shells) and translations. Values per atom that a kernel reads have the length padded().
struct Rows {
    int n = 0;
    std::vector<double> x, y, z;
    double box[3] = { 0, 0, 0 }, inv[3] = { 0, 0, 0 }, cutoff2 = 0.0;
    std::vector<std::array<double, 3>> trans;
    int padded() const { return static_cast<int>(x.size()); }

    void setAtoms(int count, const double* xyz, const int* atom = nullptr)   // atom: place -> atom
    {
        n = count;
        const std::size_t len = (n + 7) / 8 * 8;
        x.assign(len, 0.0); y.assign(len, 0.0); z.assign(len, 0.0);
        for (int i = 0; i < n; ++i) {
            const double* p = xyz + 3 * (atom ? atom[i] : i);
            x[i] = p[0]; y[i] = p[1]; z[i] = p[2];
        }
    }
    void setCell(const PBCUtils::OrthoCell& cell)
    {
        for (int k = 0; k < 3; ++k) { box[k] = cell.L[k]; inv[k] = 1.0 / cell.L[k]; }
    }
    /// Every translation that can bring a pair below the cutoff: |minimum image| <= L / 2 on each axis
    void setCutoff(double cutoff)
    {
        cutoff2 = cutoff * cutoff;
        trans.clear();
        int m[3];
        for (int k = 0; k < 3; ++k) m[k] = static_cast<int>(std::ceil(cutoff * inv[k] + 0.5));
        for (int a = -m[0]; a <= m[0]; ++a)
            for (int b = -m[1]; b <= m[1]; ++b)
                for (int c = -m[2]; c <= m[2]; ++c) {
                    const double t[3] = { a * box[0], b * box[1], c * box[2] };
                    double gap2 = 0.0;
                    for (int k = 0; k < 3; ++k) { const double g = std::max(0.0, std::abs(t[k]) - 0.5 * box[k]); gap2 += g * g; }
                    if (gap2 < cutoff2) trans.push_back({ t[0], t[1], t[2] });
                }
    }
};

/// f(j, dx, dy, dz, r2, use) for the places j .. j + 7 and every translation; r2 = 1 where use = 0.
template <class F>
CURCUMA_CELL_INLINE void visit(const Rows& R, const double* p, F&& f)
{
    const V zero = {}, unit = zero + 1.0, reach = zero + R.cutoff2, itself = zero + 1.0e-20;
    const L sign = (L)(zero - unit) ^ (L)unit;   // -1 and 1 differ in the sign bit
    const auto nearest = [&](V d, int k) __attribute__((always_inline)) {   // d - L round(d / L), halves away from zero as std::round
        const V s = d * R.inv[k], u = (V)((L)s & ~sign) + 0.5, shift = zero + 0x1.8p52;
        V t = u + shift;
        t = t - shift;
        t = t - (V)(vec::below<L>(u, t) & (L)unit);   // floor of |s| + 1/2
        const V m = (V)((L)t | ((L)s & sign));
        return d - m * R.box[k];
    };
    for (int j = 0; j < R.n; j += 8) {
        L lane = { 0, 1, 2, 3, 4, 5, 6, 7 };
        const L valid = (lane - (std::int64_t)(R.n - j)) >> 63;
        const V x = nearest(p[0] - at(&R.x[j]), 0), y = nearest(p[1] - at(&R.y[j]), 1), z = nearest(p[2] - at(&R.z[j]), 2);
        for (const auto& T : R.trans) {
            const V dx = x - T[0], dy = y - T[1], dz = z - T[2], r2 = dx * dx + dy * dy + dz * dz;
            const L use = vec::below<L>(r2, reach) & ~vec::below<L>(r2, itself) & valid;
            if (!vec::any(use)) continue;
            const V safe = vec::pick(use, r2, unit);
            f(j, dx, dy, dz, safe, use);
        }
    }
}
CURCUMA_CELL_INLINE V masked(const V& v, const L& use) { return (V)((L)v & use); }

/// Sum of central forces f d and, halved, f d (x) d.
struct Force {
    V x = {}, y = {}, z = {}, xx = {}, xy = {}, xz = {}, yy = {}, yz = {}, zz = {};
    CURCUMA_CELL_INLINE void pair(const V& f, const V& dx, const V& dy, const V& dz)
    {
        const V fx = f * dx, fy = f * dy, fz = f * dz;
        x += fx; y += fy; z += fz;
        xx += fx * dx; xy += fx * dy; xz += fx * dz; yy += fy * dy; yz += fy * dz; zz += fz * dz;
    }
    /// g += the force sum, w -= 1/2 sum f d (x) d (the virial -dE/d(strain))
    CURCUMA_CELL_INLINE void store(double* g, double* w) const
    {
        g[0] += total(x); g[1] += total(y); g[2] += total(z);
        const double a = 0.5 * total(xx), b = 0.5 * total(xy), c = 0.5 * total(xz), d = 0.5 * total(yy), e = 0.5 * total(yz), h = 0.5 * total(zz);
        w[0] -= a; w[1] -= b; w[2] -= c; w[3] -= b; w[4] -= d; w[5] -= e; w[6] -= c; w[7] -= e; w[8] -= h;
    }
};

/// Counting functions of the coordination numbers: 1 / (1 + exp(-16 (R/r - 1))) of GFN1 and D3, the product of two of GFN2.
template <bool GFN2>
CURCUMA_CELL_INLINE void counting(const V& rc, const V& ir, V& c, V& dcdr)
{
    if constexpr (GFN2) {
        V e1, e2;
        exp8(-10.0 * (rc * ir - 1.0), e1);
        exp8(-20.0 * ((rc + 2.0) * ir - 1.0), e2);
        const V c1 = 1.0 / (1.0 + e1), c2 = 1.0 / (1.0 + e2);
        c = c1 * c2;
        dcdr = -c * ir * ir * ((1.0 - c1) * 10.0 * rc + (1.0 - c2) * 20.0 * (rc + 2.0));
    } else {
        V e;
        exp8(-16.0 * (rc * ir - 1.0), e);
        c = 1.0 / (1.0 + e);
        dcdr = -c * (1.0 - c) * 16.0 * rc * ir * ir;
    }
}

/// Coordination number of one atom; on[j] = 0 leaves an atom out
template <bool GFN2>
CURCUMA_CELL_INLINE double coordinationT(const Rows& R, const double* p, double rcov, const double* rc, const double* on)
{
    V sum = {};
    visit(R, p, [&](int j, const V&, const V&, const V&, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, c, d;
        rsqrt8(r2, ir);
        counting<GFN2>(rcov + at(rc + j), ir, c, d);
        sum += masked(c * at(on + j), use);
    });
    return total(sum);
}
CURCUMA_CELL_CLONES double coordination(bool gfn2, const Rows& R, const double* p, double rcov, const double* rc, const double* on)
{
    return gfn2 ? coordinationT<true>(R, p, rcov, rc, on) : coordinationT<false>(R, p, rcov, rc, on);
}

/// Chain rule of the coordination numbers: g += dE/dx_i, w += the row's part of the virial
template <bool GFN2>
CURCUMA_CELL_INLINE void coordinationGradientT(const Rows& R, const double* p, double rcov, const double* rc, const double* on, double dEdcn, const double* dE,
    double* g, double* w)
{
    Force F;
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, c, d;
        rsqrt8(r2, ir);
        counting<GFN2>(rcov + at(rc + j), ir, c, d);
        F.pair(masked((dEdcn + at(dE + j)) * at(on + j) * d * ir, use), dx, dy, dz);
    });
    F.store(g, w);
}
CURCUMA_CELL_CLONES void coordinationGradient(bool gfn2, const Rows& R, const double* p, double rcov, const double* rc, const double* on, double dEdcn,
    const double* dE, double* g, double* w)
{
    if (gfn2) coordinationGradientT<true>(R, p, rcov, rc, on, dEdcn, dE, g, w);
    else coordinationGradientT<false>(R, p, rcov, rc, on, dEdcn, dE, g, w);
}

/// Repulsion Z_i Z_j / r exp(-sqrt(a_i a_j) r^k), k = 3/2, or k = 1 where light_i light_j = 1. Returns the row's part of the energy.
CURCUMA_CELL_CLONES double repulsion(const Rows& R, const double* p, double zeff, double root_alpha, double light, const double* z, const double* a, const double* l,
    double* g, double* w)
{
    V sum = {};
    Force F;
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, iq, e;
        rsqrt8(r2, ir);
        const V r = r2 * ir;
        rsqrt8(r, iq);
        const L one = vec::below<L>(V {} + 0.5, light * at(l + j));
        const V q = r * iq, rk = vec::pick<L, V>(one, r, r * q), drk = vec::pick<L, V>(one, V {} + 1.0, 1.5 * q), al = root_alpha * at(a + j);   // r^k and its derivative
        exp8(-al * rk, e);
        const V E = masked(zeff * at(z + j) * ir * e, use);
        sum += E;
        F.pair(-(ir + al * drk) * E * ir, dx, dy, dz);
    });
    F.store(g, w);
    return 0.5 * total(sum);
}

/// D3 with Becke-Johnson damping: c6[j], q[j] = C8 / C6, r06[j], r08[j], dc6[j] = dC6_ij/dCN_i. Returns the row's part of the energy.
CURCUMA_CELL_CLONES double dispersion(const Rows& R, const double* p, double s6, double s8, const double* c6, const double* q, const double* r06, const double* r08,
    const double* dc6, double* g, double* w, double* dEdcn)
{
    V sum = {}, dcn = {};
    Force F;
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        const V r4 = r2 * r2, r6 = r4 * r2, a = r6 + at(r06 + j), b = r6 * r2 + at(r08 + j), inv = 1.0 / (a * b), t6 = b * inv, t8 = a * inv;
        const V s = s8 * at(q + j), e = masked(s6 * t6 + s * t8, use);
        sum += at(c6 + j) * e;
        dcn += at(dc6 + j) * e;
        F.pair(masked(at(c6 + j) * (6.0 * s6 * r4 * t6 * t6 + 8.0 * s * r6 * t8 * t8), use), dx, dy, dz);
    });
    F.store(g, w);
    *dEdcn -= total(dcn);
    return -0.5 * total(sum);
}

/// D4 pair term of one atom against the places of one element: damping as below, C6_ij = sum_b u[b] W(j, b), refs <= 7 references.
/// sum[b] = sum_j damping W(j, b); g, w: gradient and the row's part of the virial.
CURCUMA_CELL_CLONES void references(const Rows& R, const double* p, double s6, double s8r4r2, double r06, double r08, int refs, const double* W, long stride,
    const double* u, double* sum, double* g, double* w)
{
    V s[7] = {};
    Force F;
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        const V r4 = r2 * r2, r6 = r4 * r2, a = r6 + r06, b8 = r6 * r2 + r08, inv = 1.0 / (a * b8), t6 = b8 * inv, t8 = a * inv;
        const V A = masked(s6 * t6 + s8r4r2 * t8, use);
        V c6 = {};
#pragma GCC unroll 7
        for (int b = 0; b < refs; ++b) {
            const V x = at(W + b * stride + j);
            c6 += u[b] * x;
            s[b] += A * x;
        }
        F.pair(masked(c6 * (6.0 * s6 * r4 * t6 * t6 + 8.0 * s8r4r2 * r6 * t8 * t8), use), dx, dy, dz);
    });
    for (int b = 0; b < refs; ++b) sum[b] = total(s[b]);
    F.store(g, w);
}

/// D4 pair damping of one place against n places from first on, summed over the images: s6 / (r^6 + r06) + s8r4r2 / (r^8 + r08)
CURCUMA_CELL_CLONES void damping(const Rows& R, const double* p, double s6, double s8r4r2, double r06, double r08, double* A)
{
    for (int j = 0; j < R.padded(); ++j) A[j] = 0.0;
    visit(R, p, [&](int j, const V&, const V&, const V&, const V& r2, const L& use) __attribute__((always_inline)) {
        const V r6 = r2 * r2 * r2, a = r6 + r06, b = r6 * r2 + r08;
        add(A + j, masked((s6 * b + s8r4r2 * a) / (a * b), use));
    });
}

/// Klopman-Ohno minus 1/r, switched off over the last Bohr before the cutoff: K[j] += f (1/sqrt(r^2 + a[j]) - 1/r)
CURCUMA_CELL_CLONES void klopmanOhno(const Rows& R, const double* p, double rcut, const double* a, double* K)
{
    visit(R, p, [&](int j, const V&, const V&, const V&, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, gam, zero = {};
        rsqrt8(r2, ir);
        rsqrt8(r2 + at(a + j), gam);
        V x = r2 * ir - (rcut - 1.0);
        x = vec::pick(vec::below<L>(x, zero), zero, x);
        const V f = 1.0 - x * x * x * (10.0 - x * (15.0 - 6.0 * x));
        add(K + j, masked(f * (gam - ir), use));
    });
}
/// Gradient of the shell p with charge q against all shells
CURCUMA_CELL_CLONES void klopmanOhnoGradient(const Rows& R, const double* p, double rcut, const double* a, double q, const double* qs, double* g, double* w)
{
    Force F;
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, gam, zero = {};
        rsqrt8(r2, ir);
        rsqrt8(r2 + at(a + j), gam);
        const V r = r2 * ir;
        V x = r - (rcut - 1.0);
        x = vec::pick(vec::below<L>(x, zero), zero, x);
        const V f = 1.0 - x * x * x * (10.0 - x * (15.0 - 6.0 * x)), df = -30.0 * x * x * (1.0 - x) * (1.0 - x);
        const V d = df * (gam - ir) + f * (ir * ir - r * gam * gam * gam);
        F.pair(masked(q * at(qs + j) * d * ir, use), dx, dy, dz);
    });
    F.store(g, w);
}

/// Real-space part of the Ewald sum of point charges, erfc(a r) / r: K[j] += sum over the images
CURCUMA_CELL_CLONES void ewald(const Rows& R, const double* p, double alpha, const double* c, double* K)
{
    visit(R, p, [&](int j, const V&, const V&, const V&, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, e, k;
        rsqrt8(r2, ir);
        exp8(-alpha * alpha * r2, e);
        erfc8(c, alpha * r2 * ir, e, k);
        add(K + j, masked(k * ir, use));
    });
}
CURCUMA_CELL_CLONES void ewaldGradient(const Rows& R, const double* p, double alpha, const double* c, double q, const double* qs, double* g, double* w)
{
    Force F;
    const double pre = 2.0 * alpha / std::sqrt(M_PI);
    visit(R, p, [&](int j, const V& dx, const V& dy, const V& dz, const V& r2, const L& use) __attribute__((always_inline)) {
        V ir, e, k;
        rsqrt8(r2, ir);
        exp8(-alpha * alpha * r2, e);
        erfc8(c, alpha * r2 * ir, e, k);
        F.pair(masked(-q * at(qs + j) * (k * ir + pre * e) * ir * ir, use), dx, dy, dz);
    });
    F.store(g, w);
}

/// Radial functions of the multipole Ewald sum, direct part (tblite coulomb/multipole.f90): damped minus screened kernels; with d = 1/r:
/// e1 .. e3 = derivatives of -erf(a r)/r divided by r each time, f3 = 1 / (1 + 6 (R/r)^3), f5 = 1 / (1 + 6 (R/r)^4).
struct MultipoleRadial { V ir, i2, i3, i5, e1, e2, e3, f3, f5, q3, q5; };
CURCUMA_CELL_INLINE void multipoleRadial(const V& r2, double alpha, const double* c, const V& rr, MultipoleRadial& m)
{
    V e, k;
    rsqrt8(r2, m.ir);
    exp8(-alpha * alpha * r2, e);
    erfc8(c, alpha * r2 * m.ir, e, k);
    const double a2 = 2.0 * alpha * alpha, ip = 1.0 / std::sqrt(M_PI);
    m.i2 = m.ir * m.ir;
    m.i3 = m.i2 * m.ir;
    m.i5 = m.i3 * m.i2;
    m.e1 = m.i2 * ((k - 1.0) * m.ir + e * (ip * a2 / alpha));
    m.e2 = m.i2 * (m.e1 + e * (ip * a2 * a2 / (3.0 * alpha)));
    m.e3 = m.i2 * (m.e2 + e * (ip * a2 * a2 * a2 / (15.0 * alpha)));
    const V x = rr * m.ir, x2 = x * x;
    m.q3 = x2 * x;
    m.q5 = x2 * x2;
    m.f3 = 1.0 / (1.0 + 6.0 * m.q3);
    m.f5 = 1.0 / (1.0 + 6.0 * m.q5);
}

/// Direct part of the interaction matrices of source i: sd[3], dd[6] (xx, xy, yy, xz, yz, zz), sq[6], added to columns of length padded()
CURCUMA_CELL_CLONES void multipoleMatrices(const Rows& R, const double* p, double alpha, const double* c, double mrad, const double* mr, double* const* sd,
    double* const* dd, double* const* sq)
{
    visit(R, p, [&](int j, const V& x, const V& y, const V& z, const V& r2, const L& use) __attribute__((always_inline)) {
        MultipoleRadial m;
        multipoleRadial(r2, alpha, c, 0.5 * (mrad + at(mr + j)), m);
        const V t1 = masked(m.f3 * m.i3 + m.e1, use), t5 = masked(m.i5 * m.f5 + m.e2, use), t3 = masked(m.f5 * m.i3 + m.e1, use);
        add(sd[0] + j, x * t1); add(sd[1] + j, y * t1); add(sd[2] + j, z * t1);
        const V v[6] = { x * x * t5, x * y * t5, y * y * t5, x * z * t5, y * z * t5, z * z * t5 };
        for (int k = 0; k < 6; ++k) {
            const bool diagonal = k == 0 || k == 2 || k == 5;
            add(dd[k] + j, diagonal ? t3 - 3.0 * v[k] : -3.0 * v[k]);
            add(sq[k] + j, diagonal ? v[k] - t3 * (1.0 / 3.0) : 2.0 * v[k]);
        }
    });
}

/// Moments of the atoms, columns of length padded(): charge, dipole, quadrupole (xx, xy, yy, xz, yz, zz)
struct Moments { const double *q, *d[3], *t[6]; };

/// Direct part of the gradient of atom i (place i of M): g += dE/dx_i, w += the row's part of the virial, returns dE/d(radius)
CURCUMA_CELL_CLONES double multipoleGradient(const Rows& R, const double* p, int i, double alpha, const double* c, const double* mr, const Moments& M, double* g, double* w)
{
    V gs[3] = {}, ws[9] = {}, dr = {};
    const double qi = M.q[i], di[3] = { M.d[0][i], M.d[1][i], M.d[2][i] };
    double ti[6];
    for (int k = 0; k < 6; ++k) ti[k] = M.t[k][i];
    const double tri = ti[0] + ti[2] + ti[5];
    visit(R, p, [&](int j, const V& mx, const V& my, const V& mz, const V& r2, const L& use) __attribute__((always_inline)) {
        const V v[3] = { -mx, -my, -mz };   // x_j - x_i
        const V rr = 0.5 * (mr[i] + at(mr + j));
        MultipoleRadial m;
        multipoleRadial(r2, alpha, c, rr, m);
        const V qj = at(M.q + j), dj[3] = { at(M.d[0] + j), at(M.d[1] + j), at(M.d[2] + j) };
        V tj[6];
        for (int k = 0; k < 6; ++k) tj[k] = at(M.t[k] + j);
        const V i7 = m.i5 * m.i2;
        const V d3 = -3.0 * m.f3 - 3.0 * m.f3 * (m.f3 - 1.0), d5 = -5.0 * m.f5 - 4.0 * m.f5 * (m.f5 - 1.0);
        const V a = di[0] * v[0] + di[1] * v[1] + di[2] * v[2], b = dj[0] * v[0] + dj[1] * v[1] + dj[2] * v[2];
        const V A = a * qj - qi * b, D = di[0] * dj[0] + di[1] * dj[1] + di[2] * dj[2], E = D * r2 - 3.0 * a * b;
        const V si[3] = { v[0] * ti[0] + v[1] * ti[1] + v[2] * ti[3], v[0] * ti[1] + v[1] * ti[2] + v[2] * ti[4], v[0] * ti[3] + v[1] * ti[4] + v[2] * ti[5] };
        const V sj[3] = { v[0] * tj[0] + v[1] * tj[1] + v[2] * tj[3], v[0] * tj[1] + v[1] * tj[2] + v[2] * tj[4], v[0] * tj[3] + v[1] * tj[4] + v[2] * tj[5] };
        const V Q = qj * (v[0] * si[0] + v[1] * si[1] + v[2] * si[2]) + qi * (v[0] * sj[0] + v[1] * sj[1] + v[2] * sj[2]);
        const V tr = qi * (tj[0] + tj[2] + tj[5]) + qj * tri;
        const V along = A * (3.0 * m.e2 - d3 * m.i5) + D * (3.0 * m.e2 - 2.0 * m.f5 * m.i5) - (E + Q) * d5 * i7 - 15.0 * m.e3 * a * b + 5.0 * m.e3 * Q - m.e2 * tr;
        const V u = m.e1 + m.f3 * m.i3, s = 3.0 * (m.f5 * m.i5 + m.e2), t = 2.0 * (m.f5 * m.i5 + m.e2);
        for (int k = 0; k < 3; ++k) {
            const V f = masked(along * v[k] - u * (qj * di[k] - qi * dj[k]) + s * (a * dj[k] + b * di[k]) - t * (qi * sj[k] + qj * si[k]), use);
            gs[k] += f;
            for (int l = 0; l < 3; ++l) ws[3 * k + l] += f * v[l];
        }
        dr += masked((9.0 * A * m.f3 * m.f3 * m.i3 * m.q3 + 12.0 * (E + Q) * m.f5 * m.f5 * m.i5 * m.q5) / rr, use);
    });
    for (int k = 0; k < 3; ++k) g[k] += total(gs[k]);
    for (int k = 0; k < 9; ++k) w[k] += 0.5 * total(ws[k]);
    return total(dr);
}

} // namespace curcuma::cellsum
