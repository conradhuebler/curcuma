/*
 * <Vectorised far-field Coulomb pair loop of the GFN-FF workspace>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (Dec 2026, lever C2-2): eeqFarInvR8 (end of file), the same far-field building block for the
 * elements of the matrix-free Phase-2 EEQ product (-gfnff.eeq_matrix_free, eeq_solver.cpp).
 *
 * Claude Generated (Dec 2026, lever C2-1): the implicit (i < j) Coulomb pair loop of
 * FFWorkspace::calcCoulombImpl<false> with the pair arithmetic in FP64 SIMD (AVX-512: 8 lanes,
 * AVX2+FMA: 4 lanes) and every accumulation in the order of the scalar loop.
 *
 * Why it is bitwise equal to the scalar loop (class A):
 *  - Pair values: the far-field pair E = q_i q_j / r, g = (q_i q_j (-1/r^2)) d / r uses only
 *    IEEE operations that are correctly rounded per lane (sub, mul, div, sqrt). The one FMA of
 *    the scalar loop is the one GCC -O3 -march=native contracts in r^2 = (dx^2 + dy^2) + dz^2
 *    (checked in the disassembly of release/, GCC 16.2, Dec 2026: vmulpd (dx,dy), vaddsd,
 *    vfmadd231sd dz); it is written here explicitly and contraction is switched off in this
 *    header, so no other product is fused.
 *  - Near-field pairs (gamma r < 6.5: erf, exp) are evaluated per lane by the scalar statements
 *    of the loop with r^2 from the vector pass (libm erf/exp, no contraction site).
 *  - Order: energy and gradient row i are summed lane by lane in j order (a sequential chain,
 *    held in registers instead of memory: the same additions in the same order); each row j
 *    receives one contribution per i, so its vector update (non-contributing lanes subtract +0.0,
 *    which leaves every value including -0.0 unchanged) keeps the per-row order of the scalar loop.
 * Builds without AVX-512 or AVX2+FMA, non-x86, other compilers and CURCUMA_PORTABLE_MATH
 * (vendored erf with its own contraction choices) keep the scalar loop (CURCUMA_COULOMB_SIMD
 * undefined). Bitwise identity was checked on one GCC 16 -march=native AVX-512 build; under
 * other flags the scalar loop may contract differently and the two forms then agree only to
 * the rounding of r^2.
 */
#pragma once
#include "coulomb_farfield.h"

#include "src/core/math_compat.h"

#include <cmath>
#include <cstdint>

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(CURCUMA_PORTABLE_MATH) \
    && (defined(__AVX512F__) || (defined(__AVX2__) && defined(__FMA__)))
#define CURCUMA_COULOMB_SIMD 1
#include <immintrin.h>

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif

namespace curcuma_coulomb_simd {

/// Far-field threshold (gamma r)^2 = 6.5^2, the same constant as COULOMB_FARFIELD_X2 in ff_workspace_gfnff.cpp.
inline constexpr double kFarX2 = curcuma_coulomb_farfield::kX2;   // 42.25

/// Per-lane results of one block of W partners j0..j0+W-1 of atom i.
struct LaneBuffer {
    alignas(64) double e[8];
    alignas(64) double gx[8];
    alignas(64) double gy[8];
    alignas(64) double gz[8];
    alignas(64) double r2[8];
    alignas(64) double dx[8];
    alignas(64) double dy[8];
    alignas(64) double dz[8];
};

/**
 * @brief Claude Generated (Dec 2026): near-field pair (general erf branch) of calcCoulombImpl, statement for statement.
 * @param r2 squared distance from the vector pass (same FMA order as the scalar loop)
 * Adds to E and the row-i registers and subtracts from row j (Gj, 3 doubles), as the scalar loop does.
 */
template <bool GRAD>
inline void nearPair(double qi, double qj, double alp_sum, double r2, double dx, double dy, double dz, double rcut,
                     double& E, double& gix, double& giy, double& giz, double* Gj)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    const double rij = std::sqrt(r2);  // == rij_vec.norm() of the scalar loop
    if (rij > rcut || rij < 1e-10) return;
    const double gamma_ij = 1.0 / std::sqrt(alp_sum);
    const double gamma_r = gamma_ij * rij;
    const double erf_term = curcuma_erf(gamma_r);
    E += qi * qj * erf_term / rij;
    if constexpr (GRAD) {
        const double sqrt_pi = 1.772453850905516;
        const double exp_term = std::exp(-gamma_r * gamma_r);
        const double derf_dr = gamma_ij * exp_term * (2.0 / sqrt_pi);
        const double dEdr_pair = qi * qj * (derf_dr / rij - erf_term / (rij * rij));
        const double gx = dEdr_pair * dx / rij;
        const double gy = dEdr_pair * dy / rij;
        const double gz = dEdr_pair * dz / rij;
        gix += gx;
        giy += gy;
        giz += gz;
        Gj[0] -= gx;
        Gj[1] -= gy;
        Gj[2] -= gz;
    }
}

#if defined(__AVX512F__)
inline constexpr int kLanes = 8;

/// Claude Generated (Dec 2026): x, y, z of 8 consecutive rows of a row-major N x 3 array (24 doubles).
inline void loadRows8(const double* p, __m512d& X, __m512d& Y, __m512d& Z)
{
    alignas(64) static const long long ix1[8] = { 0, 3, 6, 9, 12, 15, 0, 0 }, ix2[8] = { 0, 1, 2, 3, 4, 5, 10, 13 };
    alignas(64) static const long long iy1[8] = { 1, 4, 7, 10, 13, 0, 0, 0 }, iy2[8] = { 0, 1, 2, 3, 4, 8, 11, 14 };
    alignas(64) static const long long iz1[8] = { 2, 5, 8, 11, 14, 0, 0, 0 }, iz2[8] = { 0, 1, 2, 3, 4, 9, 12, 15 };
    const __m512d v0 = _mm512_loadu_pd(p), v1 = _mm512_loadu_pd(p + 8), v2 = _mm512_loadu_pd(p + 16);
    X = _mm512_permutex2var_pd(_mm512_permutex2var_pd(v0, _mm512_load_si512(ix1), v1), _mm512_load_si512(ix2), v2);
    Y = _mm512_permutex2var_pd(_mm512_permutex2var_pd(v0, _mm512_load_si512(iy1), v1), _mm512_load_si512(iy2), v2);
    Z = _mm512_permutex2var_pd(_mm512_permutex2var_pd(v0, _mm512_load_si512(iz1), v1), _mm512_load_si512(iz2), v2);
}

/// Claude Generated (Dec 2026): G[3 j0 .. 3 j0 + 23] -= interleave(gx, gy, gz) (8 rows of a row-major N x 3 array).
inline void subRows8(double* p, __m512d gx, __m512d gy, __m512d gz)
{
    alignas(64) static const long long a1[8] = { 0, 8, 0, 1, 9, 0, 2, 10 }, a2[8] = { 0, 1, 8, 3, 4, 9, 6, 7 };
    alignas(64) static const long long b1[8] = { 0, 3, 11, 0, 4, 12, 0, 5 }, b2[8] = { 10, 1, 2, 11, 4, 5, 12, 7 };
    alignas(64) static const long long c1[8] = { 13, 0, 6, 14, 0, 7, 15, 0 }, c2[8] = { 0, 13, 2, 3, 14, 5, 6, 15 };
    const __m512d w0 = _mm512_permutex2var_pd(_mm512_permutex2var_pd(gx, _mm512_load_si512(a1), gy), _mm512_load_si512(a2), gz);
    const __m512d w1 = _mm512_permutex2var_pd(_mm512_permutex2var_pd(gx, _mm512_load_si512(b1), gy), _mm512_load_si512(b2), gz);
    const __m512d w2 = _mm512_permutex2var_pd(_mm512_permutex2var_pd(gx, _mm512_load_si512(c1), gy), _mm512_load_si512(c2), gz);
    _mm512_storeu_pd(p, _mm512_sub_pd(_mm512_loadu_pd(p), w0));
    _mm512_storeu_pd(p + 8, _mm512_sub_pd(_mm512_loadu_pd(p + 8), w1));
    _mm512_storeu_pd(p + 16, _mm512_sub_pd(_mm512_loadu_pd(p + 16), w2));
}

/**
 * @brief Claude Generated (Dec 2026): far-field pair values of partners j0..j0+nl-1 (nl <= 8) of atom i, AVX-512.
 * @param[out] contrib lanes that add the far-field pair (q_j valid, alp_j valid, far, r <= rcut)
 * @param[out] near lanes for the scalar erf branch (q_j valid, alp_j valid, not far)
 * With rows_done the full block (nl == 8) has already subtracted the far-field gradient from rows j.
 */
template <bool GRAD>
inline void block(const double* geo, const double* q, const double* alp, int j0, int nl, double xi, double yi,
                  double zi, double qi, double alp_i, double rcut, double* G, LaneBuffer& b, unsigned& contrib,
                  unsigned& near, bool& rows_done)
{
    __m512d X, Y, Z;
    const __mmask8 live = (nl >= 8) ? __mmask8(0xFF) : __mmask8((1u << nl) - 1u);
    if (nl >= 8) {
        loadRows8(geo + 3 * static_cast<std::int64_t>(j0), X, Y, Z);
    } else {
        alignas(64) double tx[8] = { 0 }, ty[8] = { 0 }, tz[8] = { 0 };
        for (int l = 0; l < nl; ++l) {
            const double* r = geo + 3 * static_cast<std::int64_t>(j0 + l);
            tx[l] = r[0];
            ty[l] = r[1];
            tz[l] = r[2];
        }
        X = _mm512_load_pd(tx);
        Y = _mm512_load_pd(ty);
        Z = _mm512_load_pd(tz);
    }
    const __m512d Q = _mm512_maskz_loadu_pd(live, q + j0);
    const __m512d A = _mm512_maskz_loadu_pd(live, alp + j0);
    const __m512d dx = _mm512_sub_pd(_mm512_set1_pd(xi), X);
    const __m512d dy = _mm512_sub_pd(_mm512_set1_pd(yi), Y);
    const __m512d dz = _mm512_sub_pd(_mm512_set1_pd(zi), Z);
    const __m512d r2 = _mm512_fmadd_pd(dz, dz, _mm512_add_pd(_mm512_mul_pd(dx, dx), _mm512_mul_pd(dy, dy)));
    const __m512d asum = _mm512_add_pd(_mm512_set1_pd(alp_i), A);
    const __mmask8 valid = live & _mm512_cmp_pd_mask(Q, Q, _CMP_ORD_Q) & _mm512_cmp_pd_mask(A, _mm512_setzero_pd(), _CMP_NLE_UQ);
    const __mmask8 far = _mm512_cmp_pd_mask(r2, _mm512_mul_pd(_mm512_set1_pd(kFarX2), asum), _CMP_GE_OQ);
    const __m512d r = _mm512_sqrt_pd(r2);
    const __mmask8 incut = _mm512_cmp_pd_mask(r, _mm512_set1_pd(rcut), _CMP_NGT_UQ);
    const __m512d qq = _mm512_mul_pd(_mm512_set1_pd(qi), Q);
    _mm512_store_pd(b.e, _mm512_div_pd(qq, r));
    const __mmask8 c = valid & far & incut;
    contrib = c;
    near = valid & static_cast<__mmask8>(~far);
    rows_done = false;
    if constexpr (GRAD) {
        const __m512d d = _mm512_mul_pd(_mm512_div_pd(_mm512_set1_pd(-1.0), _mm512_mul_pd(r, r)), qq);
        const __m512d gx = _mm512_maskz_mov_pd(c, _mm512_div_pd(_mm512_mul_pd(d, dx), r));
        const __m512d gy = _mm512_maskz_mov_pd(c, _mm512_div_pd(_mm512_mul_pd(d, dy), r));
        const __m512d gz = _mm512_maskz_mov_pd(c, _mm512_div_pd(_mm512_mul_pd(d, dz), r));
        _mm512_store_pd(b.gx, gx);
        _mm512_store_pd(b.gy, gy);
        _mm512_store_pd(b.gz, gz);
        if (nl >= 8) {
            subRows8(G + 3 * static_cast<std::int64_t>(j0), gx, gy, gz);
            rows_done = true;
        }
    }
    if (near) {
        _mm512_store_pd(b.r2, r2);
        _mm512_store_pd(b.dx, dx);
        _mm512_store_pd(b.dy, dy);
        _mm512_store_pd(b.dz, dz);
    }
}
#else  // AVX2 + FMA
inline constexpr int kLanes = 4;

/// Claude Generated (Dec 2026): AVX2 form of block() above, 4 lanes, rows j updated in the lane loop.
template <bool GRAD>
inline void block(const double* geo, const double* q, const double* alp, int j0, int nl, double xi, double yi,
                  double zi, double qi, double alp_i, double rcut, double* /*G*/, LaneBuffer& b, unsigned& contrib,
                  unsigned& near, bool& rows_done)
{
    alignas(32) double tx[4] = { 0 }, ty[4] = { 0 }, tz[4] = { 0 }, tq[4] = { 0 }, ta[4] = { 0 };
    for (int l = 0; l < nl; ++l) {
        const double* r = geo + 3 * static_cast<std::int64_t>(j0 + l);
        tx[l] = r[0];
        ty[l] = r[1];
        tz[l] = r[2];
        tq[l] = q[j0 + l];
        ta[l] = alp[j0 + l];
    }
    const unsigned live = (nl >= 4) ? 0xFu : ((1u << nl) - 1u);
    const __m256d Q = _mm256_load_pd(tq), A = _mm256_load_pd(ta);
    const __m256d dx = _mm256_sub_pd(_mm256_set1_pd(xi), _mm256_load_pd(tx));
    const __m256d dy = _mm256_sub_pd(_mm256_set1_pd(yi), _mm256_load_pd(ty));
    const __m256d dz = _mm256_sub_pd(_mm256_set1_pd(zi), _mm256_load_pd(tz));
    const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_add_pd(_mm256_mul_pd(dx, dx), _mm256_mul_pd(dy, dy)));
    const __m256d asum = _mm256_add_pd(_mm256_set1_pd(alp_i), A);
    const unsigned valid = live & static_cast<unsigned>(_mm256_movemask_pd(_mm256_cmp_pd(Q, Q, _CMP_ORD_Q)))
        & static_cast<unsigned>(_mm256_movemask_pd(_mm256_cmp_pd(A, _mm256_setzero_pd(), _CMP_NLE_UQ)));
    const unsigned far = static_cast<unsigned>(
        _mm256_movemask_pd(_mm256_cmp_pd(r2, _mm256_mul_pd(_mm256_set1_pd(kFarX2), asum), _CMP_GE_OQ)));
    const __m256d r = _mm256_sqrt_pd(r2);
    const unsigned incut = static_cast<unsigned>(_mm256_movemask_pd(_mm256_cmp_pd(r, _mm256_set1_pd(rcut), _CMP_NGT_UQ)));
    const __m256d qq = _mm256_mul_pd(_mm256_set1_pd(qi), Q);
    _mm256_store_pd(b.e, _mm256_div_pd(qq, r));
    contrib = valid & far & incut;
    near = valid & (~far & 0xFu);
    rows_done = false;
    if constexpr (GRAD) {
        const __m256d d = _mm256_mul_pd(_mm256_div_pd(_mm256_set1_pd(-1.0), _mm256_mul_pd(r, r)), qq);
        _mm256_store_pd(b.gx, _mm256_div_pd(_mm256_mul_pd(d, dx), r));
        _mm256_store_pd(b.gy, _mm256_div_pd(_mm256_mul_pd(d, dy), r));
        _mm256_store_pd(b.gz, _mm256_div_pd(_mm256_mul_pd(d, dz), r));
    }
    if (near) {
        _mm256_store_pd(b.r2, r2);
        _mm256_store_pd(b.dx, dx);
        _mm256_store_pd(b.dy, dy);
        _mm256_store_pd(b.dz, dz);
    }
}
#endif

/**
 * @brief Claude Generated (Dec 2026, lever C2-1): implicit Coulomb pairs (i in [atom_begin, atom_end), j > i) of
 * calcCoulombImpl<false> with the exact far-field shortcut on, vectorised over j (see the file comment).
 * @param geo  row-major N x 3 positions (Bohr)
 * @param q    EEQ charges (NaN = skip), @param alp alpeeq per atom (<= 0 = skip)
 * @param rcut m_coulomb_implicit_rcut (Bohr)
 * @param[in,out] energy acc.energy.coulomb, @param[in,out] G row-major N x 3 gradient accumulator (GRAD only)
 * Not inlined: its contraction setting (fp-contract=off) differs from the caller's.
 */
template <bool GRAD>
[[gnu::noinline]] inline void implicitPairs(int atom_begin, int atom_end, int natoms, const double* geo, const double* q,
                          const double* alp, double rcut, double& energy, double* G)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    LaneBuffer b;
    double E = energy;
    for (int i = atom_begin; i < atom_end; ++i) {
        const double qi = q[i];
        const double alp_i = alp[i];
        if (std::isnan(qi) || alp_i <= 0.0) continue;
        const double xi = geo[3 * static_cast<std::int64_t>(i)];
        const double yi = geo[3 * static_cast<std::int64_t>(i) + 1];
        const double zi = geo[3 * static_cast<std::int64_t>(i) + 2];
        double gix = 0.0, giy = 0.0, giz = 0.0;
        double* Gi = GRAD ? G + 3 * static_cast<std::int64_t>(i) : nullptr;
        if constexpr (GRAD) {
            gix = Gi[0];
            giy = Gi[1];
            giz = Gi[2];
        }
        for (int j0 = i + 1; j0 < natoms; j0 += kLanes) {
            const int nl = (natoms - j0 < kLanes) ? natoms - j0 : kLanes;
            unsigned contrib = 0, near = 0;
            bool rows_done = false;
            block<GRAD>(geo, q, alp, j0, nl, xi, yi, zi, qi, alp_i, rcut, G, b, contrib, near, rows_done);
            if (contrib == ((1u << kLanes) - 1u)) {
                // whole block in the far field: the sequential sums of the scalar loop, lane by lane
                for (int l = 0; l < kLanes; ++l) {
                    E += b.e[l];
                    if constexpr (GRAD) {
                        gix += b.gx[l];
                        giy += b.gy[l];
                        giz += b.gz[l];
                        if (!rows_done) {
                            double* Gj = G + 3 * static_cast<std::int64_t>(j0 + l);
                            Gj[0] -= b.gx[l];
                            Gj[1] -= b.gy[l];
                            Gj[2] -= b.gz[l];
                        }
                    }
                }
                continue;
            }
            for (int l = 0; l < nl; ++l) {
                const unsigned bit = 1u << l;
                if (contrib & bit) {
                    E += b.e[l];
                    if constexpr (GRAD) {
                        gix += b.gx[l];
                        giy += b.gy[l];
                        giz += b.gz[l];
                        if (!rows_done) {
                            double* Gj = G + 3 * static_cast<std::int64_t>(j0 + l);
                            Gj[0] -= b.gx[l];
                            Gj[1] -= b.gy[l];
                            Gj[2] -= b.gz[l];
                        }
                    }
                } else if (near & bit) {
                    const int j = j0 + l;
                    nearPair<GRAD>(qi, q[j], alp_i + alp[j], b.r2[l], b.dx[l], b.dy[l], b.dz[l], rcut, E, gix, giy,
                                   giz, GRAD ? G + 3 * static_cast<std::int64_t>(j) : nullptr);
                }
            }
        }
        if constexpr (GRAD) {
            Gi[0] = gix;
            Gi[1] = giy;
            Gi[2] = giz;
        }
    }
    energy = E;
}

} // namespace curcuma_coulomb_simd

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif

// Outside the contraction-off region so that it inlines into eeq_solver.cpp: it has no product that could be fused
// (r^2 uses explicit FMAs, the far test compares two products, 1/r is a division).
namespace curcuma_coulomb_simd {

/**
 * @brief Claude Generated (Dec 2026, C2-2): the far-field part of eight Phase-2 EEQ elements a_ij = 1/r_ij,
 * j = j0..j0+7, the building block of the matrix-free EEQ product (eeq_solver.cpp, phase2Elements8).
 * r^2 in the FMA order of the EEQ matrix build, fma(dz, dz, fma(dy, dy, dx^2)) (not the Coulomb loop's order), r by
 * IEEE sqrt, 1/r by IEEE division; far test r*r >= 42.25 (alpha_i + alpha_j) as the build. AVX-512: one pass;
 * AVX2: two 4-lane passes. Lanes outside the far field are left to the caller's scalar element (erf).
 * @param X,Y,Z,alpha SoA arrays, 8 readable entries from j0
 * @param[out] inv_r 1/r of the eight lanes; @return far mask (bit l = lane l in the exact far field)
 */
inline unsigned eeqFarInvR8(const double* X, const double* Y, const double* Z, const double* alpha, int i, int j0,
                            double* inv_r)
{
#if defined(__AVX512F__)
    const __m512d dx = _mm512_sub_pd(_mm512_set1_pd(X[i]), _mm512_loadu_pd(X + j0));
    const __m512d dy = _mm512_sub_pd(_mm512_set1_pd(Y[i]), _mm512_loadu_pd(Y + j0));
    const __m512d dz = _mm512_sub_pd(_mm512_set1_pd(Z[i]), _mm512_loadu_pd(Z + j0));
    const __m512d r = _mm512_sqrt_pd(_mm512_fmadd_pd(dz, dz, _mm512_fmadd_pd(dy, dy, _mm512_mul_pd(dx, dx))));
    const __m512d asum = _mm512_add_pd(_mm512_set1_pd(alpha[i]), _mm512_loadu_pd(alpha + j0));
    const __mmask8 far = _mm512_cmp_pd_mask(_mm512_mul_pd(r, r), _mm512_mul_pd(_mm512_set1_pd(kFarX2), asum), _CMP_GE_OQ);
    _mm512_storeu_pd(inv_r, _mm512_div_pd(_mm512_set1_pd(1.0), r));
    return far;
#else
    unsigned far = 0;
    for (int h = 0; h < 8; h += 4) {
        const __m256d dx = _mm256_sub_pd(_mm256_set1_pd(X[i]), _mm256_loadu_pd(X + j0 + h));
        const __m256d dy = _mm256_sub_pd(_mm256_set1_pd(Y[i]), _mm256_loadu_pd(Y + j0 + h));
        const __m256d dz = _mm256_sub_pd(_mm256_set1_pd(Z[i]), _mm256_loadu_pd(Z + j0 + h));
        const __m256d r = _mm256_sqrt_pd(_mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx))));
        const __m256d asum = _mm256_add_pd(_mm256_set1_pd(alpha[i]), _mm256_loadu_pd(alpha + j0 + h));
        far |= static_cast<unsigned>(_mm256_movemask_pd(
                   _mm256_cmp_pd(_mm256_mul_pd(r, r), _mm256_mul_pd(_mm256_set1_pd(kFarX2), asum), _CMP_GE_OQ))) << h;
        _mm256_storeu_pd(inv_r + h, _mm256_div_pd(_mm256_set1_pd(1.0), r));
    }
    return far;
#endif
}

} // namespace curcuma_coulomb_simd

#endif  // CURCUMA_COULOMB_SIMD
