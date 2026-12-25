/*
 * < EEQ (Electronegativity Equalization) Charge Solver - Implementation >
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * Extracted from GFN-FF implementation (gfnff_method.cpp) for reusability
 * across all force field methods (UFF, QMDFF, D4 dispersion).
 *
 * References:
 * - S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665-15673
 * - R. T. Sanderson, Chemical Bonds and Bond Energy, Academic Press, 1976
 *
 * Claude Generated - December 2025
 */

// Claude Generated (March 2026): Enable BLAS-accelerated Eigen for EEQ linear solves
// Defined per-file to avoid Eigen 3.4 complex-type conflicts in other TUs (e.g., lbfgs.cpp)
#ifdef HAVE_BLAS
#ifndef EIGEN_USE_BLAS
#define EIGEN_USE_BLAS
#endif
#endif

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "src/core/energy_calculators/ff_methods/pme.h"  // Dec 2026 (lgfnff)
#include "src/tools/bmt_utils.h"
#include "eeq_solver.h"
#include "coulomb_farfield.h"  // shared far-field threshold, CPU and GPU (Dec 19, 2026)
#include "src/core/periodic_table.h"
#include "gfnff_par.h"  // EEQ parameters (chi_eeq, gam_eeq, alpha_eeq, cnf_eeq)
#include "cn_calculator.h"  // Shared CN calculation utility

#include "src/core/citation_registry.h"  // Claude Generated (Dec 2026) - ppcg preprint
#include "src/core/curcuma_logger.h"
#include "src/core/elements.h"
#include "src/core/math_compat.h"
#include "src/tools/spatial_cell_list.h"

#include <mutex>
#include <stdexcept>
#include <Eigen/Dense>
#include <atomic>
#include <cmath>
#include <algorithm>
#include <queue>
#include <thread>
#include <future>
#include <fmt/format.h>
#include <fstream>
#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#include "src/core/blas_threads.h"  // ScopedBlasThreads — give threaded LAPACK the EnergyCalculator budget

#include <cstring>
#if defined(__x86_64__) && defined(__SSE2__)
#include <immintrin.h>  // _mm_stream_si64 / _mm_sfence (non-temporal stores in the Phase-2 matrix build)
#endif
// Outside the SSE2 guard: MSVC (_M_X64) and Apple ARM do not define __x86_64__.
#include "src/core/output_symbols.h"
#include "src/core/gpu_fallback.h"
#include "coulomb_pair_simd.h"  // C2-2 (Dec 2026): shared SIMD far-field block of the matrix-free Phase-2 product

using namespace GFNFFParameters;  // Access to chi_eeq, gam_eeq, alpha_eeq, cnf_eeq

// ===== Threaded Cholesky for the EEQ Schur solve (Claude Generated, Jun 2026) =====
//
// The EEQ Schur-Cholesky solve (factorize A_nn once, back-substitute the nfrag+1
// RHS columns) dominated the cost on large many-fragment systems (mixture: 6200
// atoms / 1400 fragments → ~4.4 s, serial). Eigen's LLT runs single-threaded here
// (EIGEN_USE_BLAS does not route the dense Cholesky; EIGEN_USE_LAPACKE is off),
// and OpenBLAS thread count had no effect. Route the factorization AND the
// multi-RHS back-substitution through the threaded LAPACK (dpotrf/dpotrs) that
// the already-linked BLAS/LAPACK (OpenBLAS/MKL) provides — portable to any
// BLAS/LAPACK, not tied to the lapacke C interface. Falls back to Eigen LLT when
// built without BLAS.
//
// LAPACK is column-major; curcuma's `Matrix` is row-major, so the LAPACK path uses
// column-major Eigen::MatrixXd (`ColMatrix`) and converts at the boundaries (O(N²),
// negligible vs the O(N³) factorization).
namespace {

/// Claude Generated (Dec 2026, P1): set-up memory checkpoint of the EEQ solver, one line
/// `GFNFFMEMCP eeq:<label> rss_mb=.. hwm_mb=.. <name>=<MiB> ...` on stderr. Same gate as GFNFF's
/// gfnffMemCheckpoint (verbosity >= 3 or -gfnff.dev_memcp=1); prints only, no numerical path depends on it.
bool eeqMemCheckpointOn()
{
    static const bool env_on = [] { const char* e = curcuma::gfnff::devopt("dev_memcp"); return e && *e && *e != '0'; }();
    return env_on || CurcumaLogger::get_verbosity() >= 3;
}
void eeqMemCheckpoint(const char* label, const std::vector<std::pair<std::string, size_t>>& items)
{
    if (!eeqMemCheckpointOn()) return;
    double rss = -1.0, hwm = -1.0;
#ifdef __linux__
    std::ifstream in("/proc/self/status");
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("VmRSS:", 0) == 0) rss = std::atof(line.c_str() + 6) / 1024.0;
        else if (line.rfind("VmHWM:", 0) == 0) hwm = std::atof(line.c_str() + 6) / 1024.0;
    }
#endif
    std::string s = fmt::format("GFNFFMEMCP eeq:{} rss_mb={:.0f} hwm_mb={:.0f}", label, rss, hwm);
    for (const auto& [name, bytes] : items)
        if (bytes > 0) s += fmt::format(" {}={:.0f}MiB", name, static_cast<double>(bytes) / 1048576.0);
    fmt::print(stderr, "{}\n", s);
}

// Claude Generated (Oct 2026): exact far field of A_ij = erf(gamma_ij r)/r: for gamma_ij^2 r^2 >= 42.25
// (gamma_ij r >= 6.5, gamma_ij = 1/sqrt(alpha_i+alpha_j)) erf is exactly 1.0 in FP64 (std::erf and
// portable_erf from x >= 5.9216), so A_ij = 1/r. Test r^2 >= X2*(alpha_i+alpha_j) needs no sqrt/erf.
// Same constant as COULOMB_FARFIELD_X2 in ff_workspace_gfnff.cpp. Switch: farfield_shortcut.
constexpr double EEQ_FARFIELD_X2 = curcuma_coulomb_farfield::kX2;
#if defined(CURCUMA_COULOMB_SIMD)
static_assert(EEQ_FARFIELD_X2 == curcuma_coulomb_simd::kFarX2, "shared far-field threshold (coulomb_pair_simd.h)");
#endif

/// Claude Generated (Oct 2026): store one double without reading its cache line first (MOVNTI on x86-64).
/// Moves the 64 bits unchanged; used where a matrix far larger than the caches is written once.
inline void stream_store_double(double* p, double v)
{
#if defined(__x86_64__) && defined(__SSE2__)
    long long bits;
    std::memcpy(&bits, &v, sizeof bits);
    _mm_stream_si64(reinterpret_cast<long long*>(p), bits);
#else
    *p = v;
#endif
}
/// Orders the non-temporal stores of this thread before later loads/stores (SFENCE).
inline void stream_store_fence()
{
#if defined(__x86_64__) && defined(__SSE2__)
    _mm_sfence();
#endif
}

/// Rows per block of the threaded ppcg matvec (fixed, independent of the thread count => bitwise reproducible).
constexpr int kPpcgMatvecBlockRows = 64;

/// Claude Generated (Dec 2026): block size of the ppcg matvec; -gfnff.dev_ppcg_matvec_block=<rows> overrides it
/// (measurement hook, changes rounding by ulp; the packed Phase-2 storage then stays off).
int ppcgMatvecBlock()
{
    static const int b = [] {
        const char* e = curcuma::gfnff::devopt("dev_ppcg_matvec_block");
        const int v = e ? std::atoi(e) : 0;
        return v > 0 ? v : kPpcgMatvecBlockRows;
    }();
    return b;
}

/// Claude Generated (Dec 2026, H5): smallest atom count for the packed (upper block-row) Phase-2 matrix.
/// Equal to the threshold of the tiled plausibility pass (quadFormsSymmetricTiled), which reads it.
constexpr int kPackedPhase2MinAtoms = 1024;

/**
 * @brief Claude Generated (Dec 2026, H7): one row i of block row I of the symmetric ppcg matvec, single pass.
 *
 * The stored row runs from column i0 = I*block: first the diagonal tile (nd columns, dot product only, both
 * triangles stored), then the nr columns of the tiles J > I. It returns
 *   own_i = sum_{j >= i0} a_ij x_j     (8 fixed lanes, lane l takes j = i0 + l mod 8, fixed pairwise lane sum,
 *                                      then the scalar tail)
 * and updates t_j = fma(a_ij, x_i, t_j) for the nr columns (the transposed contribution, accumulated over the
 * rows of the block in ascending i, starting from 0). Explicit fused multiply-adds fix order and rounding in
 * this source, independent of the thread count. It replaces two dgemv calls per tile (Eigen -> MKL with
 * EIGEN_USE_BLAS, unspecified internal order) and reads each row as one contiguous stream instead of 64-column
 * pieces of 64 strided rows (memory-level parallelism at 1 thread).
 * @param nd diagonal-tile width, a multiple of 8 unless nr == 0 (last block row)
 */
inline double ppcgRowFused(const double* ar, int nd, int nr, const double* xd, double xv, double* t)
{
    double acc[8] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    const int nd8 = nd & ~7;
    for (int j = 0; j < nd8; j += 8)
        for (int l = 0; l < 8; ++l) acc[l] = std::fma(ar[j + l], xd[j + l], acc[l]);
    const double* br = ar + nd;
    const double* xr = xd + nd;
    const int nr8 = nr & ~7;
    for (int j = 0; j < nr8; j += 8) {
        for (int l = 0; l < 8; ++l) {
            acc[l] = std::fma(br[j + l], xr[j + l], acc[l]);
            t[j + l] = std::fma(br[j + l], xv, t[j + l]);
        }
    }
    double s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (int j = nd8; j < nd; ++j) s = std::fma(ar[j], xd[j], s);
    for (int j = nr8; j < nr; ++j) {
        s = std::fma(br[j], xr[j], s);
        t[j] = std::fma(br[j], xv, t[j]);
    }
    return s;
}

/**
 * @brief Claude Generated (Dec 2026, C1): ppcgRowFused on an FP32 row (-gfnff.eeq_fp32).
 *
 * Same tiles, lanes and summation order as ppcgRowFused; each stored float a_ij is widened to double (exact) and
 * multiplied and summed in FP64, so only the one rounding of the matrix entry differs from the FP64 path. Reads
 * half the bytes of the FP64 row (the CPU matvec is bandwidth bound). Thread-count independent as ppcgRowFused.
 */
#if defined(__GNUC__) || defined(__clang__)
#define C1_NOINLINE __attribute__((noinline))
#else
#define C1_NOINLINE
#endif
/// noinline (C1): kept out of the matvec lambda so the FP64 branch there keeps its former code generation
/// (inlined, the FP64 ppcg matvec at 1 thread became 65 % slower, Dec 15, 2026).
C1_NOINLINE double ppcgRowFusedF32(const float* ar, int nd, int nr, const double* xd, double xv, double* t)
{
#if defined(__AVX512F__)
    // Explicit AVX-512 form of the lane loops below (GCC vectorised them only partly): lane l of the vector is acc[l],
    // the same fused multiply-adds in the same order, so the result is bitwise that of the scalar form.
    {
        __m512d vacc = _mm512_setzero_pd();
        const int nd8v = nd & ~7;
        for (int j = 0; j < nd8v; j += 8)
            vacc = _mm512_fmadd_pd(_mm512_cvtps_pd(_mm256_loadu_ps(ar + j)), _mm512_loadu_pd(xd + j), vacc);
        const float* brv = ar + nd;
        const double* xrv = xd + nd;
        const __m512d vx = _mm512_set1_pd(xv);
        const int nr8v = nr & ~7;
        for (int j = 0; j < nr8v; j += 8) {
            const __m512d a = _mm512_cvtps_pd(_mm256_loadu_ps(brv + j));
            vacc = _mm512_fmadd_pd(a, _mm512_loadu_pd(xrv + j), vacc);
            _mm512_storeu_pd(t + j, _mm512_fmadd_pd(a, vx, _mm512_loadu_pd(t + j)));
        }
        alignas(64) double acc[8];
        _mm512_store_pd(acc, vacc);
        double s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
        for (int j = nd8v; j < nd; ++j) s = std::fma(static_cast<double>(ar[j]), xd[j], s);
        for (int j = nr8v; j < nr; ++j) {
            const double a = static_cast<double>(brv[j]);
            s = std::fma(a, xrv[j], s);
            t[j] = std::fma(a, xv, t[j]);
        }
        return s;
    }
#endif
    double acc[8] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    const int nd8 = nd & ~7;
    for (int j = 0; j < nd8; j += 8)
        for (int l = 0; l < 8; ++l) acc[l] = std::fma(static_cast<double>(ar[j + l]), xd[j + l], acc[l]);
    const float* br = ar + nd;
    const double* xr = xd + nd;
    const int nr8 = nr & ~7;
    for (int j = 0; j < nr8; j += 8) {
        for (int l = 0; l < 8; ++l) {
            const double a = static_cast<double>(br[j + l]);
            acc[l] = std::fma(a, xr[j + l], acc[l]);
            t[j + l] = std::fma(a, xv, t[j + l]);
        }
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

/// Claude Generated (Dec 2026, C1): off-diagonal Phase-2 element from r_ij, by the statements of the matrix build
/// in calculateFinalCharges (cutoff, exact far field 1/r, else erf(gamma r)/r).
inline double phase2ElementFromR(double r, double a_sum, double cutoff_sq, bool farfield)
{
    if (cutoff_sq > 0.0 && r * r > cutoff_sq) return 0.0;
    if (farfield && r * r >= EEQ_FARFIELD_X2 * a_sum) return 1.0 / r;
    const double gamma_ij = 1.0 / std::sqrt(a_sum);
    return curcuma_erf(gamma_ij * r) / r;
}

/// Claude Generated (Dec 2026, C1): r_ij as the inline-distance build forms it (explicit FMA order).
inline double phase2Distance(const double* X, const double* Y, const double* Z, int i, int j)
{
    const double dx = X[i] - X[j];
    const double dy = Y[i] - Y[j];
    const double dz = Z[i] - Z[j];
    return std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
}

/**
 * @brief Claude Generated (Dec 2026, C1): eight Phase-2 elements a_ij, j = j0..j0+7, of row i, formed on the fly in FP64.
 *
 * Vector path (AVX-512 or AVX2, curcuma_coulomb_simd::eeqFarInvR8): distances with the build's FMA order, IEEE sqrt and division (correctly rounded, so equal to
 * the scalar statements); lanes outside the exact far field (or inside a cutoff, or j == i) are redone by the scalar
 * element (erf). Values equal the stored FP64 matrix up to the contraction choices inside curcuma_erf.
 */
inline void phase2Elements8(int i, int j0, const double* X, const double* Y, const double* Z, const double* alpha,
                            double diag_i, double cutoff_sq, bool farfield, double* out)
{
#if defined(CURCUMA_COULOMB_SIMD)
    // C2-2 (Dec 2026): far-field lanes from the shared SIMD block of coulomb_pair_simd.h (AVX-512, or 2 x 4 lanes AVX2;
    // the former AVX-512-only code moved there unchanged), the rest by the scalar element.
    if (farfield && !(cutoff_sq > 0.0)) {
        const unsigned far = curcuma_coulomb_simd::eeqFarInvR8(X, Y, Z, alpha, i, j0, out);
        if (far == 0xFFu && (i < j0 || i >= j0 + 8)) return;
        for (int l = 0; l < 8; ++l) {
            const int j = j0 + l;
            if (j == i) { out[l] = diag_i; continue; }
            if (!((far >> l) & 1u)) out[l] = phase2ElementFromR(phase2Distance(X, Y, Z, i, j), alpha[i] + alpha[j], cutoff_sq, farfield);
        }
        return;
    }
#endif
    for (int l = 0; l < 8; ++l) {
        const int j = j0 + l;
        out[l] = (j == i) ? diag_i
                          : phase2ElementFromR(phase2Distance(X, Y, Z, i, j), alpha[i] + alpha[j], cutoff_sq, farfield);
    }
}

/**
 * @brief Claude Generated (Dec 2026, C1): one row of the matrix-free FP64 product, same tile structure and lane order as
 * ppcgRowFused (own_i over j >= i0; transposed contribution into t for the nr columns after the diagonal tile).
 * @param i0 first column (= block row start); nd diagonal-tile width; nr remaining columns; xd = x + i0; t = tpart + i0 + nd
 */
C1_NOINLINE double phase2FreeRowFused(int i, int i0, int nd, int nr, const double* X, const double* Y, const double* Z,
                                 const double* alpha, double diag_i, double cutoff_sq, bool farfield,
                                 const double* xd, double xv, double* t)
{
    double acc[8] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    alignas(64) double v[8];
    const int nd8 = nd & ~7;
    for (int j = 0; j < nd8; j += 8) {
        phase2Elements8(i, i0 + j, X, Y, Z, alpha, diag_i, cutoff_sq, farfield, v);
        for (int l = 0; l < 8; ++l) acc[l] = std::fma(v[l], xd[j + l], acc[l]);
    }
    const double* xr = xd + nd;
    const int c0 = i0 + nd;
    const int nr8 = nr & ~7;
    for (int j = 0; j < nr8; j += 8) {
        phase2Elements8(i, c0 + j, X, Y, Z, alpha, diag_i, cutoff_sq, farfield, v);
        for (int l = 0; l < 8; ++l) {
            acc[l] = std::fma(v[l], xr[j + l], acc[l]);
            t[j + l] = std::fma(v[l], xv, t[j + l]);
        }
    }
    double s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (int j = nd8; j < nd; ++j) {
        const int c = i0 + j;
        const double a = (c == i) ? diag_i
                                  : phase2ElementFromR(phase2Distance(X, Y, Z, i, c), alpha[i] + alpha[c], cutoff_sq, farfield);
        s = std::fma(a, xd[j], s);
    }
    for (int j = nr8; j < nr; ++j) {
        const int c = c0 + j;
        const double a = phase2ElementFromR(phase2Distance(X, Y, Z, i, c), alpha[i] + alpha[c], cutoff_sq, farfield);
        s = std::fma(a, xr[j], s);
        t[j] = std::fma(a, xv, t[j]);
    }
    return s;
}

/// Claude Generated (Dec 2026, C1): store one float without reading its cache line first (MOVNTI, 32 bit).
inline void stream_store_float(float* p, float v)
{
#if defined(__x86_64__) && defined(__SSE2__)
    int bits;
    std::memcpy(&bits, &v, sizeof bits);
    _mm_stream_si32(reinterpret_cast<int*>(p), bits);
#else
    *p = v;
#endif
}

// ---------------------------------------------------------------------------------------------------
// Claude Generated (Dec 2026, lever H6): tiled quadratic forms of the Phase-2 plausibility test.
// The full-row pass in calculateFinalCharges (lambda quad_worker) is compiled by GCC -O3 -march=native
// as: per row, the first 32*floor(N/32) columns as a vectorised in-order reduction (each product
// rounded on its own, then added: no FMA), the remaining columns with FMA (vector remainder and scalar
// tail); the row sum s += q_i * (...) with FMA (checked in the disassembly of release/, Dec 2026).
// The kernel below reproduces exactly these roundings with contraction switched off and explicit
// std::fma, so both passes give the same two doubles. Another compiler or other flags may compile the
// full-row pass differently; the two passes then still agree to rounding, and the numbers only feed the
// ratio test (> 5) and the dump_charges file, never the charges, energy or gradient.
// ---------------------------------------------------------------------------------------------------
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif

/// One column segment [js, je) of one row: lanes r (lane = j mod 4, js a multiple of 4) get A_ij q_j;
/// with TRANS the rows j get A_ij q_i in their lane t[j]. FUSED_* selects std::fma or a rounded product.
template <bool FUSED_ROW, bool TRANS, bool FUSED_T>
inline void quadSegment(const double* row, int js, int je, const double* q1, const double* q2,
                        double* r1, double* r2, double* t1, double* t2, double qi1, double qi2)
{
    auto body = [&](int j, int k) {
        const double a = row[j];
        if constexpr (FUSED_ROW) { r1[k] = std::fma(a, q1[j], r1[k]); r2[k] = std::fma(a, q2[j], r2[k]); }
        else                     { r1[k] += a * q1[j];                r2[k] += a * q2[j]; }
        if constexpr (TRANS) {
            if constexpr (FUSED_T) { t1[j] = std::fma(a, qi1, t1[j]); t2[j] = std::fma(a, qi2, t2[j]); }
            else                   { t1[j] += a * qi1;                t2[j] += a * qi2; }
        }
    };
    int j = js;
#if defined(__x86_64__) && defined(__AVX2__) && defined(__FMA__)
    // Same operations, four lanes per instruction (lane k of the vector at j = column j + k, j mod 4 = k).
    // Contraction is off in this block, so _mm256_add_pd(_, _mm256_mul_pd()) keeps the rounded product.
    if (j + 4 <= je) {
        __m256d v1 = _mm256_loadu_pd(r1), v2 = _mm256_loadu_pd(r2);
        const __m256d b1 = _mm256_set1_pd(qi1), b2 = _mm256_set1_pd(qi2);
        for (; j + 4 <= je; j += 4) {
            const __m256d a = _mm256_loadu_pd(row + j);
            if constexpr (FUSED_ROW) {
                v1 = _mm256_fmadd_pd(a, _mm256_loadu_pd(q1 + j), v1);
                v2 = _mm256_fmadd_pd(a, _mm256_loadu_pd(q2 + j), v2);
            } else {
                v1 = _mm256_add_pd(v1, _mm256_mul_pd(a, _mm256_loadu_pd(q1 + j)));
                v2 = _mm256_add_pd(v2, _mm256_mul_pd(a, _mm256_loadu_pd(q2 + j)));
            }
            if constexpr (TRANS) {
                if constexpr (FUSED_T) {
                    _mm256_storeu_pd(t1 + j, _mm256_fmadd_pd(a, b1, _mm256_loadu_pd(t1 + j)));
                    _mm256_storeu_pd(t2 + j, _mm256_fmadd_pd(a, b2, _mm256_loadu_pd(t2 + j)));
                } else {
                    _mm256_storeu_pd(t1 + j, _mm256_add_pd(_mm256_loadu_pd(t1 + j), _mm256_mul_pd(a, b1)));
                    _mm256_storeu_pd(t2 + j, _mm256_add_pd(_mm256_loadu_pd(t2 + j), _mm256_mul_pd(a, b2)));
                }
            }
        }
        _mm256_storeu_pd(r1, v1);
        _mm256_storeu_pd(r2, v2);
    }
#else
    for (; j + 4 <= je; j += 4)
        for (int k = 0; k < 4; ++k) body(j + k, k);
#endif
    for (int k = 0; j < je; ++j, ++k) body(j, k);
}

/**
 * @brief Tile (a, b), a <= b, of the tiled quadratic forms (see quadFormsSymmetricTiled).
 *
 * Rows i of block a get columns j of block b; for a < b the rows j of block b also get columns i
 * (A_ji = A_ij). Columns >= j_unf are accumulated with FMA, below it with rounded products.
 * L: lane state, L[k*np + i] lane k of q1 for row i, L[(4+k)*np + i] lane k of q2.
 */
void quadTile(const double* const* rows, int natoms, int j_unf, int tile, const double* q1, const double* q2,
              double* L, size_t np, int a, int b)
{
    const int i0 = a * tile, i1 = std::min(natoms, i0 + tile);
    const int j0 = b * tile, j1 = std::min(natoms, j0 + tile);
    const int js = std::min(std::max(j_unf, j0), j1);   // columns [j0, js) rounded products, [js, j1) FMA
    for (int i = i0; i < i1; ++i) {
        const double* row = rows[i];
        double r1[4], r2[4];
        for (int k = 0; k < 4; ++k) { r1[k] = L[k * np + i]; r2[k] = L[(4 + k) * np + i]; }
        if (a == b) {
            quadSegment<false, false, false>(row, j0, js, q1, q2, r1, r2, nullptr, nullptr, 0.0, 0.0);
            quadSegment<true, false, false>(row, js, j1, q1, q2, r1, r2, nullptr, nullptr, 0.0, 0.0);
        } else {
            double* t1 = L + static_cast<size_t>(i & 3) * np;          // lane of column i in the rows j
            double* t2 = L + static_cast<size_t>(4 + (i & 3)) * np;
            const double qi1 = q1[i], qi2 = q2[i];
            if (i >= j_unf) {   // column i lies in the FMA part of the rows j (then so does every j > i)
                quadSegment<true, true, true>(row, j0, j1, q1, q2, r1, r2, t1, t2, qi1, qi2);
            } else {
                quadSegment<false, true, false>(row, j0, js, q1, q2, r1, r2, t1, t2, qi1, qi2);
                quadSegment<true, true, false>(row, js, j1, q1, q2, r1, r2, t1, t2, qi1, qi2);
            }
        }
        for (int k = 0; k < 4; ++k) { L[k * np + i] = r1[k]; L[(4 + k) * np + i] = r2[k]; }
    }
}

/// Row sums of the lane state as the full-row pass: s = fma(q_i, (l0+l1)+(l2+l3), s) over rows in blocks
/// of 64, then the blocks in order.
void quadRowSums(const double* L, size_t np, int natoms, const double* q1, const double* q2,
                 double& quad_p1, double& quad_p2)
{
    constexpr int kRowBlock = 64;
    quad_p1 = 0.0;
    quad_p2 = 0.0;
    for (int b0 = 0; b0 < natoms; b0 += kRowBlock) {
        const int b1 = std::min(natoms, b0 + kRowBlock);
        double s1 = 0.0, s2 = 0.0;
        for (int i = b0; i < b1; ++i) {
            s1 = std::fma(q1[i], (L[i] + L[np + i]) + (L[2 * np + i] + L[3 * np + i]), s1);
            s2 = std::fma(q2[i], (L[4 * np + i] + L[5 * np + i]) + (L[6 * np + i] + L[7 * np + i]), s2);
        }
        quad_p1 += s1;
        quad_p2 += s2;
    }
}

#if defined(__clang__)
#pragma clang fp contract(on)
#elif defined(__GNUC__)
#pragma GCC pop_options
#endif

/**
 * @brief Both quadratic forms q1^T A q1 and q2^T A q2 of the Phase-2 plausibility test, read from the
 *        upper triangle of tiles of a bitwise symmetric A only (half the memory traffic of a full-row pass).
 *
 * Claude Generated (Dec 2026, lever H6). Same two doubles as the full-row pass in calculateFinalCharges
 * (GCC build, see the block comment above quadSegment): that pass sums, per row i, A_ij q_j over j
 * ascending into four lanes (lane = j mod 4), combines them as (l0+l1)+(l2+l3), multiplies by q_i and
 * sums rows in order in blocks of 64, then the blocks in order. Here the lanes of every row are kept in a
 * state array (8 x N doubles) and fed tile by tile: tile (a,b), a <= b, adds A_ij q_j to the lanes of
 * row i (column block b) and, for a < b, A_ij q_i = A_ji q_i to the lanes of row j (column block a).
 * Every row receives its column blocks in ascending order when the tiles are taken by anti-diagonals
 * s = a + b: consecutive column blocks of a row lie on consecutive anti-diagonals, and two tiles of one
 * anti-diagonal never touch the same row. The tile size is a multiple of 32, so lanes and the FMA split
 * column are the same as in the full-row pass. Requires A_ij == A_ji bitwise (the tiled matrix build
 * writes both triangles from one value). Valid for natoms >= 32 (the caller uses it from 1024 atoms).
 */
template <typename Pool>
void quadFormsSymmetricTiled(const double* const* rows, int natoms, int kTile, const double* q1, const double* q2,
                             Pool* pool, int num_threads, double& quad_p1, double& quad_p2)
{
    // kTile: multiple of 32, so lane (j mod 4) and FMA split (32*floor(N/32)) do not depend on it. rows[i][j] must
    // be readable for j >= (i / kTile) * kTile (full matrix: 128; packed upper block rows: their block, 64).
    const int nb = (natoms + kTile - 1) / kTile;
    const int j_unf = 32 * (natoms / 32);
    const size_t np = static_cast<size_t>(natoms);
    std::vector<double> lanes(8 * np, 0.0);
    double* const L = lanes.data();
    auto do_tile = [&](int a, int b) { quadTile(rows, natoms, j_unf, kTile, q1, q2, L, np, a, b); };

    const int ndiag = 2 * nb - 1;
    const int T = (pool && num_threads > 1 && nb > 1) ? std::min(num_threads, nb) : 1;
    if (T <= 1) {
        for (int s = 0; s < ndiag; ++s)
            for (int a = std::max(0, s - nb + 1); a <= s / 2; ++a) do_tile(a, s - a);
    } else {
        // Tiles in one global list, anti-diagonal by anti-diagonal; a thread takes the next tile by an
        // atomic counter and waits until both of its rows have received every lower j-block
        // (done[blk] = number of j-blocks delivered to row block blk). Those tiles lie earlier in the
        // list and were taken by threads that never wait on a later tile, so the scheme cannot deadlock,
        // however many pool tasks actually start (no barrier).
        std::vector<std::pair<int, int>> tiles;
        tiles.reserve(static_cast<size_t>(nb) * (nb + 1) / 2);
        for (int s = 0; s < ndiag; ++s)
            for (int a = std::max(0, s - nb + 1); a <= s / 2; ++a) tiles.emplace_back(a, s - a);
        std::vector<std::atomic<int>> done(nb);
        for (auto& d : done) d.store(0, std::memory_order_relaxed);
        std::atomic<size_t> next(0);
        auto worker = [&](int, int) {
            for (size_t t = next.fetch_add(1); t < tiles.size(); t = next.fetch_add(1)) {
                const int a = tiles[t].first, b = tiles[t].second;
                while (done[a].load(std::memory_order_acquire) != b) std::this_thread::yield();
                if (a != b)
                    while (done[b].load(std::memory_order_acquire) != a) std::this_thread::yield();
                do_tile(a, b);
                if (a != b) done[b].store(a + 1, std::memory_order_release);
                done[a].store(b + 1, std::memory_order_release);
            }
        };
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(worker, t, T));
        worker(0, T);
        for (auto& f : futures) f.get();
    }

    quadRowSums(L, np, natoms, q1, q2, quad_p1, quad_p2);
}

#ifdef USE_BLAS
extern "C" {
    void dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void dpotrs_(const char* uplo, const int* n, const int* nrhs, const double* a,
                 const int* lda, double* b, const int* ldb, int* info);
    // Bunch-Kaufman LDL^T for symmetric-INDEFINITE A_nn (fallback when the SPD Cholesky
    // fails; physical GFN-FF A_nn is SPD so this is rarely reached). Claude Generated (Jun 2026).
    void dsytrf_(const char* uplo, const int* n, double* a, const int* lda, int* ipiv,
                 double* work, const int* lwork, int* info);
    void dsytrs_(const char* uplo, const int* n, const int* nrhs, const double* a,
                 const int* lda, const int* ipiv, double* b, const int* ldb, int* info);
    // Level-3 variant of dsytrs (converts the factor with dsyconv and back, so A is modified
    // temporarily; LAPACK >= 3.3). Claude Generated (Oct 2026).
    void dsytrs2_(const char* uplo, const int* n, const int* nrhs, double* a,
                  const int* lda, const int* ipiv, double* b, const int* ldb, double* work, int* info);
}
#endif
// Claude Generated (Nov 2026): the sytrf solver (dsytrf + dsytrs, as xtb and pprcht/gfnff) needs LAPACK. An MKL build
// (USE_MKL, USE_BLAS off) links MKL's LAPACK as well, so it declares just these two routines and runs the solver;
// the rest of this file keeps its USE_BLAS gating, so the numerical paths of every other solver in an MKL build stay
// as they were (Eigen LLT, not dpotrf).
#if defined(USE_MKL) && !defined(USE_BLAS)
extern "C" {
    void dsytrf_(const char* uplo, const int* n, double* a, const int* lda, int* ipiv,
                 double* work, const int* lwork, int* info);
    void dsytrs_(const char* uplo, const int* n, const int* nrhs, const double* a,
                 const int* lda, const int* ipiv, double* b, const int* ldb, int* info);
}
#endif
#if defined(USE_BLAS) || defined(USE_MKL)
#define CURCUMA_EEQ_SYTRF_LAPACK 1
#endif
using ColMatrix = Eigen::MatrixXd;  // column-major (LAPACK layout)

/// Cholesky-factorize SPD A (column-major) in place → lower factor. true on success.
inline bool eeqCholeskyFactorize(ColMatrix& A)
{
#ifdef USE_BLAS
    const char uplo = 'L';
    int n = static_cast<int>(A.rows()), lda = n, info = 0;
    dpotrf_(&uplo, &n, A.data(), &lda, &info);
    return info == 0;
#else
    Eigen::LLT<ColMatrix> llt(A);
    if (llt.info() != Eigen::Success) return false;
    A = llt.matrixL();   // store L in the lower triangle (fallback path)
    return true;
#endif
}

/// Solve A·X = B in place (B column-major, overwritten with X) using the factor
/// produced by eeqCholeskyFactorize().
inline void eeqCholeskySolve(const ColMatrix& Afac, ColMatrix& B)
{
#ifdef USE_BLAS
    const char uplo = 'L';
    int n = static_cast<int>(Afac.rows()), nrhs = static_cast<int>(B.cols()),
        lda = n, ldb = n, info = 0;
    dpotrs_(&uplo, &n, &nrhs, Afac.data(), &lda, B.data(), &ldb, &info);
#else
    B = Afac.triangularView<Eigen::Lower>().solve(B);
    B = Afac.triangularView<Eigen::Lower>().adjoint().solve(B);
#endif
}

/// Vector RHS overload (single column).
inline void eeqCholeskySolve(const ColMatrix& Afac, Eigen::VectorXd& b)
{
#ifdef USE_BLAS
    const char uplo = 'L';
    int n = static_cast<int>(Afac.rows()), nrhs = 1, lda = n, ldb = n, info = 0;
    dpotrs_(&uplo, &n, &nrhs, Afac.data(), &lda, b.data(), &ldb, &info);
#else
    b = Afac.triangularView<Eigen::Lower>().solve(b);
    b = Afac.triangularView<Eigen::Lower>().adjoint().solve(b);
#endif
}

#ifdef USE_BLAS
/// Bunch-Kaufman LDL^T factorize symmetric-INDEFINITE A (column-major) in place; ipiv (size n)
/// receives the pivots. true on success. Claude Generated (Jun 2026).
inline bool eeqLDLTFactorize(ColMatrix& A, std::vector<int>& ipiv)
{
    const char uplo = 'L';
    int n = static_cast<int>(A.rows()), lda = n, info = 0;
    ipiv.assign(n, 0);
    double wkopt = 0.0; int lwork = -1;
    dsytrf_(&uplo, &n, A.data(), &lda, ipiv.data(), &wkopt, &lwork, &info);  // workspace query
    if (info != 0) return false;
    lwork = std::max(1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    dsytrf_(&uplo, &n, A.data(), &lda, ipiv.data(), work.data(), &lwork, &info);
    return info == 0;
}

/// Solve A·X = B in place using the LDL^T factor from eeqLDLTFactorize().
/// Oct 2026: dsytrs2 (level 3) instead of dsytrs (level 2) - polymer_2x, 1503 right-hand sides:
/// 3.9 -> 2.1 s; the solution changes at the 1e-13 level (different operation order). Afac is
/// restored by dsytrs2 before it returns.
inline void eeqLDLTSolve(ColMatrix& Afac, const std::vector<int>& ipiv, ColMatrix& B)
{
    const char uplo = 'L';
    int n = static_cast<int>(Afac.rows()), nrhs = static_cast<int>(B.cols()),
        lda = n, ldb = n, info = 0;
    std::vector<double> work(std::max(1, n));
    dsytrs2_(&uplo, &n, &nrhs, Afac.data(), &lda, ipiv.data(), B.data(), &ldb, work.data(), &info);
}

/// Vector RHS overload.
inline void eeqLDLTSolve(const ColMatrix& Afac, const std::vector<int>& ipiv, Eigen::VectorXd& b)
{
    const char uplo = 'L';
    int n = static_cast<int>(Afac.rows()), nrhs = 1, lda = n, ldb = n, info = 0;
    dsytrs_(&uplo, &n, &nrhs, Afac.data(), &lda, ipiv.data(), b.data(), &ldb, &info);
}
#endif  // USE_BLAS

/// solve_method sytrf: the linear solve of the Fortran reference. Claude Generated (Nov 2026),
/// AI-generated, machine-tested on the CPU (see docs/EEQ_SOLVER_CONTROL.md, section sytrf).
///
/// Both EEQ phases of the reference build the dense augmented matrix of order m = N + nfrag,
///     [ A   C^T ] [ q      ]   [ x_atoms ]      A(i,i) = gam_i + sqrt(2/pi)/sqrt(alpha_i),
///     [ C   0   ] [ lambda ] = [ Q_frag  ],     A(i,j) = erf(gamma_ij r_ij)/r_ij (both triangles),
/// C(f,i) = 1 for the atoms of fragment f, and solve it with LAPACK dsytrf + dsytrs, uplo 'U',
/// one right-hand side, FP64 (xtb gfnff_ini2.f90 goedeckera: mctc_sytrf/mctc_sytrs; gfnff_eg.f90
/// goed_gfnff; pprcht gfnff_ini2.f90 and gfnff_engrad.F90: dsytrf_wrap/sytrs_wrap; the wrappers
/// default to uplo 'u' and query the workspace with lwork = -1). This does the same on the matrix
/// and right-hand side curcuma's Phase 1 / Phase 2 assemble (`A`, `x` of dispatchSolve). The
/// single-precision branch of the reference (xtb accuracy > 1, asymptote call) is not reproduced.
/// Returns the first natoms entries of [q; lambda]; empty on dsytrf/dsytrs info != 0 or without
/// LAPACK (neither USE_BLAS nor USE_MKL), the caller then falls back to the augmented LU.
inline Vector solveAugmentedSytrfUpper(const Matrix& A, const Vector& x, int natoms)
{
#ifdef CURCUMA_EEQ_SYTRF_LAPACK
    // curcuma's Matrix is row-major; the copy into a column-major buffer keeps A(i,j), so dsytrf
    // reads the same upper triangle (i <= j) the Fortran column-major array holds.
    ColMatrix Af = A;
    const char uplo = 'U';
    int m = static_cast<int>(Af.rows()), lda = std::max(1, m), info = 0;
    std::vector<int> ipiv(std::max(1, m), 0);
    double wkopt = 0.0;
    int lwork = -1;
    dsytrf_(&uplo, &m, Af.data(), &lda, ipiv.data(), &wkopt, &lwork, &info);   // workspace query
    if (info != 0) return Vector();
    lwork = std::max(1, static_cast<int>(std::lround(wkopt)));                 // nint(test(1)) in the reference
    std::vector<double> work(lwork);
    dsytrf_(&uplo, &m, Af.data(), &lda, ipiv.data(), work.data(), &lwork, &info);
    if (info != 0) return Vector();
    Eigen::VectorXd b = x;
    if (!EEQSolver::hostSytrsUpper(m, Af.data(), ipiv.data(), b.data())) return Vector();
    return b.head(natoms);
#else
    (void)A; (void)x; (void)natoms;
    return Vector();
#endif
}

/// Schur complement S = C·Z2 exploiting that the constraint matrix C is a per-fragment
/// membership matrix (one nonzero per atom column). S(f,g) = Σ_i C(f,i)·Z2(i,g) reduces
/// to a per-fragment row accumulation: O(N·nfrag) instead of the dense product's
/// O(nfrag²·N). For many-fragment systems (mixture: 6200 atoms / 1400 fragments) the dense
/// C·Z2 (~1.2e13 flops, ~2.4 s serial) was the dominant EEQ-solve cost; this makes it
/// negligible. Mirrors the GPU path (k_eeq_reduce_fragment_sums). Claude Generated (Jun 2026).
// Oct 2026: C as a view (EEQSolver::MatrixCRef) - callers pass the constraint block of the
// augmented matrix, which a const Matrix& parameter silently copied (nfrag x N, 88 MB on polymer_2x).
inline Matrix schurComplementCZ(const EEQSolver::MatrixCRef& C, const Matrix& Z2, int natoms, int nfrag)
{
    Matrix S = Matrix::Zero(nfrag, nfrag);
    for (int f = 0; f < nfrag; ++f) {
        for (int i = 0; i < natoms; ++i) {
            const double c = C(f, i);
            if (c != 0.0) S.row(f).noalias() += c * Z2.row(i);
        }
    }
    return S;
}

/// Symmetric-indefinite Schur solve of the constrained EEQ system: factor the N×N A_nn block
/// with LDL^T (Bunch-Kaufman, USE_BLAS) or a PartialPivLU (no BLAS) — both handle an indefinite
/// A_nn, unlike the SPD Cholesky — then apply the per-fragment charge constraint via the
/// nfrag×nfrag Schur complement (identical structure to solveWithSchurCholesky). Empty on
/// failure. Used as the LLT-failure fallback and via -eeq_solver.solve_method ldlt.
/// Claude Generated (Jun 2026).
inline Vector solveSchurLDLT(const EEQSolver::MatrixCRef& A_nn, const Vector& rhs_atoms,
                             const EEQSolver::MatrixCRef& C, const Vector& rhs_constraints,
                             int natoms, int nfrag)
{
    Vector z1;
    Matrix Z2;
#ifdef USE_BLAS
    ColMatrix Afac = A_nn;                 // row-major → column-major (symmetric: same values)
    std::vector<int> ipiv;
    if (!eeqLDLTFactorize(Afac, ipiv)) return Vector();
    z1 = rhs_atoms;
    eeqLDLTSolve(Afac, ipiv, z1);          // z1 = A_nn^{-1}·b
    ColMatrix Z2cm = C.transpose();        // N×nfrag RHS
    eeqLDLTSolve(Afac, ipiv, Z2cm);        // Z2 = A_nn^{-1}·C^T
    Z2 = Z2cm;
#else
    Eigen::PartialPivLU<ColMatrix> lu((ColMatrix(A_nn)));
    z1 = lu.solve(Eigen::VectorXd(rhs_atoms));
    Z2 = lu.solve(ColMatrix(C.transpose()));
#endif
    Matrix S = schurComplementCZ(C, Z2, natoms, nfrag);
    Vector schur_rhs = C * z1 - rhs_constraints;
    Vector lambda;
    if (nfrag == 1)
        lambda = Vector::Constant(1, schur_rhs(0) / S(0, 0));
    else
        lambda = S.partialPivLu().solve(schur_rhs);
    Vector q = z1 - Z2 * lambda;
    if (!q.allFinite()) return Vector();
    return q;
}
}  // namespace

// ===== Element Group Classification (XTB Compatible) =====
// Based on XTB param%group classification in gfnff_ini2.f90
// Claude Generated - December 2025 (Phase 2: Complete Element-Specific Hybridization)

/**
 * @brief Get XTB element group for hybridization rules
 *
 * Maps atomic number to XTB group classification used in gfnff_ini2.f90
 *
 * @param Z Atomic number
 * @return XTB group number:
 *         1 = H, 2 = Alkali/Alkaline Earth, 3 = Boron, 4 = Carbon,
 *         5 = Nitrogen, 6 = Oxygen, 7 = Halogens, 8 = Noble gases
 *         -3 = Early TMs (Sc-La), -7 = Late TMs, 0 = Unknown
 */
static inline int getElementGroup(int Z) {
    // Main group elements
    if (Z == 1) return 1;        // H
    if (Z == 2 || (Z >= 3 && Z <= 4)) return 2;  // He, Li, Be
    if (Z == 5) return 3;        // B
    if (Z == 6) return 4;        // C
    if (Z == 7) return 5;        // N
    if (Z == 8) return 6;        // O

    // Halogens: F, Cl, Br, I, At
    if (Z == 9 || (Z >= 17 && Z <= 35) || (Z >= 53 && Z <= 85)) return 7;

    // Noble gases: Ne, Ar, Kr, Xe, Rn
    if ((Z >= 10 && Z <= 18) || (Z >= 36 && Z <= 54) || (Z >= 86)) return 8;

    // Transition metals
    if (Z >= 21 && Z <= 30) return -3; // Sc-La (early TMs)
    if ((Z >= 22 && Z <= 28) || (Z >= 39 && Z <= 46) || (Z >= 72 && Z <= 78)) return -7; // Late TMs

    return 0; // Default/unknown
}

/**
 * @brief Check if element is a transition metal
 *
 * @param Z Atomic number
 * @return true if transition metal, false otherwise
 */
static inline bool isTransitionMetal(int Z) {
    int group = getElementGroup(Z);
    return (group == -3 || group == -7);
}

/**
 * @brief Check if element is a metal (transition or main group)
 *
 * @param Z Atomic number
 * @return true if metal, false otherwise
 */
static inline bool isMetal(int Z) {
    // Transition metals
    if (isTransitionMetal(Z)) return true;

    // Main group metals (alkali, alkaline earth, some post-transition)
    if (Z >= 3 && Z <= 4) return true;  // Li, Be
    if (Z >= 11 && Z <= 13) return true; // Na, Mg, Al
    if (Z >= 19 && Z <= 20) return true; // K, Ca
    if (Z >= 37 && Z <= 38) return true; // Rb, Sr
    if (Z >= 55 && Z <= 56) return true; // Cs, Ba
    if (Z >= 87 && Z <= 88) return true; // Fr, Ra

    // Post-transition metals
    if (Z == 31 || Z == 49 || Z == 50 || Z == 81 || Z == 82 || Z == 83 || Z == 113 || Z == 114 || Z == 115 || Z == 116) return true;

    return false;
}

/**
 * @brief Count hydrogen neighbors for transition metal coordination
 *
 * @param atom_index Index of central atom
 * @param neighbor_lists Neighbor list from topology
 * @param atoms Atomic numbers
 * @return Number of hydrogen neighbors
 */
static inline int countHydrogenNeighbors(int atom_index,
                                         const std::vector<std::vector<int>>& neighbor_lists,
                                         const std::vector<int>& atoms) {
    if (atom_index < 0 || atom_index >= neighbor_lists.size()) return 0;

    int count = 0;
    for (int neighbor : neighbor_lists[atom_index]) {
        if (neighbor < atoms.size() && atoms[neighbor] == 1) { // Hydrogen
            count++;
        }
    }
    return count;
}

/**
 * @brief Calculate bond angle in radians (A-B-C)
 *
 * Computes the angle at atom B between atoms A-B-C
 * Matches XTB's bangl() subroutine from gfnff_ini2.f90
 *
 * @param geometry_bohr Geometry matrix (natoms x 3) in Bohr
 * @param atom_a Index of first atom
 * @param atom_b Index of central atom (vertex)
 * @param atom_c Index of third atom
 * @return Bond angle in radians (0 to π)
 *
 * Claude Generated - December 2025 (Phase 3: Geometry-Dependent Hybridization)
 */
static inline double calculateBondAngle(const Matrix& geometry_bohr,
                                        int atom_a, int atom_b, int atom_c) {
    if (atom_a < 0 || atom_b < 0 || atom_c < 0) return 0.0;
    if (atom_a >= geometry_bohr.rows() || atom_b >= geometry_bohr.rows() || atom_c >= geometry_bohr.rows()) return 0.0;

    // Vectors B->A and B->C
    Eigen::Vector3d vec_ba = geometry_bohr.row(atom_a) - geometry_bohr.row(atom_b);
    Eigen::Vector3d vec_bc = geometry_bohr.row(atom_c) - geometry_bohr.row(atom_b);

    // Normalize vectors
    double len_ba = vec_ba.norm();
    double len_bc = vec_bc.norm();

    if (len_ba < 1e-10 || len_bc < 1e-10) return 0.0; // Degenerate case

    vec_ba /= len_ba;
    vec_bc /= len_bc;

    // Dot product
    double cos_angle = vec_ba.dot(vec_bc);

    // Clamp to valid range [-1, 1] to avoid numerical issues
    if (cos_angle > 1.0) cos_angle = 1.0;
    if (cos_angle < -1.0) cos_angle = -1.0;

    return curcuma_acos(cos_angle);
}

/**
 * @brief Count metal neighbors for an atom
 *
 * @param atom_index Index of central atom
 * @param neighbor_lists Neighbor list from topology
 * @param atoms Atomic numbers
 * @return Number of metal neighbors
 *
 * Claude Generated - December 2025 (Phase 3: Topology-Aware Hybridization)
 */
static inline int countMetalNeighbors(int atom_index,
                                      const std::vector<std::vector<int>>& neighbor_lists,
                                      const std::vector<int>& atoms) {
    if (atom_index < 0 || atom_index >= neighbor_lists.size()) return 0;

    int count = 0;
    for (int neighbor : neighbor_lists[atom_index]) {
        if (neighbor < atoms.size() && isMetal(atoms[neighbor])) {
            count++;
        }
    }
    return count;
}

/**
 * @brief Find nearest non-metal neighbor's coordination number
 *
 * Matches XTB's nn_nearest_noM() subroutine used for M-O-X conjugation detection
 *
 * @param atom_index Index of central atom
 * @param neighbor_lists Neighbor list from topology
 * @param atoms Atomic numbers
 * @return Coordination number of nearest non-metal neighbor (0 if none found)
 *
 * Claude Generated - December 2025 (Phase 3: Metal-Oxygen Conjugation)
 */
static inline int findNearestNonMetalCN(int atom_index,
                                        const std::vector<std::vector<int>>& neighbor_lists,
                                        const std::vector<int>& atoms) {
    if (atom_index < 0 || atom_index >= neighbor_lists.size()) return 0;

    // Find first non-metal neighbor and return its CN
    for (int neighbor : neighbor_lists[atom_index]) {
        if (neighbor < atoms.size() && !isMetal(atoms[neighbor])) {
            // Return CN of this neighbor
            if (neighbor < neighbor_lists.size()) {
                return neighbor_lists[neighbor].size();
            }
        }
    }
    return 0; // No non-metal neighbors found
}

// ===== Hybridization Detection with Element-Specific Rules =====
// Enhanced version with XTB-compatible element-specific logic
// Claude Generated - December 2025 (Phase 2: Complete Element-Specific Hybridization)

/**
 * @brief Detect hybridization using element-specific XTB rules
 *
 * Implements comprehensive hybridization detection based on XTB gfnff_ini2.f90:217-332
 * Supports element-specific rules for main group elements and transition metals.
 *
 * @param Z Atomic number
 * @param cn Coordination number
 * @param atoms Full atom list (for neighbor analysis)
 * @param topology Topology information (for special cases)
 * @param atom_index Index of current atom in atoms list
 * @param geometry_bohr Optional geometry matrix for bond angle calculations
 * @param charges Optional atomic charges for special cases (CO detection, carbene)
 * @return Hybridization state (1=sp, 2=sp2, 3=sp3, etc.)
 *
 * Claude Generated - December 2025 (Phase 3: Complete XTB Compatibility)
 */
static inline int detectElementSpecificHybridization(int Z, double cn,
                                                    const std::vector<int>& atoms,
                                                    const std::optional<EEQSolver::TopologyInput>& topology,
                                                    int atom_index,
                                                    const Matrix* geometry_bohr = nullptr,
                                                    const Vector* charges = nullptr) {
    int group = getElementGroup(Z);
    int int_cn = static_cast<int>(std::round(cn));

    // ===== Group 1: Hydrogen (H) =====
    // Reference: gfnff_ini2.f90:218-222
    // CRITICAL FIX (January 25, 2026): Normal hydrogen (CN=1) has hyb=0 (unknown), NOT sp3!
    // This prevents generation of spurious extra torsions for H-C-X-Y quartets
    if (group == 1) { // H
        if (int_cn == 2) return 1; // sp (bridging H)
        if (int_cn > 2) return 3; // sp3 (M+ tetrahedral coordination)
        if (int_cn > 4) return 0; // M+ HC (metal hydride coordination)
        return 0; // Default: hyb=0 (unknown) - matches XTB default at line 207
    }

    // ===== Group 2: Alkali/Alkaline Earth =====
    // Reference: gfnff_ini2.f90:224-228
    // CRITICAL FIX (January 25, 2026): Same as hydrogen - default is hyb=0
    if (group == 2) { // Li, Be, etc.
        if (int_cn == 2) return 1; // sp (bridging metal)
        if (int_cn > 2) return 3; // sp3 (M+ tetrahedral coordination)
        if (int_cn > 4) return 0; // Special case
        return 0; // Default: hyb=0 (unknown) - matches XTB default
    }

    // ===== Group 3: Boron (B) =====
    if (group == 3) { // B
        // XTB gfnff_ini2.f90:232 - hypervalent heavy boron (Si, Ge, Sn with nbdiff==0)
        if (int_cn > 4 && Z > 10 && topology.has_value() && atom_index >= 0) {
            // Check nbdiff==0: all neighbors have same CN (no CN difference)
            int num_metal_neighbors = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);
            if (num_metal_neighbors == 0) { // nbdiff==0 approximation
                return 5; // sp3d (hypervalent)
            }
        }
        if (int_cn > 4) return 3; // sp3
        if (int_cn == 4) return 3; // sp3
        if (int_cn == 3) return 2; // sp2
        if (int_cn == 2) return 1; // sp
        return 3; // Default sp3
    }

    // ===== Group 4: Carbon (C) =====
    if (group == 4) { // C
        // XTB gfnff_ini2.f90:240 - hypervalent heavy carbon (Si, Ge, Sn with nbdiff==0)
        if (int_cn > 4 && Z > 10 && topology.has_value() && atom_index >= 0) {
            int num_metal_neighbors = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);
            if (num_metal_neighbors == 0) { // nbdiff==0 approximation
                return 5; // sp3d (hypervalent)
            }
        }
        if (int_cn >= 4) return 3; // sp3
        if (int_cn == 3) return 2; // sp2

        // XTB gfnff_ini2.f90:242-254 - Geometry-dependent CN=2 carbon
        if (int_cn == 2) {
            int hyb = 1; // Default sp (linear triple bond)

            // Geometry-dependent: bond angle check
            if (topology.has_value() && atom_index >= 0 && geometry_bohr != nullptr &&
                atom_index < topology->neighbor_lists.size() &&
                topology->neighbor_lists[atom_index].size() == 2) {

                int neighbor1 = topology->neighbor_lists[atom_index][0];
                int neighbor2 = topology->neighbor_lists[atom_index][1];

                // Calculate angle: neighbor1 - atom_index - neighbor2
                double angle_rad = calculateBondAngle(*geometry_bohr, neighbor1, atom_index, neighbor2);
                double angle_deg = angle_rad * 180.0 / M_PI;

                // XTB: if angle < 150°, then sp2 (bent carbene)
                if (angle_deg < 150.0) {
                    hyb = 2; // sp2 (carbene or bent configuration)
                    // Note: XTB sets itag(i)=1 for Hueckel and HB routines (not implemented here)
                } else {
                    hyb = 1; // sp (linear triple bond)
                }
            }

            // XTB gfnff_ini2.f90:250-253 - Charge-based override
            // If charge < -0.4, force sp2 (even if linear)
            if (charges != nullptr && atom_index >= 0 && atom_index < charges->size()) {
                if ((*charges)(atom_index) < -0.4) {
                    hyb = 2; // sp2
                    // Note: XTB sets itag(i)=0 (not implemented here)
                }
            }

            return hyb;
        }

        if (int_cn == 1) return 1; // sp (CO, nitriles)
        return 3; // Default sp3
    }

    // ===== Group 5: Nitrogen (N) =====
    if (group == 5) { // N
        // XTB gfnff_ini2.f90:260 - hypervalent heavy nitrogen
        if (int_cn > 4 && Z > 10 && topology.has_value() && atom_index >= 0) {
            int num_metal_neighbors = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);
            if (num_metal_neighbors == 0) { // nbdiff==0 approximation
                return 5; // sp3d (hypervalent)
            }
        }
        if (int_cn >= 4) return 3; // sp3

        // XTB gfnff_ini2.f90:262-279 - Complex CN=3 nitrogen topology checks
        if (int_cn == 3 && Z == 7) { // Only for nitrogen (not heavier pnictogens)
            int hyb = 3; // Default sp3 (ammonia-like)

            if (topology.has_value() && atom_index >= 0 &&
                atom_index < topology->neighbor_lists.size() &&
                topology->neighbor_lists[atom_index].size() == 3) {

                int kk = 0; // Count O neighbors with CN=1 (NO2 detection)
                int ll = 0; // Count B neighbors with CN=4 (B-N detection)
                int nn = 0; // Count S neighbors with CN=4 (N-SO2 detection)

                // Iterate over 3 neighbors
                for (int j = 0; j < 3; ++j) {
                    int neighbor = topology->neighbor_lists[atom_index][j];
                    if (neighbor >= atoms.size()) continue;

                    int neighbor_Z = atoms[neighbor];
                    int neighbor_CN = (neighbor < topology->neighbor_lists.size()) ?
                                     topology->neighbor_lists[neighbor].size() : 0;

                    // Check for O with CN=1 (NO2 or R2-N=O)
                    if (neighbor_Z == 8 && neighbor_CN == 1) kk++;

                    // Check for B with CN=4 (B-N, loosely bound N is sp2)
                    if (neighbor_Z == 5 && neighbor_CN == 4) ll++;

                    // Check for S with CN=4 (N-SO2-)
                    if (neighbor_Z == 16 && neighbor_CN == 4) nn++;
                }

                // XTB logic for special cases
                if (nn == 1 && ll == 0 && kk == 0) hyb = 3; // N-SO2: sp3
                if (ll == 1 && nn == 0) hyb = 2; // B-N: sp2
                if (kk >= 1) {
                    hyb = 2; // NO2: sp2
                    // Note: XTB sets itag(i)=1 for Hueckel (not implemented here)
                }

                // Check if coordinated to metal (nbmdiff > 0)
                int num_metal = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);
                if (num_metal > 0 && nn == 0) {
                    hyb = 2; // Pyridine coordinated to metal: sp2
                }

                // Geometry-dependent aromatic nitrogen detection (Claude Generated Jan 2026)
                // For CN=3 nitrogen not caught by special cases above, check planarity
                // Planar nitrogen (sum of angles ≈ 360°) → sp2 (aromatic)
                // Tetrahedral nitrogen (sum of angles < 350°) → sp3 (aliphatic)
                if (hyb == 3 && geometry_bohr != nullptr) {
                    const auto& neighbors = topology->neighbor_lists[atom_index];
                    if (neighbors.size() == 3) {
                        // Calculate all three N-X-Y bond angles
                        double angle_sum = 0.0;

                        // Angle 1: neighbor0 - N - neighbor1
                        double angle1 = calculateBondAngle(*geometry_bohr,
                                                          neighbors[0], atom_index, neighbors[1]);
                        angle_sum += angle1;

                        // Angle 2: neighbor1 - N - neighbor2
                        double angle2 = calculateBondAngle(*geometry_bohr,
                                                          neighbors[1], atom_index, neighbors[2]);
                        angle_sum += angle2;

                        // Angle 3: neighbor2 - N - neighbor0
                        double angle3 = calculateBondAngle(*geometry_bohr,
                                                          neighbors[2], atom_index, neighbors[0]);
                        angle_sum += angle3;

                        // Convert to degrees and check planarity
                        double angle_sum_deg = angle_sum * 180.0 / M_PI;

                        // DEBUG: Log angle sum for first few nitrogen atoms
                        if (atom_index < 5) {
                            CurcumaLogger::info(fmt::format("  N atom {}: angle_sum = {:.2f}" SYM_DEG " (neighbors: {}, {}, {})",
                                              atom_index, angle_sum_deg,
                                              neighbors[0], neighbors[1], neighbors[2]));
                        }

                        // Planar nitrogen: sum ≈ 360° (allowing ±5° tolerance for ring strain)
                        // Tetrahedral nitrogen: sum ≈ 328° (3 × 109.5°)
                        if (angle_sum_deg > 355.0) {
                            hyb = 2; // sp2 (aromatic/planar)
                            if (atom_index < 5) {
                                CurcumaLogger::info(fmt::format("    -> sp2 (aromatic/planar)"));
                            }
                        } else {
                            if (atom_index < 5) {
                                CurcumaLogger::info(fmt::format("    -> sp3 (tetrahedral)"));
                            }
                        }
                    }
                }
            }

            return hyb;
        }

        // XTB gfnff_ini2.f90:280-294 - Complex CN=2 nitrogen topology checks
        if (int_cn == 2) {
            int hyb = 2; // Default sp2

            if (topology.has_value() && atom_index >= 0 &&
                atom_index < topology->neighbor_lists.size() &&
                topology->neighbor_lists[atom_index].size() == 2) {

                int neighbor1 = topology->neighbor_lists[atom_index][0];
                int neighbor2 = topology->neighbor_lists[atom_index][1];

                if (neighbor1 < atoms.size() && neighbor2 < atoms.size()) {
                    int Z1 = atoms[neighbor1];
                    int Z2 = atoms[neighbor2];
                    int CN1 = (neighbor1 < topology->neighbor_lists.size()) ?
                             topology->neighbor_lists[neighbor1].size() : 0;
                    int CN2 = (neighbor2 < topology->neighbor_lists.size()) ?
                             topology->neighbor_lists[neighbor2].size() : 0;

                    // Check for R-N=C (nitrile)
                    if ((CN1 == 1 && Z1 == 6) || (CN2 == 1 && Z2 == 6)) {
                        hyb = 1; // sp (nitrile)
                    }

                    // Check for R-N=N (diazomethane)
                    if ((CN1 == 1 && Z1 == 7) || (CN2 == 1 && Z2 == 7)) {
                        hyb = 1; // sp (diazomethane)
                    }

                    // Check for M-NC-R (metal nitrile complex)
                    if (isMetal(Z1) || isMetal(Z2)) {
                        hyb = 1; // sp (metal-coordinated nitrile)
                    }

                    // Check for N=N=N (azide)
                    if (Z1 == 7 && Z2 == 7 && CN1 <= 2 && CN2 <= 2) {
                        hyb = 1; // sp (azide)
                    }
                }

                // Geometry-dependent: bond angle check (lintr = 170° in XTB)
                if (geometry_bohr != nullptr) {
                    double angle_rad = calculateBondAngle(*geometry_bohr, neighbor1, atom_index, neighbor2);
                    double angle_deg = angle_rad * 180.0 / M_PI;

                    if (angle_deg > 170.0) {
                        hyb = 1; // sp (linear configuration)
                    }
                }
            }

            return hyb;
        }

        if (int_cn == 1) return 1; // sp
        return 3; // Default sp3
    }

    // ===== Group 6: Oxygen (O) =====
    if (group == 6) { // O
        // XTB gfnff_ini2.f90:300 - hypervalent heavy oxygen (S, Se, Te with nbdiff==0)
        if (int_cn > 3 && Z > 10 && topology.has_value() && atom_index >= 0) {
            int num_metal_neighbors = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);
            if (num_metal_neighbors == 0) { // nbdiff==0 approximation
                return 5; // sp3d (hypervalent)
            }
        }

        if (int_cn >= 3) return 3; // sp3

        // XTB gfnff_ini2.f90:302-306 - Metal neighbor detection for CN=2
        if (int_cn == 2) {
            int hyb = 3; // Default sp3 (ether, water, alcohols) - CRITICAL FIX

            // Check for metal neighbors (M-O-X conjugation)
            if (topology.has_value() && atom_index >= 0) {
                int num_metal = countMetalNeighbors(atom_index, topology->neighbor_lists, atoms);

                if (num_metal > 0) { // nbmdiff > 0
                    // Find nearest non-metal neighbor's CN
                    int nearest_CN = findNearestNonMetalCN(atom_index, topology->neighbor_lists, atoms);

                    if (nearest_CN == 3) {
                        hyb = 2; // sp2 (M-O-X conjugated)
                    } else if (nearest_CN == 4) {
                        hyb = 3; // sp3 (M-O-X non-conjugated)
                    }
                }
            }

            return hyb;
        }

        // Fortran gfnff_ini2.f90:307-310 - CN=1 oxygen hybridization
        // Default sp2, but sp if sole neighbor also has CN=1 (covers CO, OH radical, etc.)
        if (int_cn == 1) {
            int hyb = 2; // Default sp2

            if (topology.has_value() && atom_index >= 0 &&
                atom_index < static_cast<int>(topology->neighbor_lists.size()) &&
                topology->neighbor_lists[atom_index].size() == 1) {

                int neighbor = topology->neighbor_lists[atom_index][0];
                int neighbor_CN = (neighbor < static_cast<int>(topology->neighbor_lists.size())) ?
                                 static_cast<int>(topology->neighbor_lists[neighbor].size()) : 0;

                // Fortran: if (nb20i==1 .and. nbdiff==0) then if (topo%nb(20,topo%nb(1,i))==1) hyb=1
                // No element check - any neighbor with CN=1 triggers sp
                if (neighbor_CN == 1) {
                    hyb = 1; // sp (CO, OH radical, etc.)
                }
            }

            return hyb;
        }

        return 3; // Default sp3
    }

    // ===== Group 7: Halogens (F, Cl, Br, I) =====
    // Fortran gfnff_ini2.f90:313-316: CN=2 → sp, CN>2+heavy → sp3d, else unknown
    if (group == 7) { // Halogens
        if (int_cn == 2) return 1; // sp
        if (int_cn > 2 && Z > 10) return 5; // sp3d (heavy halogens)
        return 0; // Default: unknown (CN=1 halogens like HCl)
    }

    // ===== Group 8: Noble Gases =====
    if (group == 8) { // Noble gases
        if (int_cn > 0 && Z > 2) return 5; // sp3d2 (heavy noble gases)
        return 0; // Default (no hybridization)
    }

    // ===== Transition Metals (Groups ≤ 0) =====
    if (group <= 0) { // TMs
        int effective_cn = int_cn;

        // Don't count hydrogen for TM coordination
        if (topology.has_value() && atom_index >= 0) {
            int nh = countHydrogenNeighbors(atom_index, topology->neighbor_lists, atoms);
            if (nh > 0 && nh != effective_cn) {
                effective_cn -= nh;
            }
        }

        if (effective_cn <= 2) {
            if (group == -7) return 2; // sp2 (late TMs)
            return 1; // sp (early TMs)
        }
        if (effective_cn == 3) return 2; // sp2
        if (effective_cn == 4) {
            if (group > -7) return 3; // sp3 tetrahedral (early TMs)
            return 3; // sp3 square planar (late TMs)
        }
        if (effective_cn == 5 && group == -3) return 3; // sp3 (Sc-La)

        return 3; // Default sp3
    }

    // ===== Default: CN-based heuristic (backward compatibility) =====
    if (cn < 1.5) return 1; // sp
    if (cn < 2.5) return 2; // sp2
    if (cn < 4.5) return 3; // sp3
    if (cn < 6.5) return 4; // sp3d
    return 5; // sp3d2
}

// ===== Original EEQSolver Implementation =====

// Claude Generated - March 2026
EEQSolveMethod EEQSolver::parseSolveMethod(const std::string& method_str) {
    if (method_str == "auto") return EEQSolveMethod::Auto;
    if (method_str == "lu") return EEQSolveMethod::LU;
    if (method_str == "ldlt") return EEQSolveMethod::LDLT;
    if (method_str == "sytrf") return EEQSolveMethod::Sytrf;   // Claude Generated (Nov 2026)
    if (method_str == "pcg") return EEQSolveMethod::PCG;
    if (method_str == "ppcg" || method_str == "projected_pcg") return EEQSolveMethod::ProjectedPCG;
    // INACTIVE (2026-12-23): operator decision, batched drops the Coulomb coupling between fragments and gives wrong
    // energies (0.024 Eh for 197 atoms). Switch: none; the code behind EEQSolveMethod::Batched is unreachable (TODO.md, 7).
    if (method_str == "batched")
        throw std::invalid_argument("EEQ solver 'batched' is disabled: it drops the Coulomb coupling between fragments and gives "
                                    "wrong energies; use auto, cholesky or ppcg");
    // "cholesky" (canonical) and "schur_cholesky" (legacy) both map to SchurCholesky
    if (method_str == "cholesky" || method_str == "schur_cholesky")
        return EEQSolveMethod::SchurCholesky;
    // Oct 2026: no silent fallback - a typo must not change what a measurement runs.
    throw std::invalid_argument(fmt::format("unknown EEQ solver '{}' (-eeq_solver.solve_method); valid: {}",
                                            method_str, validMethodNames()));
}

void EEQSolver::reportSolverLine(const std::string& line) {
    static std::mutex mtx;
    static std::string last;
    std::lock_guard<std::mutex> lock(mtx);
    if (line == last)
        return;
    last = line;
    CurcumaLogger::result(line);
}

const char* EEQSolver::methodName(EEQSolveMethod m) {
    switch (m) {
    case EEQSolveMethod::Auto: return "auto";
    case EEQSolveMethod::SchurCholesky: return "cholesky";
    case EEQSolveMethod::ProjectedPCG: return "ppcg";
    case EEQSolveMethod::PCG: return "pcg";
    case EEQSolveMethod::LU: return "lu";
    case EEQSolveMethod::LDLT: return "ldlt";
    case EEQSolveMethod::Sytrf: return "sytrf";
    case EEQSolveMethod::Batched: return "batched";
    }
    return "?";
}

std::string EEQSolver::validMethodNames() {
    return "auto, cholesky, ppcg, pcg, lu, ldlt, sytrf, batched (aliases: schur_cholesky, projected_pcg)";
}

// Claude Generated (Nov 2026): host half of the ROCm sytrf path (rocSOLVER has dsytrf, no dsytrs) and
// the solve step of the CPU sytrf. See eeq_solver.h.
bool EEQSolver::hostSytrsUpper(int n, const double* factor, const int* ipiv, double* rhs)
{
#ifdef CURCUMA_EEQ_SYTRF_LAPACK
    if (n < 1 || !factor || !ipiv || !rhs) return false;
    const char uplo = 'U';
    int nn = n, nrhs = 1, lda = n, ldb = n, info = 0;
    dsytrs_(&uplo, &nn, &nrhs, factor, &lda, ipiv, rhs, &ldb, &info);
    return info == 0;
#else
    (void)n; (void)factor; (void)ipiv; (void)rhs;
    return false;
#endif
}

double EEQSolver::estimateBatchedError(const Vector& residual,
                                      const std::vector<std::vector<int>>& fragment_atoms,
                                      const std::function<double(int, int)>& A_elem) {
    double dE = 0.0;
    Matrix Aug;
    Vector rhs;
    for (const auto& ids : fragment_atoms) {
        const int nf = static_cast<int>(ids.size());
        if (nf == 0) continue;
        Aug.resize(nf + 1, nf + 1);
        rhs.resize(nf + 1);
        for (int i = 0; i < nf; ++i) {
            for (int j = 0; j < nf; ++j) Aug(i, j) = A_elem(ids[i], ids[j]);
            Aug(i, nf) = Aug(nf, i) = 1.0;
            rhs(i) = residual(ids[i]);
        }
        Aug(nf, nf) = 0.0;
        rhs(nf) = 0.0;
        const Vector d = Eigen::PartialPivLU<Matrix>(Aug).solve(rhs);
        dE += 0.5 * rhs.head(nf).dot(d.head(nf));
    }
    return dE;
}

bool EEQSolver::gpuSupports(EEQSolveMethod m, const std::string& backend) {
    // Vulkan: GFN-FF runs on the CPU there (gpu_plugin_entry_vulkan.cpp), so the CPU solves every name.
    if (backend == "vulkan")
        return true;
    // Claude Generated (Nov 2026): sytrf (augmented reference solve) exists in both plugins: CUDA
    // cusolverDnDsytrf + Xsytrs on the device (compiled with nvcc, never run by its author), ROCm rocsolver_dsytrf
    // on the device + LAPACK dsytrs on the host (hostSytrsUpper).
    // SYCL (Dec 2026): the CUDA device code without Bunch-Kaufman (oneMKL has no sytrs on the device).
    if (backend == "sycl")
        return m != EEQSolveMethod::Sytrf && m != EEQSolveMethod::LDLT && m != EEQSolveMethod::Batched;
    if (m == EEQSolveMethod::Sytrf)
        return backend == "cuda" || backend == "rocm";
    // ROCm: no device pcg/batched/lu/ldlt path (has_device_schur=false); the dense Cholesky route and,
    // since Oct 2026 (Claude Generated), the projected PCG with the diagonal Jacobi exist.
    if (backend == "rocm")
        return m == EEQSolveMethod::Auto || m == EEQSolveMethod::SchurCholesky
            || m == EEQSolveMethod::ProjectedPCG;
    if (m == EEQSolveMethod::LU || m == EEQSolveMethod::LDLT)
        return backend == "cuda";   // Oct 2026: augmented LU (getrf) and LDL^T (sytrf) exist only in the CUDA plugin
    return m == EEQSolveMethod::Auto || m == EEQSolveMethod::SchurCholesky || m == EEQSolveMethod::ProjectedPCG
        || m == EEQSolveMethod::PCG;
}

std::string EEQSolver::gpuMethodNames(const std::string& backend) {
    std::string out;
    for (EEQSolveMethod m : { EEQSolveMethod::Auto, EEQSolveMethod::SchurCholesky, EEQSolveMethod::ProjectedPCG,
                              EEQSolveMethod::PCG, EEQSolveMethod::LU, EEQSolveMethod::LDLT, EEQSolveMethod::Sytrf }) {
        if (!gpuSupports(m, backend)) continue;
        if (!out.empty()) out += ", ";
        out += methodName(m);
    }
    return out;
}

EEQSolveMethod EEQSolver::resolveMethod(EEQSolveMethod requested, int natoms, int nfrag,
                                        int min_atoms, int min_nfrag) {
    if (requested != EEQSolveMethod::Auto)
        return requested;                               // explicit choice: never overridden
    const bool ppcg = min_nfrag > 0 && nfrag >= min_nfrag && natoms >= min_atoms;
    return ppcg ? EEQSolveMethod::ProjectedPCG : EEQSolveMethod::SchurCholesky;
}

EEQSolver::EEQSolver(const ConfigManager& config)
    : m_config(config)
{
    // Extract parameters from ConfigManager with defaults from PARAM definitions
    m_max_iterations = m_config.get<int>("max_iterations", 50);
    m_convergence_threshold = m_config.get<double>("convergence_threshold", 1e-6);
    m_verbosity = m_config.get<int>("verbosity", 0);
    m_calculate_cn = m_config.get<bool>("calculate_cn", true);
    m_allow_unconverged = m_config.get<bool>("allow_unconverged_charges", false);
    m_skip_phase2 = m_config.get<bool>("skip_phase2", false);
    m_solve_method = parseSolveMethod(m_config.get<std::string>("solve_method", "auto"));
    // Read the Int PARAMs through double: CLI values arrive as JSON numbers (0.0), which a
    // strict get<int>() rejects in favour of the default.
    m_ppcg_min_nfrag = static_cast<int>(m_config.get<double>("eeq_ppcg_min_nfrag", 1.0));
    m_ppcg_min_atoms = static_cast<int>(m_config.get<double>("eeq_ppcg_min_atoms", 500.0));
    m_ppcg_tol       = m_config.get<double>("eeq_ppcg_tol", 1e-12);
    m_ppcg_max_iter  = static_cast<int>(m_config.get<double>("eeq_ppcg_max_iter", 500.0));
    m_batched_max_error = m_config.get<double>("eeq_batched_max_error_eh", 1e-6);
    {   // Claude Generated (Oct 2026): local-inverse preconditioner of the projected PCG
        const std::string pc = m_config.get<std::string>("eeq_ppcg_precond", "localinv");
        if (pc == "localinv") m_ppcg_localinv = true;
        else if (pc != "diag")
            throw std::invalid_argument(fmt::format("eeq_ppcg_precond '{}' unknown (valid: diag, localinv)", pc));
        m_localinv_radius  = m_config.get<double>("eeq_localinv_radius_bohr", 8.0);
        m_localinv_ext     = std::max(m_config.get<double>("eeq_localinv_ext_bohr", 10.0), m_localinv_radius);
        m_localinv_rebuild = m_config.get<double>("eeq_localinv_rebuild_bohr", 1.0);
        m_localinv_clamp   = m_config.get<bool>("eeq_localinv_clamp", true);   // Claude Generated (Dec 2026)
    }
    // Claude Generated (Dec 2026, C1): FP32 storage of the Phase-2 projected-PCG matrix (opt-in, changes results).
    // Variant and round parameters are measurement switches in the environment (as on CUDA, docs/GFNFF_CPU_EEQ_FP32_2026-12-15.md).
    m_eeq_fp32 = m_config.get<bool>("eeq_fp32", false);
    if (m_eeq_fp32) {
        if (const char* e = curcuma::gfnff::devopt("dev_eeq_fp32_variant")) {
            const int v = std::atoi(e);
            if (v >= 1 && v <= 4) m_fp32_variant = v;   // 4: every CG product matrix-free in FP64 (measurement)
        }
        if (const char* e = curcuma::gfnff::devopt("dev_eeq_fp32_rho")) {
            const double r = std::atof(e);
            if (r >= 0.0 && r < 1.0) m_fp32_rho = r;
        }
        if (const char* e = curcuma::gfnff::devopt("dev_eeq_fp32_maxfree")) m_fp32_max_free = std::max(0, std::atoi(e));
    }
    // Claude Generated (Dec 2026, C2-2): matrix-free FP64 Phase-2 projected PCG (opt-in); wins over eeq_fp32.
    m_eeq_matrix_free = m_config.get<bool>("eeq_matrix_free", false);
    if (m_eeq_matrix_free && m_eeq_fp32 && m_config.get<int>("verbosity", 0) >= 1)
        CurcumaLogger::info("EEQ: eeq_matrix_free and eeq_fp32 both set; eeq_matrix_free wins (no FP32 matrix is stored)");
    if (m_config.get<int>("verbosity", 0) >= 2)
        CurcumaLogger::info(fmt::format("EEQ solver config: solve_method={}, ppcg auto at nfrag>={} & N>={}, tol={:.0e}, max_iter={}",
            m_config.get<std::string>("solve_method", "auto"), m_ppcg_min_nfrag, m_ppcg_min_atoms, m_ppcg_tol, m_ppcg_max_iter));
    m_farfield_shortcut    = m_config.get<bool>("farfield_shortcut", true);
    // Claude Generated (Nov 2026): -gfnff.dgam_pi_membership, docs/GFNFF_ORDER_DEPENDENCE.md
    m_dgam_pi_membership   = m_config.get<bool>("dgam_pi_membership", false);
    m_refactor_eps         = m_config.get<double>("eeq_refactor_eps_bohr", 0.0);
    m_refactor_force_every = m_config.get<int>("eeq_refactor_force_every", 0);
    m_refine_iters         = m_config.get<int>("eeq_refine_iters", 1);
    m_matrix_rebuild_eps   = m_config.get<double>("eeq_matrix_rebuild_eps_bohr", 0.0);
    m_eeq_extrapolation    = m_config.get<std::string>("eeq_extrapolation", "none");
    m_eeq_extrap_order     = m_config.get<int>("eeq_extrapolation_order", 3);
    if (m_eeq_extrapolation != "none" && m_eeq_extrapolation != "aspc" && m_eeq_extrapolation != "gauss")
        throw std::runtime_error("EEQ: eeq_extrapolation must be none, aspc or gauss, not '" + m_eeq_extrapolation + "'");
    m_eeq_extrap_max_step  = m_config.get<double>("eeq_extrapolation_max_step_bohr", 0.5);   // H8 (Dec 2026)
    m_ewald_precond        = m_config.get<std::string>("eeq_ewald_precond", "block");      // P1 (Nov 2026)
    m_ewald_precond_block  = m_config.get<int>("eeq_ewald_precond_block", 32);
    m_ewald_tol            = m_config.get<double>("eeq_ewald_tol", 1e-9);
    m_ewald_extrapolation  = m_config.get<std::string>("eeq_ewald_extrapolation", "aspc");
    m_ewald_extrap_order   = static_cast<int>(m_config.get<double>("eeq_ewald_extrapolation_order", 1.0));
    if (m_ewald_extrapolation != "none" && m_ewald_extrapolation != "aspc" && m_ewald_extrapolation != "gauss")
        throw std::runtime_error("EEQ: eeq_ewald_extrapolation must be none, aspc or gauss, not '" + m_ewald_extrapolation + "'");
    if (m_ewald_precond != "block" && m_ewald_precond != "jacobi")
        throw std::runtime_error("EEQ: eeq_ewald_precond must be 'block' or 'jacobi', not '" + m_ewald_precond + "'");

    // Initialize EEQ caching system

    if (m_verbosity >= 2) {
        CurcumaLogger::info("EEQSolver initialized with parameters:");
        CurcumaLogger::param("max_iterations", std::to_string(m_max_iterations));
        CurcumaLogger::param("convergence_threshold", fmt::format("{:.2e}", m_convergence_threshold));
        CurcumaLogger::param("verbosity", std::to_string(m_verbosity));
        CurcumaLogger::param("calculate_cn", m_calculate_cn ? "true" : "false");
        CurcumaLogger::param("allow_unconverged_charges", m_allow_unconverged ? "true" : "false");
        CurcumaLogger::param("solve_method", m_config.get<std::string>("solve_method", "auto"));
    }
}

// Claude Generated (March 2026): Fallback charges for graceful degradation
Vector EEQSolver::generateFallbackCharges(int natoms, int total_charge, const std::string& context) const
{
    // F-Q4 (Claude Generated): flag the degradation so callers (GFN-FF) can refuse to
    // return an energy/gradient built on these placeholder charges instead of silently
    // propagating a wrong charge set into the Coulomb term.
    m_last_solve_failed = true;
    CurcumaLogger::warn(fmt::format("EEQ solver failed ({}): using uniform fallback charges q_i = {:.4f}",
                                    context, static_cast<double>(total_charge) / natoms));
    return Vector::Constant(natoms, static_cast<double>(total_charge) / natoms);
}

// ===== Main API =====

/**
 * @brief Calculate EEQ charges using Fortran-compatible two-phase algorithm
 *
 * ARCHITECTURE (matches XTB gfnff_ini.f90 + gfnff_engrad.F90):
 *
 * PHASE 1: Topology Charges (goedeckera equivalent)
 * ------------------------------------------------------
 * - Uses integer neighbor count (nb) from topology
 * - chieeq = -chi + dxi + cnf*sqrt(nb)  [WITH CNF!]
 * - Base parameters: gam (no dgam), alpha (no charge correction)
 * - Result: topo%qa (topology charges for parameter generation)
 * - Fortran ref: gfnff_ini.f90:411, gfnff_ini2.f90:1140-1321
 *
 * PHASE 2: Parameter Preparation + Final Charges
 * ------------------------------------------------------
 * - Uses Phase 1 charges (topo%qa) to calculate dgam, dalpha corrections
 * - Overwrites chieeq WITHOUT CNF: chieeq = -chi + dxi  [NO CNF!]
 * - Applies corrections to matrix: gam+dgam, (alpha+ff*qa)^2
 * - Solve uses chieeq WITHOUT CNF in RHS (use_cnf_term=false)
 * - Fortran ref: gfnff_ini.f90:715 (chieeq overwrite), gfnff_ini.f90:693-726 (dgam)
 *
 * Note: Fortran has separate Phase 3 (goed_gfnff in gfnff_engrad.F90) which
 * adds CNF term with fractional CN during energy calculation. Curcuma's Phase 2
 * combines parameter preparation with implicit final solve.
 *
 * CRITICAL BUG FIX (Jan 4, 2026):
 * - Phase 2 was incorrectly using use_cnf_term=true (line 788)
 * - Changed to use_cnf_term=false to match Fortran line 715
 * - Error reduced from 1.55e-02 e RMS to <1e-5 e (expected)
 *
 * @param atoms         Atomic numbers
 * @param geometry_bohr Geometry in Bohr
 * @param cn            Coordination numbers (fractional, erf-counted)
 * @param total_charge  Total molecular charge
 * @param topology      Optional topology information (neighbor lists, bonds)
 * @return              EEQ charges (nlist%q equivalent)
 */
Vector EEQSolver::calculateCharges(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector* cn_hint,
    const std::vector<int>* hyb_hint,
    const std::optional<TopologyInput>& topology)
{
    const int natoms = atoms.size();

    if (natoms == 0) {
        CurcumaLogger::error("EEQSolver::calculateCharges: No atoms provided");
        return Vector::Zero(0);
    }

    if (geometry_bohr.rows() != natoms || geometry_bohr.cols() != 3) {
        CurcumaLogger::error(fmt::format("EEQSolver::calculateCharges: Invalid geometry dimensions {}x{} (expected {}x3)",
                                         geometry_bohr.rows(), geometry_bohr.cols(), natoms));
        return Vector::Zero(natoms);
    }

    // Step 1: Calculate or use provided coordination numbers
    Vector cn;
    if (cn_hint != nullptr && cn_hint->size() == natoms) {
        cn = *cn_hint;
        if (m_verbosity >= 3) {
            CurcumaLogger::info("EEQSolver: Using provided coordination numbers");
        }
    } else if (m_calculate_cn) {
        cn = calculateCoordinationNumbers(atoms, geometry_bohr);
        if (m_verbosity >= 3) {
            CurcumaLogger::info("EEQSolver: Calculated coordination numbers");
        }
    } else {
        CurcumaLogger::error("EEQSolver::calculateCharges: CN required but calculate_cn=false and no hint provided");
        return Vector::Zero(natoms);
    }

    // Step 2: Detect or use provided hybridization
    std::vector<int> hybridization;
    if (hyb_hint != nullptr && hyb_hint->size() == natoms) {
        hybridization = *hyb_hint;
        if (m_verbosity >= 3) {
            CurcumaLogger::info("EEQSolver: Using provided hybridization states");
        }
    } else {
        hybridization = detectHybridization(atoms, geometry_bohr, cn);
        if (m_verbosity >= 3) {
            CurcumaLogger::info("EEQSolver: Detected hybridization states");
        }
    }

    // ===== CRITICAL REFACTORING (Jan 4, 2026): Single-Solve with Iterative Refinement =====
    // Reference: XTB does ONE goedeckera() solve with corrected parameters (dgam, alpha)
    // not TWO separate solves. This matches gfnff_ini.f90:696-707 exactly.
    //
    // Instead of:
    //   Phase 1: Solve with base params → qa
    //   Phase 2: Solve with corrected params (gam+dgam, alpha(qa))
    //
    // New approach: ITERATIVE refinement in SINGLE solve
    //   Iteration 0: dgam(qa=0), alpha(qa=0) → Solve → new qa
    //   Iteration 1: dgam(qa_new), alpha(qa_new) → Solve → final qa
    //
    // This allows dgam/alpha corrections to have FULL impact on solution matrix,
    // not just as a perturbation after Phase 1.

    // ===== NEW STRATEGY (Jan 4, 2026): Hybrid Two-Phase + Iterative Refinement =====
    // Problem with pure iteration from qa=0: dgam=0 in first iteration, so weak correction
    // Solution: Do Phase 1 first (base params), then iterate with dgam corrections

    Vector current_charges;
    Vector topology_charges; // To be populated in Phase 1

    // PHASE 1: Initial solve for topology charges (qa)
    {
        // CRITICAL FIX (Phase 1 Charge Synchronization - January 26, 2026):
        // Reference: XTB gfnff_ini.f90:589 (call goedeckera) and 411 (topo%chieeq)
        // Phase 1 (topological solve) MUST include dxi electronegativity corrections
        // to provide a precise enough starting point (qa) for the GFN-FF parameters.
        // Even small errors in qa propagate to ALL bonded energy terms.

        Vector dxi = calculateDxi(atoms, geometry_bohr, cn, topology);
        Vector dgam_base = Vector::Zero(natoms);  // NO dgam corrections in Phase 1

        // Use buildCorrectedEEQMatrix with EXPLICIT Topological distance mode
        Matrix A_phase1 = buildCorrectedEEQMatrix(atoms, geometry_bohr, cn, Vector::Zero(natoms),
                                                   dxi, dgam_base, hybridization, topology,
                                                   EEQDistanceMode::Topological);
        current_charges = solveEEQ(A_phase1, atoms, cn, dxi, total_charge, topology, true, true);  // Phase 1: use integer nb
        topology_charges = current_charges;  // Store for Phase 2 use

        if (m_verbosity >= 1) {
            CurcumaLogger::info("EEQSolver: Phase 1 base solve complete");
        }
    }

    // Claude Generated (April 2026): skip_phase2 option — bypass Phase 2 entirely
    if (m_skip_phase2) {
        if (m_verbosity >= 1) {
            CurcumaLogger::warn("EEQSolver: skip_phase2=true - bypassing Phase 2 refinement, using Phase 1 topology charges");
        }
        return topology_charges;
    }

    // Claude Generated (Jun 2026): a previously-implausible Phase-2 result no longer
    // permanently freezes the charges. We always re-attempt Phase-2 so a single transient
    // bad geometry (a close contact during a hot MD or aggressive opt step) does not demote
    // the run to fixed Phase-1 charges forever — the force field stays polarizing. A bad
    // individual step still falls back to Phase-1 via the per-step plausibility guard, and
    // m_phase2_historically_implausible is reset on the next plausible solve.
    // See docs/GFNFF_POLARIZATION_AUDIT.md.

    // Initialize cache with Phase 1 charges if not yet set.
    // Without this, m_last_successful_charges starts empty (size 0), so Tier 1/2
    // fallbacks below would skip it and go straight to topology_charges. With this
    // initialization, the cache holds Phase 1 charges on the first call, then is
    // overwritten with Phase 2 charges after a successful solve.
    if (m_last_successful_charges.size() != natoms) {
        m_last_successful_charges = topology_charges;
    }

    // PHASE 2: Final energy charges with ALL corrections (matching Fortran reference)
    // Reference: XTB gfnff_ini.f90:693-707 - ONE solve with dxi, dgam, and alpha corrections
    // Restored (Jan 17, 2026): Activate corrections to match GFN-FF Fortran reference
    {
        // RESTORED (Jan 17, 2026): Phase 2 uses ALL corrections (matching Fortran gfnff_ini.f90:713-726)
        // Reference: external/gfnff/src/gfnff_ini.f90:713-726
        //
        // topo%chieeq(i) = -param%chi(at(i))+dxi(i)     // chi correction
        // topo%gameeq(i) = param%gam(at(i))+dgam(i)     // hardness correction
        // topo%alpeeq(i) = (param%alp(at(i))+ff*qa(i))**2  // charge-dependent alpha
        Vector dxi = calculateDxi(atoms, geometry_bohr, cn, topology);

        // Claude Generated (January 17, 2026): Detect pi-system and amide nitrogens for dgam refinements
        std::vector<bool> is_pi_atom = detectPiSystem(atoms, hybridization, topology);
        std::vector<bool> is_amide = detectAmideNitrogens(atoms, hybridization, is_pi_atom, topology, cn, m_dgam_pi_membership);
        Vector dgam = calculateDgam(atoms, topology_charges, hybridization, is_pi_atom, is_amide, topology);

        // Diagnostic output for comparison with Fortran goed_gfnff debug output
        // Matches format: gfnff_engrad.F90:1581-1594
        if (m_verbosity >= 3) {
            CurcumaLogger::info("=== Phase-2 EEQ Parameters (Curcuma) ===");
            CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>12} {:>12} {:>12} {:>10} {:>10} {:>10}",
                "Atom", "Z", "chieeq", "gameeq", "alpeeq", "CN", "dxi", "dgam"));

            for (int i = 0; i < natoms; ++i) {
                int z_i = atoms[i];
                EEQParameters params_i = getParameters(z_i, cn(i));
                double chi_base = -params_i.chi + dxi(i);
                double gam_corr = params_i.gam + dgam(i);

                // Compute alpeeq using charge-dependent ff (matching gfnff_ini.f90:718-725)
                double alpha_base = (z_i >= 1 && z_i <= 86) ? m_tables->alpha_eeq[z_i - 1] : 0.903430;
                double ff = 0.0;
                if (z_i == 6) ff = 0.09;
                else if (z_i == 7) ff = -0.21;
                else if (z_i >= 1 && z_i <= 86) {
                    int group = periodic_group[z_i - 1];
                    if (group == 6) ff = -0.03;
                    else if (group == 7) ff = 0.50;
                }
                double alpeeq = std::pow(alpha_base + ff * topology_charges(i), 2);

                CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>12.6f} {:>12.6f} {:>12.6f} {:>10.5f} {:>10.6f} {:>10.6f}",
                    i+1, z_i, chi_base, gam_corr, alpeeq, cn(i), dxi(i), dgam(i)));
            }

            // Also print Phase 1 charges (qa) for comparison with Fortran topo%qa
            CurcumaLogger::info("\n=== Phase-1 Topology Charges (qa) ===");
            CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>15}", "Atom", "Z", "qa"));
            for (int i = 0; i < natoms; ++i) {
                CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>15.10f}",
                    i+1, atoms[i], topology_charges(i)));
            }
        }

        // Build matrix WITH corrections (matching Fortran gfnff_ini.f90:693-707)
        // CRITICAL FIX (January 17, 2026): Phase 2 uses GEOMETRIC distances (r(ij) from xyz),
        // NOT topological distances (pair(ij) from Floyd-Warshall)!
        // Reference: Fortran goed_gfnff uses r(ij), while goedeckera uses pair(ij)
        Matrix A = buildCorrectedEEQMatrix(atoms, geometry_bohr, cn, topology_charges,
                                          dxi, dgam, hybridization, topology,
                                          EEQDistanceMode::Geometric);

        // Solve ONCE with corrected parameters (Phase 2: CNF term REQUIRED!)
        // CRITICAL FIX (Jan 26, 2026 - synchronization): use_integer_nb MUST be false for Phase 2
        // to correctly use fractional cn instead of integer nb for energy charges (nlist%q).
        current_charges = solveEEQ(A, atoms, cn, dxi, total_charge, topology, true, false);

        if (current_charges.size() != natoms) {
            if (m_allow_unconverged) {
                CurcumaLogger::warn("EEQSolver::calculateCharges: Phase 2 solve did not converge (allow_unconverged_charges=true), using Phase 1 charges");
            } else {
                CurcumaLogger::error("EEQSolver::calculateCharges: Phase 2 solve failed");
            }
            return topology_charges;  // Return Phase 1 result as fallback
        }

        if (m_verbosity >= 1) {
            CurcumaLogger::success("EEQSolver: Phase 2 single-solve completed with dxi/dgam corrections");
        }

        // Phase 2 charge comparison output (verbosity 3)
        if (m_verbosity >= 3) {
            CurcumaLogger::info("\n=== Phase-2 Final Charges (Curcuma) ===");
            CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>15} {:>15} {:>12}",
                "Atom", "Z", "q_phase2", "q_phase1(qa)", "delta"));
            for (int i = 0; i < natoms; ++i) {
                CurcumaLogger::info(fmt::format("{:>5} {:>4} {:>15.10f} {:>15.10f} {:>12.6f}",
                    i+1, atoms[i], current_charges(i), topology_charges(i),
                    current_charges(i) - topology_charges(i)));
            }
        }
    }

    if (m_verbosity >= 1) {
        CurcumaLogger::success(fmt::format("EEQSolver: Single-solve EEQ completed for {} atoms", natoms));
    }

    // Claude Generated (February 2026): Per-atom charge/CN table at verbosity 2
    if (m_verbosity >= 2 && natoms > 0) {
        CurcumaLogger::info("\nEEQ Atomic Parameters:");
        CurcumaLogger::result(fmt::format("{:>5} {:>4} {:>8} {:>10} {:>12}",
                                          "Atom", "Z", "CN", "Charge", "Hyb"));

        for (int i = 0; i < natoms; ++i) {
            std::string hyb_str = "sp?";
            if (hyb_hint != nullptr && i < hyb_hint->size()) {
                int h = (*hyb_hint)[i];
                if (h == 1) hyb_str = "sp";
                else if (h == 2) hyb_str = "sp2";
                else if (h == 3) hyb_str = "sp3";
                else if (h == 4) hyb_str = "sp3d";
                else if (h == 5) hyb_str = "sp3d2";
            }

            CurcumaLogger::result(fmt::format("{:>5} {:>4} {:>8.3f} {:>+10.5f} {:>12}",
                                              i + 1,
                                              atoms[i],
                                              cn(i),
                                              current_charges(i),
                                              hyb_str));
        }

        // Show total charge
        double total_charge_sum = current_charges.sum();
        CurcumaLogger::param("total_charge", fmt::format("{:+.6f}", total_charge_sum));
    }

    return current_charges;
}

// ===== New Helper Functions for Single-Solve Architecture =====

/**
 * @brief Build EEQ Coulomb matrix with ALL charge-dependent corrections
 * @param current_charges Current charge estimate (used for dgam and charge-dependent alpha)
 * @return Augmented EEQ matrix (natoms+1) × (natoms+1)
 *
 * Matrix structure:
 * - A(i,i) = gam_corrected + sqrt(2/π)/sqrt(alpha_corrected)
 * - A(i,j) = erf(gamma_ij * r) / r  [Coulomb interaction with corrected alpha]
 * - A(natoms, j) = 1.0  [Charge constraint row]
 *
 * Key: Using CURRENT charges for dgam and alpha means corrections have FULL impact,
 * not just perturbation-level effects like in two-phase approach.
 *
 * Claude Generated - January 4, 2026
 */
Matrix EEQSolver::buildCorrectedEEQMatrix(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    const Vector& cn,
    const Vector& current_charges,
    const Vector& dxi,
    const Vector& dgam,
    const std::vector<int>& hybridization,
    const std::optional<TopologyInput>& topology,
    EEQDistanceMode distance_mode)
{
    const int natoms = atoms.size();
    int nfrag = topology.has_value() ? topology->nfrag : 1;
    int m = natoms + nfrag;
    Matrix A = Matrix::Zero(m, m);

    // WP6/G2c Phase C (May 2026): geometric distance cutoff for off-diagonal Coulomb terms.
    // Only active in Geometric mode (Phase 2 / fallback) — topological distances are
    // Floyd-Warshall bond-length sums, where a Bohr cutoff has no clean meaning.
    // Mirrors the gating used in the parallel A-matrix path at line ~3064.
    // WP-S3 (May 2026): honour the post-init override set by GFNFF auto-detection.
    double eeq_dist_cutoff = getEEQDistanceCutoffEffective();
    const double EEQ_CUTOFF_SQ =
        (distance_mode == EEQDistanceMode::Geometric && natoms > GFNFFCutoffs::kEEQCutoffMinAtoms && eeq_dist_cutoff > 0.0)
        ? eeq_dist_cutoff * eeq_dist_cutoff : 0.0;

    // Step 1: Calculate charge-dependent alpha
    Vector alpha_corrected(natoms);
    for (int i = 0; i < natoms; ++i) {
        int z_i = atoms[i];
        double alpha_base = (z_i >= 1 && z_i <= 86) ? m_tables->alpha_eeq[z_i - 1] : 0.903430;

        // Charge-dependent ff factor (from XTB gfnff_ini.f90:699-705)
        double ff = 0.0;
        if (z_i == 6) {  // Carbon
            ff = 0.09;
        } else if (z_i == 7) {  // Nitrogen
            ff = -0.21;
        } else if (z_i >= 1 && z_i <= 86) {
            int group = periodic_group[z_i - 1];
            if (group == 6) {
                ff = -0.03;  // Chalcogens (O, S, Se, Te, Po)
            } else if (group == 7) {
                ff = 0.50;  // Halogens (F, Cl, Br, I, At)
            } else {
                // Metal elements
                int imetal_val = PeriodicTable::getMetalType(z_i);
                // gfnff_ini.f90:234-235: Sn/Pb/Bi with CN <= 4 count as non-metals (imetal, not param%metal)
                if (topology.has_value() && i < static_cast<int>(topology->neighbor_lists.size())
                    && static_cast<int>(topology->neighbor_lists[i].size()) <= 4 && group > 3)
                    imetal_val = 0;
                if (imetal_val == 1) {
                    ff = 0.3;  // Main group metals (Li, Be, Na, Mg, etc.)
                } else if (imetal_val == 2) {
                    ff = -0.1;  // Transition metals
                }
            }
        }

        alpha_corrected(i) = std::pow(alpha_base + ff * current_charges(i), 2);
    }

    // Step 2: Get distances based on explicit mode
    // CRITICAL FIX (January 17, 2026): Fortran uses DIFFERENT distance modes for Phase 1 vs Phase 2:
    // - Phase 1 (goedeckera): Topological distances (Floyd-Warshall bond paths)
    // - Phase 2 (goed_gfnff): Geometric distances (Euclidean xyz)
    // Reference: XTB gfnff_ini.f90 - pair(ij) vs r(ij)
    //
    // NOTE (WP-FF-Packed-Triangular): we considered reading from m_external_srab here,
    // but buildCorrectedEEQMatrix is also reached from gradient / numerical-perturbation
    // paths where geometry_bohr may differ from the geometry that produced
    // m_external_srab. Falling back to local recomputation keeps the function self-
    // contained and bit-stable against caller-side geometry mutations.
    Matrix distances;
    if (distance_mode == EEQDistanceMode::Topological && topology.has_value()) {
        distances = computeTopologicalDistancesSparse(atoms, *topology);

        // DEBUG: Print first few topological distances
        if (m_verbosity >= 3 && natoms >= 2) {
            std::cout << "\n=== TOPOLOGICAL DISTANCES (Bohr) - Phase 1 Mode ===" << std::endl;
            for (int i = 0; i < std::min(3, natoms); ++i) {
                for (int j = 0; j < std::min(6, natoms); ++j) {
                    if (i != j && distances(i,j) < 1e6) {
                        std::cout << fmt::format("d({},{}) = {:.4f}", i, j, distances(i,j)) << " ";
                    }
                }
                std::cout << std::endl;
            }
            std::cout << std::endl;
        }
    } else {
        // Geometric distances from xyz coordinates (Phase 2 mode, or fallback if no topology)
        distances = Matrix::Zero(natoms, natoms);
        for (int i = 0; i < natoms; ++i) {
            for (int j = 0; j < natoms; ++j) {
                if (i != j) {
                    distances(i, j) = (geometry_bohr.row(i) - geometry_bohr.row(j)).norm();
                }
            }
        }

        // DEBUG: Print first few geometric distances
        if (m_verbosity >= 3 && natoms >= 2 && distance_mode == EEQDistanceMode::Geometric) {
            std::cout << "\n=== GEOMETRIC DISTANCES (Bohr) - Phase 2 Mode ===" << std::endl;
            for (int i = 0; i < std::min(3, natoms); ++i) {
                for (int j = 0; j < std::min(6, natoms); ++j) {
                    if (i != j) {
                        std::cout << fmt::format("d({},{}) = {:.4f}", i, j, distances(i,j)) << " ";
                    }
                }
                std::cout << std::endl;
            }
            std::cout << std::endl;
        }
    }

    // Step 3+4: Build Coulomb matrix (off-diagonal + diagonal) with corrected alpha
    // Claude Generated (March 2026): OpenMP parallelization matching Phase 2 pattern
    const double TSQRT2PI = 0.797884560802866;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < natoms; ++i) {
        // Diagonal: gam + dgam + sqrt(2/π)/sqrt(alpha)
        int z_i = atoms[i];
        EEQParameters params_i = getParameters(z_i, cn(i));
        double gam_corrected = params_i.gam + dgam(i);
        A(i, i) = gam_corrected + TSQRT2PI / std::sqrt(alpha_corrected(i));

        // Off-diagonal: erf-damped Coulomb
        for (int j = 0; j < i; ++j) {
            double r = distances(i, j);

            if (r > 1e6) {
                // Unconnected atoms - skip Coulomb term
                A(i, j) = 0.0;
                A(j, i) = 0.0;
            } else if (EEQ_CUTOFF_SQ > 0.0 && r * r > EEQ_CUTOFF_SQ) {
                // WP6/G2c Phase C: long-range geometric truncation
                A(i, j) = 0.0;
                A(j, i) = 0.0;
            } else {
                // J_ij = erf(gamma_ij * r) / r
                // Claude Generated (Oct 2026): exact far field, erf(gamma r) == 1.0 (EEQ_FARFIELD_X2)
                const double a_sum = alpha_corrected(i) + alpha_corrected(j);
                double coulomb;
                if (m_farfield_shortcut && r * r >= EEQ_FARFIELD_X2 * a_sum) {
                    coulomb = 1.0 / r;
                } else {
                    double gamma_ij = 1.0 / std::sqrt(a_sum);
                    double erf_gamma = curcuma_erf(gamma_ij * r);
                    coulomb = erf_gamma / r;
                }

                A(i, j) = coulomb;
                A(j, i) = coulomb;
            }
        }
    }
    // Claude Generated (Nov 2026, coulomb_14_oo_scale): the scaled pairs of the geometric (Phase-2) matrix; the
    // workspace multiplies the same pairs' energy kernel, so the solved charges minimise the evaluated functional.
    if (!m_scaled_pairs.empty() && distance_mode == EEQDistanceMode::Geometric) {
        for (const auto& [i, j] : m_scaled_pairs) {
            if (i < 0 || j < 0 || i >= natoms || j >= natoms || i == j) continue;
            A(i, j) *= m_scaled_pair_factor;
            A(j, i) *= m_scaled_pair_factor;
        }
    }

    // Step 5: Charge constraint row and column
    for (int f = 0; f < nfrag; ++f) {
        int row = natoms + f;
        for (int j = 0; j < natoms; ++j) {
            bool in_fragment = false;
            if (topology.has_value() && j < static_cast<int>(topology->fraglist.size())) {
                in_fragment = (topology->fraglist[j] == f + 1); // 1-indexed
            } else {
                in_fragment = (f == 0); // Default all atoms to first fragment
            }

            if (in_fragment) {
                A(row, j) = 1.0;
                A(j, row) = 1.0;
            }
        }
    }

    return A;
}

// ===== Unified Solver Dispatch =====
// Claude Generated (March 2026): Routes augmented EEQ system to configured solver
// Used by both Phase 1 (calculateTopologyCharges) and Phase 2 (calculateFinalCharges)

/// Claude Generated (Oct 2026): writes the constraint rows/columns of the Phase-2 matrix that
/// calculateFinalCharges left unwritten for the projected PCG (m_deferred_constraint_A): zero
/// bottomRows/rightCols(nfrag), then A(N+f, j) = A(j, N+f) = 1 for every atom j of fragment f -
/// exactly the entries of the eager path. No-op when nothing was deferred.
// Claude Generated (Dec 2026, H5): layout of the packed upper block rows (see PackedUpperBlocks in the header).
// Address congruence with the full (ld-wide) row-major matrix, in doubles modulo 8 (64 bytes):
// full index of (i, j) = i*ld + j; packed = off[I] + (i - i0)*stride[I] + (j - i0). With stride[I] = ld (mod 8)
// and off[I] = i0*(ld + 1) (mod 8) both agree modulo 8 for every element (the data are 64-byte aligned).
void EEQSolver::PackedUpperBlocks::layout(int n_atoms, int ld, bool use_fp32)
{
    const int nb = (n_atoms + block - 1) / block;
    const size_t m8 = 8;
    std::vector<size_t> new_off(nb), new_stride(nb);
    size_t pos = 0;
    for (int I = 0; I < nb; ++I) {
        const size_t i0 = static_cast<size_t>(I) * block;
        const size_t rows_I = std::min<size_t>(block, n_atoms - i0);
        const size_t want_s = static_cast<size_t>(ld) % m8;
        size_t st = static_cast<size_t>(n_atoms) - i0;
        st += (want_s + m8 - st % m8) % m8;                        // stride = ld (mod 8)
        const size_t want_o = (i0 * (static_cast<size_t>(ld) + 1)) % m8;
        pos += (want_o + m8 - pos % m8) % m8;                       // off = i0*(ld+1) (mod 8)
        new_off[I] = pos;
        new_stride[I] = st;
        pos += rows_I * st;
    }
    if (use_fp32) {   // Claude Generated (Dec 2026, C1): same indices, FP32 storage only (-gfnff.eeq_fp32)
        const bool same_f = fp32 && (n == n_atoms) && off == new_off && stride == new_stride
            && fdata.size() == static_cast<Eigen::Index>(pos);
        off.swap(new_off);
        stride.swap(new_stride);
        n = n_atoms;
        fp32 = true;
        if (data.size() > 0) Eigen::VectorXd().swap(data);
        if (!same_f) {
            Eigen::VectorXf().swap(fdata);
            fdata.resize(static_cast<Eigen::Index>(pos));
        }
        active = false;
        return;
    }
    if (fp32) {
        Eigen::VectorXf().swap(fdata);
        fp32 = false;
    }
    const bool same = (n == n_atoms) && off == new_off && stride == new_stride
        && data.size() == static_cast<Eigen::Index>(pos);
    off.swap(new_off);
    stride.swap(new_stride);
    n = n_atoms;
    if (!same) {
        Eigen::VectorXd().swap(data);                              // free first: no old + new peak
        data.resize(static_cast<Eigen::Index>(pos));               // every read slot is written by the build
    }
    active = false;
}

void EEQSolver::expandPackedPhase2(int natoms, int nfrag) const
{
    const int m = natoms + nfrag;
    // C2-2 (Dec 2026): -gfnff.eeq_matrix_free stores nothing; the fallback forms the exact FP64 matrix in the same way
    // (memory: 8 (N + nfrag)^2 bytes for this step, released at the next matrix-free solve).
    if (m_phase2_free_active) {
        m_phase2_free_active = false;
        ++m_free_fallbacks;
        m_phase2_packed.fp32 = true;   // take the branch below (no stored entries)
    }
    if (m_phase2_packed.fp32) {
        // Claude Generated (Dec 2026, C1): FP32 storage. The direct-solver fallback gets the exact FP64 matrix,
        // formed again from the build inputs (phase2OffdiagFree), not the rounded FP32 entries.
        Eigen::VectorXf().swap(m_phase2_packed.fdata);
        m_phase2_packed.fp32 = false;
        m_phase2_packed.active = false;
        m_phase2_packed.n = 0;
        m_phase2_A.resize(m, m);
        m_phase2_buf_natoms = natoms;
        m_phase2_buf_nfrag = nfrag;
        const double TSQRT2PI = 0.797884560802866;   // same literal as calculateFinalCharges
        const double* alpha = m_fp32_free_in.alpha;
        const double* gam = m_fp32_free_in.gam;
        if (!alpha || !gam || !m_fp32_free_in.geometry)
            throw std::logic_error("EEQ fp32: direct-solver fallback without the Phase-2 build inputs");
        for (int i = 0; i < natoms; ++i) {
            m_phase2_A(i, i) = gam[i] + TSQRT2PI / std::sqrt(alpha[i]);
            for (int j = 0; j < i; ++j) {
                const double a = phase2OffdiagFree(i, j);
                m_phase2_A(i, j) = a;
                m_phase2_A(j, i) = a;
            }
        }
        if (m_deferred_constraint_A == &m_phase2_A) fillDeferredConstraintBlock(natoms, nfrag);
        return;
    }
    m_phase2_A.resize(m, m);
    m_phase2_buf_natoms = natoms;
    m_phase2_buf_nfrag = nfrag;
    for (int i = 0; i < natoms; ++i) {
        const double* r = m_phase2_packed.row(i);
        for (int j = i; j < natoms; ++j) {
            m_phase2_A(i, j) = r[j];
            m_phase2_A(j, i) = r[j];
        }
    }
    m_phase2_packed.active = false;
    Eigen::VectorXd().swap(m_phase2_packed.data);
    m_phase2_packed.n = 0;
    if (m_deferred_constraint_A == &m_phase2_A) fillDeferredConstraintBlock(natoms, nfrag);
}

// Claude Generated (Dec 2026, C1): FP64 element (i, j), i != j, of the Phase-2 matrix from the build inputs.
double EEQSolver::phase2OffdiagFree(int i, int j) const
{
    const double* g = m_fp32_free_in.geometry->data();   // RowMajor N x 3
    const double dx = g[3 * static_cast<size_t>(i)] - g[3 * static_cast<size_t>(j)];
    const double dy = g[3 * static_cast<size_t>(i) + 1] - g[3 * static_cast<size_t>(j) + 1];
    const double dz = g[3 * static_cast<size_t>(i) + 2] - g[3 * static_cast<size_t>(j) + 2];
    const double r = std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
    return phase2ElementFromR(r, m_fp32_free_in.alpha[i] + m_fp32_free_in.alpha[j], m_fp32_free_in.cutoff_sq,
                              m_fp32_free_in.farfield);
}

// Q48 (Claude Generated, Dec 19, 2026): the revgfnff hook corrections as an operator (header: Phase2HookOperator).
// Serial and in a fixed order (atom index, list order, component index), so the result does not depend on the thread
// count. Cost per product: O(N + listed pairs + sum_c k_c^2), against O(N^2) of the plain EEQ product.
void EEQSolver::Phase2HookOperator::apply(const Vector& x, Vector& y) const
{
    const int n = static_cast<int>(x.size());
    if (!diag.empty())
        for (int i = 0; i < n; ++i) y(i) += diag[i] * x(i);
    if (!nb.empty())
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (const auto& [j, h] : nb[i]) s += h * x(j);
            y(i) += s;
        }
    if (soft) {
        const int nc = static_cast<int>(comp_frags.size());
        std::vector<Vector> cx(nc);
        for (int c = 0; c < nc; ++c) cx[c] = Vector::Zero(static_cast<int>(comp_frags[c].size()));
        for (int i = 0; i < n; ++i) {
            const int f = atom_frag[i];
            if (f >= 0 && frag_comp[f] >= 0) cx[frag_comp[f]](frag_local[f]) += x(i);
        }
        for (int c = 0; c < nc; ++c) cx[c] = comp_Lp[c] * cx[c];
        for (int i = 0; i < n; ++i) {
            const int f = atom_frag[i];
            if (f >= 0 && frag_comp[f] >= 0) y(i) += cx[frag_comp[f]](frag_local[f]);
        }
    }
}

double EEQSolver::Phase2HookOperator::element(int i, int j) const
{
    double h = 0.0;
    if (i == j) {
        if (!diag.empty()) h += diag[i];
    } else if (!nb.empty()) {
        for (const auto& [k, v] : nb[i])
            if (k == j) h += v;
    }
    if (soft) {
        const int fi = atom_frag[i], fj = atom_frag[j];
        if (fi >= 0 && fj >= 0 && frag_comp[fi] >= 0 && frag_comp[fi] == frag_comp[fj])
            h += comp_Lp[frag_comp[fi]](frag_local[fi], frag_local[fj]);
    }
    return h;
}

double EEQSolver::Phase2HookOperator::pairQuad(const Vector& q) const
{
    double s = 0.0;
    const int n = static_cast<int>(q.size());
    if (!diag.empty())
        for (int i = 0; i < n; ++i) s += diag[i] * q(i) * q(i);
    if (!nb.empty())
        for (int i = 0; i < n; ++i)
            for (const auto& [j, h] : nb[i]) s += q(i) * h * q(j);
    return s;
}

size_t EEQSolver::Phase2HookOperator::bytes() const
{
    size_t b = diag.size() * sizeof(double) + atom_frag.size() * sizeof(int) + (frag_comp.size() + frag_local.size()) * sizeof(int);
    for (const auto& l : nb) b += l.size() * sizeof(std::pair<int, double>) + sizeof(l);
    for (const auto& m : comp_Lp) b += static_cast<size_t>(m.size()) * sizeof(double);
    for (const auto& f : comp_frags) b += f.size() * sizeof(int);
    return b;
}

/**
 * @brief Claude Generated (Dec 2026, C2-2): q1^T A q1 and q2^T A q2 of the Phase-2 atom block without a stored matrix
 * (-gfnff.eeq_matrix_free). Elements by the build's statements (phase2Elements8 / phase2ElementFromR), each pair once:
 * row i adds a_ii q_i^2 + 2 q_i sum_{j>i} a_ij q_j (8 lanes, combined pairwise), rows summed in order within blocks
 * of 64, blocks in order: independent of the thread count. Feeds only the plausibility ratio test and the dump file.
 */
void EEQSolver::phase2FreeQuadForms(const Matrix& geometry_bohr, const double* alpha, const double* gam, double cutoff_sq,
                                    bool farfield, const double* q1, const double* q2, int natoms, CxxThreadPool* pool,
                                    int num_threads, double& quad1, double& quad2) const
{
    constexpr double kTsqrt2pi = 0.797884560802866;   // TSQRT2PI of calculateFinalCharges
    const double* g = geometry_bohr.data();
    std::vector<double> X(natoms), Y(natoms), Z(natoms);
    for (int i = 0; i < natoms; ++i) {
        X[i] = g[3 * static_cast<size_t>(i)];
        Y[i] = g[3 * static_cast<size_t>(i) + 1];
        Z[i] = g[3 * static_cast<size_t>(i) + 2];
    }
    constexpr int kRows = 64;
    const int nb = (natoms + kRows - 1) / kRows;
    std::vector<double> part1(nb, 0.0), part2(nb, 0.0);
    auto worker = [&](int t_id, int T) {
        alignas(64) double v[8];
        for (int b = t_id; b < nb; b += T) {
            double s1 = 0.0, s2 = 0.0;
            for (int i = b * kRows; i < std::min(natoms, (b + 1) * kRows); ++i) {
                double o1[8] = {}, o2[8] = {};
                int j = i + 1;
                for (; j + 8 <= natoms; j += 8) {
                    phase2Elements8(i, j, X.data(), Y.data(), Z.data(), alpha, 0.0, cutoff_sq, farfield, v);
                    for (int l = 0; l < 8; ++l) { o1[l] = std::fma(v[l], q1[j + l], o1[l]); o2[l] = std::fma(v[l], q2[j + l], o2[l]); }
                }
                for (; j < natoms; ++j) {
                    const double a = phase2ElementFromR(phase2Distance(X.data(), Y.data(), Z.data(), i, j), alpha[i] + alpha[j],
                                                        cutoff_sq, farfield);
                    o1[0] = std::fma(a, q1[j], o1[0]);
                    o2[0] = std::fma(a, q2[j], o2[0]);
                }
                auto lsum = [](const double* w) { return ((w[0] + w[1]) + (w[2] + w[3])) + ((w[4] + w[5]) + (w[6] + w[7])); };
                const double d = gam[i] + kTsqrt2pi / std::sqrt(alpha[i]);
                s1 += q1[i] * (d * q1[i] + 2.0 * lsum(o1));
                s2 += q2[i] * (d * q2[i] + 2.0 * lsum(o2));
            }
            part1[b] = s1;
            part2[b] = s2;
        }
    };
    const int T = (pool && num_threads > 1 && nb > 1) ? std::min(num_threads, nb) : 1;
    if (T > 1) {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(worker, t, T));
        worker(0, T);
        for (auto& f : futures) f.get();
    } else {
        worker(0, 1);
    }
    quad1 = 0.0;
    quad2 = 0.0;
    for (int b = 0; b < nb; ++b) { quad1 += part1[b]; quad2 += part2[b]; }
}

void EEQSolver::fillDeferredConstraintBlock(int natoms, int nfrag) const
{
    Matrix* A = m_deferred_constraint_A;
    if (!A || nfrag <= 0) return;
    m_deferred_constraint_A = nullptr;
    A->bottomRows(nfrag).setZero();
    A->rightCols(nfrag).setZero();
    if (!m_ppcg_atom_frag || static_cast<int>(m_ppcg_atom_frag->size()) != natoms)
        throw std::logic_error("EEQ: deferred constraint block without the atom -> fragment map");
    for (int j = 0; j < natoms; ++j) {
        const int f = (*m_ppcg_atom_frag)[j];
        if (f >= 0) {
            (*A)(natoms + f, j) = 1.0;
            (*A)(j, natoms + f) = 1.0;
        }
    }
}

Vector EEQSolver::dispatchSolve(
    const Matrix& A,
    const Vector& x,
    int natoms,
    int nfrag,
    int total_charge,
    CxxThreadPool* pool,
    int num_threads,
    const char* phase)
{
    // Oct 2026: ONE resolution rule shared with the GPU path (resolveMethod). An explicit method
    // runs as requested; auto picks projected PCG / Cholesky by the size thresholds and never
    // selects the inexact batched solver.
    // Nov 2026 (B3): the periodic dense path fixes the direct method itself (m_method_override).
    EEQSolveMethod method_to_use = m_method_override ? *m_method_override
        : resolveMethod(m_solve_method, natoms, nfrag, m_ppcg_min_atoms, m_ppcg_min_nfrag);
    if (method_to_use == EEQSolveMethod::ProjectedPCG)
        CitationRegistry::cite("eeq_ppcg", "gfnff");   // projected CG with the local-inverse preconditioner (Huebler 2026)
    if (CurcumaLogger::get_verbosity() >= 1) {
        const std::string line = fmt::format("EEQ solver ({}): {}{} [CPU{}], N={}, nfrag={}",
            (phase && *phase) ? phase : "charges", methodName(method_to_use),
            m_solve_method == EEQSolveMethod::Auto ? " (auto)" : "", m_solver_line_suffix, natoms, nfrag);
        reportSolverLine(line);
    }

    if (method_to_use == EEQSolveMethod::Batched) {
        // Oct 2026: views into the augmented matrix instead of an N x N copy of A_nn and a dense
        // nfrag x N rebuild of C (same values, read-only below).
        const MatrixCRef A_nn = A.topLeftCorner(natoms, natoms);
        Vector rhs_atoms = x.head(natoms);
        const MatrixCRef C_constraints = A.block(natoms, 0, nfrag, natoms);
        Vector rhs_constraints = x.tail(nfrag);

        // Claude Generated (WP2, May 2026): Pre-pass — build fragment_ids[f] once.
        // Saves the inner O(N) constraint scan per iteration of the per-fragment loop.
        std::vector<std::vector<int>> fragment_ids(nfrag);
        for (int f = 0; f < nfrag; ++f) {
            for (int j = 0; j < natoms; ++j) {
                if (C_constraints(f, j) != 0.0) fragment_ids[f].push_back(j);
            }
        }

        // Per-fragment local solves: assemble fragment-local A_ff, augment with one
        // constraint row, solve via small LU. Each fragment is independent — disjoint
        // write targets in charges_batched (each atom belongs to exactly one fragment),
        // all reads from A_nn / C_constraints / rhs_atoms / rhs_constraints are read-only.
        Vector charges_batched = Vector::Zero(natoms);
        std::atomic<bool> batched_ok{true};

        // Worker — Per-Thread scratch (Aug, rhs_local, lu, sol) avoids realloc per iteration
        // and prevents False Sharing because every variable is local to the thread.
        auto fragment_worker = [&](int t_id, int T) {
            Eigen::PartialPivLU<Matrix> lu;
            Matrix Aug;
            Vector rhs_local, sol;
            for (int f = t_id; f < nfrag; f += T) {
                if (!batched_ok.load(std::memory_order_relaxed)) return;
                const auto& ids = fragment_ids[f];
                const int nf = static_cast<int>(ids.size());
                if (nf == 0) continue;

                // Assemble augmented (nf+1)×(nf+1) system: [A_ff c^T; c 0] [q;λ] = [b_f; q_target]
                Aug.resize(nf + 1, nf + 1);
                rhs_local.resize(nf + 1);
                for (int i = 0; i < nf; ++i) {
                    rhs_local(i) = rhs_atoms(ids[i]);
                    for (int j = 0; j < nf; ++j) {
                        Aug(i, j) = A_nn(ids[i], ids[j]);
                    }
                    Aug(i, nf) = C_constraints(f, ids[i]);
                    Aug(nf, i) = C_constraints(f, ids[i]);
                }
                Aug(nf, nf) = 0.0;
                rhs_local(nf) = rhs_constraints(f);

                lu.compute(Aug);
                sol = lu.solve(rhs_local);
                if (!sol.allFinite()) {
                    batched_ok.store(false, std::memory_order_relaxed);
                    return;
                }
                for (int i = 0; i < nf; ++i) charges_batched(ids[i]) = sol(i);
            }
        };

        // Pool dispatch — pattern mirrors dist_worker (eeq_solver.cpp:2870-2881).
        // Threshold nfrag >= 16 matches the auto-select gate above (Z. 1283-1285):
        // below that, threading overhead exceeds gain.
        const int T = (num_threads > 1 && nfrag >= 16) ? std::min(num_threads, nfrag) : 1;
        if (T > 1 && pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(fragment_worker, t, T));
            fragment_worker(0, T);
            for (auto& f : futures) f.get();
        } else if (T > 1) {
            std::vector<std::thread> threads(T - 1);
            for (int t = 1; t < T; ++t) threads[t - 1] = std::thread(fragment_worker, t, T);
            fragment_worker(0, T);
            for (auto& th : threads) th.join();
        } else {
            fragment_worker(0, 1);
        }

        if (batched_ok.load(std::memory_order_relaxed)) {
            // Oct 2026: energy criterion - once per topology and phase (key), not every step.
            const std::string key = fmt::format("{}:{}:{}", (phase && *phase) ? phase : "charges", natoms, nfrag);
            // Diagnostic only (charges unchanged): made when its warning can be seen (verbosity >= 1),
            // otherwise a silent setup call (MD runs it at verbosity 0) would use up the once-per-topology check.
            if (m_batched_max_error > 0.0 && nfrag > 1 && CurcumaLogger::get_verbosity() >= 1
                && std::find(m_batched_checked.begin(), m_batched_checked.end(), key) == m_batched_checked.end()) {
                m_batched_checked.push_back(key);
                const auto t_est = std::chrono::steady_clock::now();
                const Vector residual = A_nn * charges_batched - rhs_atoms;
                m_last_batched_error = estimateBatchedError(residual, fragment_ids,
                    [&](int i, int j) { return A_nn(i, j); });
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_est).count();
                if (m_last_batched_error > m_batched_max_error)
                    CurcumaLogger::warn(fmt::format(
                        "EEQ batched ({}): estimated energy error from the dropped inter-fragment coupling {:.2e} Eh "
                        "> eeq_batched_max_error_eh {:.1e} Eh; cholesky or ppcg give the exact charges",
                        (phase && *phase) ? phase : "charges", m_last_batched_error, m_batched_max_error));
                else if (CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info(fmt::format("EEQ batched ({}): estimated energy error {:.2e} Eh ({:.1f} ms)",
                        (phase && *phase) ? phase : "charges", m_last_batched_error, ms));
                if (CurcumaLogger::get_verbosity() >= 3)
                    CurcumaLogger::info(fmt::format("EEQ batched error estimate took {:.1f} ms", ms));
            }
            if (m_verbosity >= 2) {
                fmt::print(stderr, "[EEQ] dispatchSolve: Batched per-fragment solve done (nfrag={}, threads={})\n", nfrag, T);
            }
            return charges_batched;
        }

        if (m_verbosity >= 1)
            CurcumaLogger::warn("EEQ batched: per-fragment LU produced non-finite charges, falling back to SchurCholesky");
        method_to_use = EEQSolveMethod::SchurCholesky;
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        const char* method_name = methodName(method_to_use);
        const char* mode_str = (m_solve_method == EEQSolveMethod::Auto) ? " (auto)" : "";
        CurcumaLogger::info(fmt::format("[EEQ] dispatchSolve: Using {} solver{} (N={})", method_name, mode_str, natoms));
    }

    Vector charges;

    // Dec 2026 (H5): packed Phase-2 matrix. The projected PCG reads only m_ppcg_packed (A is empty); if it
    // fails, the packed matrix is expanded into A (both triangles, constraint block) and the direct solve
    // below runs on it as before (the ProjectedPCG branch is then skipped).
    bool packed_ppcg_failed = false;
    if (method_to_use == EEQSolveMethod::ProjectedPCG && (m_ppcg_packed || m_ppcg_sparse || m_phase2_free_active)) {
        static const Matrix kEmpty;
        const Vector rhs_atoms = x.head(natoms);
        const Vector rhs_constraints = x.tail(nfrag);
        charges = solveWithProjectedPCG(MatrixCRef(kEmpty), rhs_atoms, MatrixCRef(kEmpty), rhs_constraints, natoms, nfrag);
        if (charges.size() == natoms)
            goto end_dispatch;   // NaN/Inf check there, as for every solver
        if (m_verbosity >= 1)
            CurcumaLogger::warn("EEQ: projected PCG did not converge, using the exact Schur-Cholesky solve for this step");
        m_ppcg_packed = nullptr;
        m_ppcg_sparse = nullptr;
        if (m_packed_fallback_expand)
            m_packed_fallback_expand();      // P2-1 (Dec 2026): Phase 1, fills the caller's A (both triangles, constraints)
        else
            expandPackedPhase2(natoms, nfrag);   // fills A (= m_phase2_A) and its deferred constraint block
        packed_ppcg_failed = true;
    }

    // Explicit symmetric-indefinite LDL^T (Bunch-Kaufman) Schur solve. Selectable via
    // -eeq_solver.solve_method ldlt — mainly to exercise/validate the path, since physical
    // A_nn is SPD so SchurCholesky handles it; LDL^T is otherwise the auto-fallback inside
    // solveWithSchurCholesky when the SPD factorization fails. Claude Generated (Jun 2026).
    if (method_to_use == EEQSolveMethod::LDLT) {
        // Oct 2026: views into the augmented matrix, as in the Cholesky branch below (the former
        // N x N copy of A_nn and dense nfrag x N rebuild of C were bit-identical, only slower).
        const MatrixCRef A_nn = A.topLeftCorner(natoms, natoms);
        Vector rhs_atoms = x.head(natoms);
        const MatrixCRef C = A.block(natoms, 0, nfrag, natoms);
        Vector rhs_constraints = x.tail(nfrag);
        charges = solveSchurLDLT(A_nn, rhs_atoms, C, rhs_constraints, natoms, nfrag);
        if (charges.size() == natoms)
            goto end_dispatch;
        if (m_verbosity >= 1)
            CurcumaLogger::warn("EEQ: explicit LDL^T solve failed/unavailable, falling back to LU");
        goto lu_solve;
    }

    // Claude Generated (Nov 2026): solve_method sytrf - LAPACK dsytrf + dsytrs (uplo 'U') on the full
    // augmented (N+nfrag) matrix, as the Fortran reference does in both phases (solveAugmentedSytrfUpper).
    // Phase 1 and Phase 2 both arrive here; the constraint block of A is written eagerly (only a
    // ppcg resolution defers it). Failure (info != 0, or no LAPACK) falls back to the augmented LU.
    if (method_to_use == EEQSolveMethod::Sytrf) {
        charges = solveAugmentedSytrfUpper(A, x, natoms);
        if (charges.size() == natoms)
            goto end_dispatch;
        CurcumaLogger::warn(
#ifdef CURCUMA_EEQ_SYTRF_LAPACK
            "EEQ: sytrf (dsytrf/dsytrs) reported info != 0, falling back to the augmented LU"
#else
            "EEQ: sytrf needs LAPACK (build with -DUSE_BLAS=ON or -DUSE_MKL=ON), falling back to the augmented LU"
#endif
        );
        goto lu_solve;
    }

    // Claude Generated (June 2026): EEQSolveMethod::LU must be in this guard too —
    // otherwise an explicit `-eeq_solver.solve_method lu` makes this whole block fall
    // through to `goto end_dispatch` with `charges` never assigned (segfault downstream),
    // and the `else if (method_to_use == LU)` branch below stays dead code. With LU in
    // the guard, explicit-LU routes through that branch's `goto lu_solve`.
    if (method_to_use == EEQSolveMethod::SchurCholesky || method_to_use == EEQSolveMethod::PCG
        || method_to_use == EEQSolveMethod::LU || method_to_use == EEQSolveMethod::ProjectedPCG
        ) {
        // Views into the augmented matrix (B3, Sep 2026): the former N x N copy of A_nn and
        // the dense nfrag x N rebuild of C cost O(N^2) per solve for nothing — C is exactly
        // the constraint block of A.
        const MatrixCRef A_nn = A.topLeftCorner(natoms, natoms);
        Vector rhs_atoms = x.head(natoms);
        const MatrixCRef C = A.block(natoms, 0, nfrag, natoms);
        Vector rhs_constraints = x.tail(nfrag);

        // Projected PCG: one projected-CG solve instead of nfrag+1 direct solves. Runs when
        // requested (ppcg) or when auto resolved to it (size thresholds, see resolveMethod).
        if (method_to_use == EEQSolveMethod::ProjectedPCG && !packed_ppcg_failed) {
            Vector q_ppcg = solveWithProjectedPCG(A_nn, rhs_atoms, C, rhs_constraints, natoms, nfrag);
            if (q_ppcg.size() == natoms) {
                charges = q_ppcg;
                goto end_dispatch;
            }
            if (m_verbosity >= 1)
                CurcumaLogger::warn("EEQ: projected PCG did not converge, using the exact Schur-Cholesky solve for this step");
            // Claude Generated (Oct 2026): the direct solvers below read C (and LU the full A); Phase 2
            // may have deferred the constraint block for the PPCG. C is a view into A, so it sees the fill.
            fillDeferredConstraintBlock(natoms, nfrag);
        }

        if (method_to_use == EEQSolveMethod::PCG) {
            int pcg_max = m_config.get<int>("max_pcg_iterations", 100);
            double pcg_tol = m_config.get<double>("pcg_tolerance", 1e-10);

            // Large systems need more iterations and a relative (looser) tolerance.
            // 200 iterations and 1e-10 absolute are unachievable for N>500 with Jacobi PCG.
            // Relative tolerance 1e-6 gives charge error ~1e-6 per atom → energy error ~0.3 mEh
            // which is acceptable for geometry optimization.
            int pcg_large_threshold = m_config.get<int>("pcg_large_threshold", 500);
            int pcg_large_iterations = m_config.get<int>("pcg_large_system_iterations", 100);
            int pcg_large_scaling = m_config.get<int>("pcg_large_system_scaling", 10);
            double pcg_tol_factor = m_config.get<double>("pcg_large_system_tol_factor", 1e-6);

            if (natoms > pcg_large_threshold) {
                pcg_max = std::max(pcg_max, std::min(pcg_large_scaling * natoms, pcg_large_iterations));
                double rhs_norm = rhs_atoms.norm() + 1.0;
                pcg_tol = std::max(pcg_tol, pcg_tol_factor * rhs_norm);
                if (m_verbosity >= 1) {
                    CurcumaLogger::info(fmt::format(
                        "EEQ PCG large system (N={}): max_iter={}, tol={:.2e}",
                        natoms, pcg_max, pcg_tol));
                }
            }

            // Gershgorin bounds of A_nn (diagnostic only, verbosity 2; O(N^2), so not computed otherwise).
            // lambda in [A_ii - sum_j!=i |A_ij|, A_ii + sum_j!=i |A_ij|]; for the EEQ matrix A_ij > 0.
            bool pcg_viable = true;
            if (m_verbosity >= 2) {
                double min_gersh = std::numeric_limits<double>::max();
                double max_gersh = 0.0;
                for (int i = 0; i < natoms; ++i) {
                    double diag = A_nn(i, i);
                    double off = 0.0;
                    for (int j = 0; j < natoms; ++j) {
                        if (i != j) off += A_nn(i, j);
                    }
                    min_gersh = std::min(min_gersh, diag - off);
                    max_gersh = std::max(max_gersh, diag + off);
                }
                double kappa_est = (min_gersh > 0.0) ? max_gersh / min_gersh
                                                     : std::numeric_limits<double>::infinity();

                CurcumaLogger::info(fmt::format(
                    "EEQ PCG: Gershgorin bounds [{:.4e}, {:.4e}], kappa_est={:.1e}",
                    min_gersh, max_gersh, kappa_est));

                // Oct 2026: the former Auto-only bypass of PCG for an ill-conditioned estimate is gone
                // with the Auto benchmark; PCG runs when requested, the NaN -> LU fallback guards failures.
            }

            if (pcg_viable) {
            Vector x0_z1 = m_pcg_cache_valid ? m_pcg_last_z1 : Vector::Zero(natoms);

            // Stage 2 (May 2026): Build block-Jacobi preconditioner once for all
            // (nfrag+1) PCG solves. Skip for nfrag<=1 since the diagonal Jacobi is
            // already exact for a single block and the build cost (one Cholesky)
            // would be wasted.
            BlockJacobiPC block_pc;
            const BlockJacobiPC* block_pc_ptr = nullptr;
            if (nfrag >= 2) {
                const auto t_bj0 = std::chrono::steady_clock::now();
                block_pc = buildBlockJacobi(A_nn, C);
                if (CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info(fmt::format("EEQ PCG: block-Jacobi build {:.1f} ms",
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_bj0).count()));
                if (block_pc.valid) {
                    block_pc_ptr = &block_pc;
                    if (m_verbosity >= 2)
                        CurcumaLogger::info(fmt::format(
                            "EEQ PCG: block-Jacobi PC active ({} fragments, max_block={})",
                            nfrag,
                            std::max_element(block_pc.atom_ids.begin(), block_pc.atom_ids.end(),
                                [](const auto& a, const auto& b){ return a.size() < b.size(); })->size()));
                } else if (m_verbosity >= 2) {
                    CurcumaLogger::info("EEQ PCG: block-Jacobi build failed (some fragment block not SPD), using diagonal Jacobi");
                }
            }

            // Stage 3 (May 2026): Replace per-fragment PCG loop with single multi-RHS call.
            // B = [rhs_atoms | C^T] is N × (nfrag+1). Output X has columns [z1 | Z2].
            // The matvec A·P now runs as one GEMM over all RHS columns simultaneously.
            //
            // Warm start: column 0 = z1 cache; columns 1..nfrag = m_pcg_last_Z2 if shape matches.
            const bool warm_Z2_usable =
                m_pcg_cache_valid &&
                m_pcg_last_Z2.rows() == natoms &&
                m_pcg_last_Z2.cols() == nfrag;

            Matrix B_multi(natoms, nfrag + 1);
            B_multi.col(0) = rhs_atoms;
            B_multi.rightCols(nfrag) = C.transpose();

            Matrix X0_multi(natoms, nfrag + 1);
            X0_multi.col(0) = x0_z1;
            if (warm_Z2_usable) {
                X0_multi.rightCols(nfrag) = m_pcg_last_Z2;
            } else {
                X0_multi.rightCols(nfrag).setZero();
            }

            // Multi-step extrapolation of the PCG warm-start (opt-in). Predict the initial
            // guess X0 = [z1|Z2] from the history of converged solutions instead of reusing
            // only the previous step — a better guess means fewer PCG iterations (esp. in
            // smooth MD). The converged charges are unchanged (PCG converges regardless of
            // X0); on too-short history / shape mismatch it keeps the 1-step warm-start
            // above. Claude Generated.
            if (m_eeq_extrapolation != "none"
                && static_cast<int>(m_pcg_x_history.size()) >= 2
                && m_pcg_x_history.front().rows() == natoms
                && m_pcg_x_history.front().cols() == nfrag + 1) {
                Eigen::VectorXd w = curcuma::extrapolation::weights(
                    m_eeq_extrapolation, m_eeq_extrap_order,
                    static_cast<int>(m_pcg_x_history.size()));
                if (w.size() >= 2) {
                    Matrix X0_ext = Matrix::Zero(natoms, nfrag + 1);
                    bool ok = true;
                    for (int j = 0; j < w.size(); ++j) {
                        if (m_pcg_x_history[j].rows() != natoms
                            || m_pcg_x_history[j].cols() != nfrag + 1) { ok = false; break; }
                        X0_ext.noalias() += w(j) * m_pcg_x_history[j];
                    }
                    if (ok && X0_ext.allFinite()) {
                        X0_multi = X0_ext;
                        ++m_pcg_extrap_count;
                        if (!m_eeq_extrap_cited) {
                            m_eeq_extrap_cited = true;
                            CurcumaLogger::citation(m_eeq_extrapolation == "aspc"
                                                        ? "aspc" : "density_extrapolation");
                        }
                        if (m_verbosity >= 2)
                            CurcumaLogger::info(fmt::format(
                                "EEQ PCG: {} warm-start extrapolation over {} steps",
                                m_eeq_extrapolation, static_cast<int>(w.size())));
                    }
                }
            }

            Matrix X_multi = solveWithPCG_multiRHS(A_nn, B_multi, X0_multi, pcg_max, pcg_tol, block_pc_ptr);
            Vector z1 = X_multi.col(0);
            Matrix Z2 = X_multi.rightCols(nfrag);

            Matrix S = C * Z2;
            Vector schur_rhs = C * z1 - rhs_constraints;
            Vector lambda;

            // Claude Generated (Apr 2026): Guard against degenerate Schur complement.
            // S(0,0) near-zero means the constraint solve is degenerate — happens when
            // PCG hasn't converged and Z2 is garbage. Fall back to LU.
            bool schur_ok = true;
            if (nfrag == 1 && std::abs(S(0, 0)) < 1e-12) {
                schur_ok = false;
                if (m_verbosity >= 1)
                    CurcumaLogger::warn(fmt::format(
                        "EEQ PCG: Schur complement S(0,0)={:.2e} near zero, falling back to LU", S(0, 0)));
            }

            if (schur_ok) {
                if (nfrag == 1) {
                    lambda = Vector::Constant(1, schur_rhs(0) / S(0, 0));
                } else {
                    lambda = S.partialPivLu().solve(schur_rhs);
                }
                charges = z1 - Z2 * lambda;

                // Check for NaN/Inf from unconverged PCG; fall back to LU if needed.
                bool has_nan = false;
                for (int i = 0; i < natoms && !has_nan; ++i)
                    has_nan = std::isnan(charges[i]) || std::isinf(charges[i]);

                if (!has_nan) {
                    m_pcg_last_z1 = z1;
                    m_pcg_last_Z2 = Z2;  // Cache all nfrag warm starts (May 2026)
                    m_pcg_cache_valid = true;
                    // Record the converged [z1|Z2] for the multi-step warm-start (opt-in).
                    if (m_eeq_extrapolation != "none") {
                        if (!m_pcg_x_history.empty()
                            && (m_pcg_x_history.front().rows() != X_multi.rows()
                                || m_pcg_x_history.front().cols() != X_multi.cols()))
                            m_pcg_x_history.clear();
                        m_pcg_x_history.push_front(X_multi);
                        const int maxlen = (m_eeq_extrapolation == "aspc")
                                               ? std::max(m_eeq_extrap_order + 2, 2)
                                               : std::min(2 * m_eeq_extrap_order + 2, 10);
                        while (static_cast<int>(m_pcg_x_history.size()) > maxlen)
                            m_pcg_x_history.pop_back();
                    }
                } else {
                    schur_ok = false;
                    if (m_verbosity >= 1)
                        CurcumaLogger::warn("EEQ PCG: NaN charges after Schur solve, falling back to LU");
                }
            }

            if (!schur_ok) {
                // LU fallback — used only when PCG fails
                goto lu_solve;
            }
            // PCG succeeded — charges are set, fall through to return
        } else {
            // pcg_viable = false (Gershgorin check ruled out PCG).
            //
            // May 2026 (Stage 1): Try SchurCholesky BEFORE falling back to full LU.
            // Gershgorin's lower bound diag - Σ|A_ij| is overly pessimistic for the EEQ
            // Coulomb matrix — it overcounts inter-atomic coupling that is in fact much
            // weaker than the row sum suggests, especially in many-fragment systems
            // (mixture.xyz: nfrag=1400, Gershgorin reports min_gersh=-90 but A_nn is SPD).
            //
            // SchurCholesky factorizes only the N×N SPD A_nn block (~N³/6 ops) and
            // amortizes back-substitution over nfrag RHS via BLAS-3, vs LU on the full
            // (N+nfrag)² augmented matrix (~(N+nfrag)³/3 ops). For mixture.xyz this
            // changes 7600³/3 → 6200³/6 ≈ 5× fewer ops AND avoids the augmented system's
            // numerical issues. Cholesky has its own SPD check (llt.info()), so the cost
            // of trying first is just one Eigen factorization attempt.
            charges = solveWithSchurCholesky(A_nn, rhs_atoms, C, rhs_constraints, natoms, nfrag);
            if (charges.size() == 0) {
                if (m_verbosity >= 1)
                    CurcumaLogger::warn("EEQ: SchurCholesky also failed after PCG bypass, falling back to LU");
                goto lu_solve;
            }
            // SchurCholesky succeeded — invalidate PCG warmstart (it would mismatch on next call)
            m_pcg_cache_valid = false;
            m_pcg_x_history.clear();   // gap -> drop multi-step warm-start history
        }
    } else if (method_to_use == EEQSolveMethod::LU) {
        // Direct full-system LU — no Schur complement overhead.
        // Used when previous calls showed A is not SPD (SchurCholesky failed)
        // and PCG is unsuitable (large N, no convergence).
        goto lu_solve;
    } else {
        charges = solveWithSchurCholesky(A_nn, rhs_atoms, C, rhs_constraints, natoms, nfrag);
        if (charges.size() == 0) {
            if (m_verbosity >= 1) {
                CurcumaLogger::warn("EEQ: Schur-Cholesky failed, falling back to LU");
            }
            // Don't permanently select LU — next step tries SchurCholesky again
            goto lu_solve;
        }
    }
    } // closes outer if (method_to_use == SchurCholesky || PCG || Auto)
    goto end_dispatch;

    // Single LU solve with progress timing — shared by all paths
    {
        lu_solve:
        if (m_verbosity >= 1 && natoms > 200) {
            CurcumaLogger::info(fmt::format("EEQ LU solve starting for N={}...", natoms));
        }
        auto t0 = std::chrono::high_resolution_clock::now();
        Eigen::PartialPivLU<Matrix> lu(A);
        charges = lu.solve(x).head(natoms);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (m_verbosity >= 1 && natoms > 200) {
            CurcumaLogger::result(fmt::format(
                "EEQ LU solve done in {:.1f}s",
                std::chrono::duration<double>(t1 - t0).count()));
        }
        m_pcg_cache_valid = false;
        m_pcg_x_history.clear();   // LU discontinuity -> drop multi-step warm-start history
    }
    end_dispatch: ;


    // NaN/Inf validation — return empty vector to signal failure.
    // Caller (calculateFinalCharges) is responsible for choosing an appropriate fallback
    // (topology_charges are far better than uniform 0 charges for neutral molecules).
    for (int i = 0; i < natoms; ++i) {
        if (std::isnan(charges[i]) || std::isinf(charges[i])) {
            if (m_allow_unconverged) {
                CurcumaLogger::warn(fmt::format("EEQ dispatchSolve: Invalid charge[{}] = {} (allow_unconverged_charges=true)", i, charges[i]));
            } else {
                CurcumaLogger::error(fmt::format("EEQ dispatchSolve: Invalid charge[{}] = {}", i, charges[i]));
            }
            return Vector();  // Empty → caller uses topology_charges as fallback
        }
    }

    return charges;
}

// ===== Schur Complement Cholesky Solver =====
// Claude Generated - March 2026 (Performance optimization)
//
// The augmented EEQ system [A C^T; C 0] is indefinite due to constraint rows.
// But the NxN Coulomb+hardness sub-matrix A is SPD (positive diagonal dominance
// from hardness terms + positive off-diagonal Coulomb terms).
// Cholesky is O(N³/6) vs O(N³/3) for LU — roughly 2× faster.

// ---------------------------------------------------------------------------
// Local-inverse preconditioner (Claude Generated, Oct 2026). Maths: header,
// struct LocalInversePreconditioner.
// ---------------------------------------------------------------------------

/// In-place lower Cholesky A = L L^T of a column-major n x n buffer (only the lower triangle is
/// read and written). Plain loops on purpose: no BLAS/LAPACK call (they would be threaded inside
/// the parallel build) and a fixed operation order, so the result is reproducible. Returns false
/// for a non-positive pivot. Claude Generated (Oct 2026).
static bool localCholeskyLower(double* a, int n)
{
    for (int k = 0; k < n; ++k) {
        double* ck = a + static_cast<size_t>(k) * n;
        if (!(ck[k] > 0.0)) return false;
        const double d = std::sqrt(ck[k]);
        ck[k] = d;
        const double inv = 1.0 / d;
        for (int i = k + 1; i < n; ++i) ck[i] *= inv;
        for (int j = k + 1; j < n; ++j) {          // rank-1 update of column j, rows j..n-1
            double* cj = a + static_cast<size_t>(j) * n;
            const double l = ck[j];
            for (int i = j; i < n; ++i) cj[i] -= l * ck[i];
        }
    }
    return true;
}

void LocalInversePreconditioner::apply(const Vector& r, Vector& z, Vector& t) const
{
    // z = G r ; mu = S^-1 C z ; z -= G C^T mu   (=> C z = 0, see header)
    z.noalias() = G * r;
    t.setZero(nfrag);
    for (int i = 0; i < natoms; ++i) t(frag[i]) += z(i);
    const Vector mu = S_llt.solve(t);
    z.noalias() -= H * mu;
}

std::shared_ptr<LocalInversePreconditioner> EEQSolver::buildLocalInverse(
    const Matrix& geometry_bohr, const std::vector<int>& frag, int nfrag,
    const std::function<void(const std::vector<int>& idx, double* out)>& fill_block,
    double radius_bohr, double ext_bohr, CxxThreadPool* pool, int num_threads,
    bool want_dense_S_inverse, bool check_definite, int clamp_mode)
{
    const auto t0 = std::chrono::steady_clock::now();
    auto pc = std::make_shared<LocalInversePreconditioner>();
    const int N = static_cast<int>(geometry_bohr.rows());
    pc->natoms = N;
    pc->nfrag = nfrag;
    pc->frag = frag;
    pc->geometry = geometry_bohr;
    auto finish = [&](bool ok, const char* why) {
        pc->ok = ok;
        if (why) pc->why = why;
        pc->build_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return pc;
    };
    if (N == 0 || nfrag < 1 || static_cast<int>(frag.size()) != N)
        return finish(false, "empty system");

    SpatialCellList cells;
    cells.build(geometry_bohr, ext_bohr);
    const double R2 = radius_bohr * radius_bohr;
    const double E2 = ext_bohr * ext_bohr;

    // Row i of the unsymmetrised local inverse Gl: columns (ascending) and values.
    std::vector<std::vector<int>> row_col(N);
    std::vector<std::vector<double>> row_val(N);
    std::vector<int> block_size(N, 0);
    std::atomic<int> next{ 0 };
    std::atomic<bool> failed{ false };
    constexpr int chunk = 16;
    // Each atom is computed by exactly one thread from read-only inputs, so the result does not
    // depend on which thread takes which chunk (dynamic scheduling only balances the load).
    auto worker = [&]() {
        std::vector<std::pair<int, double>> nb;   // (atom, r^2)
        std::vector<int> idx;
        std::vector<double> B, x;
        for (;;) {
            const int start = next.fetch_add(chunk);
            if (start >= N || failed.load(std::memory_order_relaxed)) return;
            const int stop = std::min(N, start + chunk);
            for (int i = start; i < stop; ++i) {
                nb.clear();
                nb.emplace_back(i, 0.0);
                cells.forEachNeighbor(i, E2, [&](int j, double r2) { nb.emplace_back(j, r2); });
                std::sort(nb.begin(), nb.end());
                const int n = static_cast<int>(nb.size());
                idx.resize(n);
                int k = 0;
                for (int m = 0; m < n; ++m) {
                    idx[m] = nb[m].first;
                    if (idx[m] == i) k = m;
                }
                B.resize(static_cast<size_t>(n) * n);
                fill_block(idx, B.data());
                if (!localCholeskyLower(B.data(), n)) { failed = true; return; }
                // Column k of B^-1: L y = e_k (y_m = 0 for m < k), then L^T x = y.
                x.assign(n, 0.0);
                x[k] = 1.0;
                for (int c = k; c < n; ++c) {
                    const double* lc = B.data() + static_cast<size_t>(c) * n;
                    x[c] /= lc[c];
                    for (int rr = c + 1; rr < n; ++rr) x[rr] -= lc[rr] * x[c];
                }
                for (int c = n - 1; c >= 0; --c) {
                    const double* lc = B.data() + static_cast<size_t>(c) * n;
                    double sum = x[c];
                    for (int rr = c + 1; rr < n; ++rr) sum -= lc[rr] * x[rr];
                    x[c] = sum / lc[c];
                }
                auto& cols = row_col[i];
                auto& vals = row_val[i];
                cols.clear();
                vals.clear();
                for (int m = 0; m < n; ++m)
                    if (nb[m].second <= R2) { cols.push_back(idx[m]); vals.push_back(x[m]); }
                block_size[i] = n;
            }
        }
    };
    const int T = std::max(1, std::min(num_threads, N / chunk + 1));
    if (T > 1 && pool) {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue([&worker](int, int) { worker(); }, t, T));
        worker();
        for (auto& f : futures) f.get();
    } else if (T > 1) {
        std::vector<std::thread> threads;
        for (int t = 1; t < T; ++t) threads.emplace_back(worker);
        worker();
        for (auto& th : threads) th.join();
    } else {
        worker();
    }
    pc->blocks_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (failed) return finish(false, "a dense block A[E,E] is not positive definite");

    // G = (Gl + Gl^T) / 2. The two halves of an entry are added in a fixed order.
    size_t total = 0;
    double sum_block = 0.0;
    for (int i = 0; i < N; ++i) { total += row_col[i].size(); sum_block += block_size[i]; }
    std::vector<Eigen::Triplet<double>> trip;
    trip.reserve(2 * total);
    for (int i = 0; i < N; ++i)
        for (size_t e = 0; e < row_col[i].size(); ++e) {
            trip.emplace_back(i, row_col[i][e], 0.5 * row_val[i][e]);
            trip.emplace_back(row_col[i][e], i, 0.5 * row_val[i][e]);
        }
    pc->G.resize(N, N);
    pc->G.setFromTriplets(trip.begin(), trip.end());
    pc->nnz_per_row = static_cast<double>(pc->G.nonZeros()) / N;
    pc->mean_block = sum_block / N;

    // Test hook: -gfnff.dev_localinv_test_reject=1 treats every build as indefinite, so the Jacobi
    // fallback path can be exercised (cli_gfnff_07_eeq_localinv); no effect when unset.
    static const bool test_reject = [] { const char* e = curcuma::gfnff::devopt("dev_localinv_test_reject"); return e && *e && *e != '0'; }();
    if (test_reject) return finish(false, "rejected by -gfnff.dev_localinv_test_reject");
    // Claude Generated (Oct 2026): test hook -gfnff.dev_localinv_test_indefinite, same modes as the CUDA/ROCm
    // device build: 1 = G -> -G (negative definite), 2 = G_ii -> -G_ii for every 10th atom (indefinite),
    // 3 = G unchanged, the true-residual check fails (solveWithProjectedPCG). CPU only: 4 = G -> G - s v v^T with
    // v = e_i - e_j (j: first stored neighbour of i in the same fragment, every 10th atom i, s = 100 G_ii), so
    // C v = 0 leaves S = C G C^T (and its check) unchanged while G is indefinite - only the CG guards can see it.
    // Only to exercise the guards of the CPU solver (cli_gfnff_07_eeq_localinv); 0 / unset = off.
    static const int test_indefinite = [] { const char* e = curcuma::gfnff::devopt("dev_localinv_test_indefinite"); return e ? std::atoi(e) : 0; }();
    if (test_indefinite == 1 || test_indefinite == 2) {
        for (int i = 0; i < N; ++i)
            for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(pc->G, i); it; ++it)
                if (test_indefinite == 1 || (it.col() == i && i % 10 == 0)) it.valueRef() = -it.value();
    } else if (test_indefinite == 4) {
        for (int i = 0; i < N; i += 10) {
            int j = -1;
            for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(pc->G, i); it; ++it)
                if (it.col() != i && frag[it.col()] == frag[i]) { j = static_cast<int>(it.col()); break; }
            if (j < 0) continue;
            const double sg = 100.0 * pc->G.coeff(i, i);
            pc->G.coeffRef(i, i) -= sg;
            pc->G.coeffRef(j, j) -= sg;
            pc->G.coeffRef(i, j) += sg;
            pc->G.coeffRef(j, i) += sg;
        }
    }
    // Definiteness of G: a sparse Cholesky (AMD ordering) must succeed. Claude Generated (Oct 2026): only on
    // request (check_definite; the GPU host build keeps it). It is serial and grew from 44 to 190 ms per build
    // between 3003 and 5747 atoms; the CPU projected PCG instead guards every solve (rz > 0, pAp > 0, a
    // non-converged localinv run and a failed true-residual check after each new build all redo the solve
    // with Jacobi), see solveWithProjectedPCG. A converged solve is correct for any G: the stopping test is
    // on the projected residual of A itself, the preconditioner only steers the iterates.
    // Dec 2026: clamp_mode 2 compensates the row sums at once (also before the check below); clamp_mode 1 only
    // after a failed check or a failed factorisation of S, then once more (see the header, "Row-sum clamp").
    if (clamp_mode >= 2) {
        pc->clamped_rows = pc->clampRowSums();
        pc->clamped = pc->clamped_rows > 0;
    }
    if (check_definite) {
        const auto tc = std::chrono::steady_clock::now();
        auto definite = [&]() {
            Eigen::SparseMatrix<double> Gc = pc->G;
            Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> llt(Gc);
            return llt.info() == Eigen::Success;
        };
        bool def = definite();
        if (!def && clamp_mode == 1) {
            const int nclamp = pc->clampRowSums();
            if (nclamp > 0) {
                pc->clamped_rows = nclamp;
                def = definite();
                pc->clamped = def;
            }
        }
        pc->check_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc).count();
        if (!def) return finish(false, "symmetrised local inverse G is not positive definite");
    }

    // H, S and the factor of S (moved to LocalInversePreconditioner::factorise, Dec 2026, unchanged operations).
    std::string why;
    bool factorised = pc->factorise(num_threads, want_dense_S_inverse, why);
    if (!factorised && clamp_mode == 1) {
        const int nclamp = pc->clampRowSums();
        if (nclamp > 0) {
            pc->clamped_rows = nclamp;
            factorised = pc->factorise(num_threads, want_dense_S_inverse, why);
            pc->clamped = factorised;
        }
    }
    if (!factorised) return finish(false, why.c_str());
    return finish(true, nullptr);
}

bool LocalInversePreconditioner::factorise(int num_threads, bool want_dense_S_inverse, std::string& why)
{
    const int N = natoms;
    // H = G C^T (N x nfrag): H_if = sum_{j in f} G_ij, summed in column order of row i.
    std::vector<double> acc(nfrag, 0.0);
    std::vector<char> seen(nfrag, 0);
    std::vector<int> touched;
    std::vector<Eigen::Triplet<double>> htrip;
    htrip.reserve(G.nonZeros());
    for (int i = 0; i < N; ++i) {
        touched.clear();
        for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(G, i); it; ++it) {
            const int f = frag[it.col()];
            if (!seen[f]) { seen[f] = 1; touched.push_back(f); }
            acc[f] += it.value();
        }
        std::sort(touched.begin(), touched.end());
        for (int f : touched) { htrip.emplace_back(i, f, acc[f]); acc[f] = 0.0; seen[f] = 0; }
    }
    H.resize(N, nfrag);
    H.setFromTriplets(htrip.begin(), htrip.end());

    // S = C H (nfrag x nfrag), entries summed in atom order; factorised once per build.
    std::vector<Eigen::Triplet<double>> strip;
    strip.reserve(H.nonZeros());
    for (int i = 0; i < N; ++i)
        for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(H, i); it; ++it)
            strip.emplace_back(frag[i], static_cast<int>(it.col()), it.value());
    Eigen::SparseMatrix<double> S(nfrag, nfrag);
    S.setFromTriplets(strip.begin(), strip.end());
    S_llt.compute(S);
    if (S_llt.info() != Eigen::Success) { why = "S = C G C^T is not positive definite"; return false; }
    if (want_dense_S_inverse) {
        const auto ts = std::chrono::steady_clock::now();
        // Columns of S^-1 are independent solves with the same factor: split them over the threads
        // (each column is computed by one thread in a fixed order, so the result does not depend on T).
        S_inv.resize(nfrag, nfrag);
        const int Ts = std::max(1, std::min(num_threads, nfrag / 64 + 1));
        auto cols = [&](int t) {
            const int c0 = static_cast<int>(static_cast<long long>(nfrag) * t / Ts);
            const int c1 = static_cast<int>(static_cast<long long>(nfrag) * (t + 1) / Ts);
            if (c1 <= c0) return;
            Matrix E = Matrix::Zero(nfrag, c1 - c0);
            for (int c = c0; c < c1; ++c) E(c, c - c0) = 1.0;
            S_inv.middleCols(c0, c1 - c0) = S_llt.solve(E);
        };
        if (Ts > 1) {
            std::vector<std::thread> th;
            for (int t = 1; t < Ts; ++t) th.emplace_back(cols, t);
            cols(0);
            for (auto& x : th) x.join();
        } else {
            cols(0);
        }
        sinv_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts).count();
    }
    return true;
}

int LocalInversePreconditioner::clampRowSums()
{
    // Row sums in column order (the same order as H), then G_ii += -s_i for s_i < 0. Row i only: the result of
    // a row does not depend on the other rows, hence not on the thread count (serial anyway) or the atom order.
    int changed = 0;
    for (int i = 0; i < natoms; ++i) {
        double sum = 0.0;
        double* diag = nullptr;
        for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(G, i); it; ++it) {
            sum += it.value();
            if (it.col() == i) diag = &it.valueRef();
        }
        if (sum < 0.0 && diag) { *diag -= sum; ++changed; }
    }
    clamped_rows = changed;
    return changed;
}

// ---------------------------------------------------------------------------
// Projected preconditioned CG (many-fragment EEQ). See the header for the maths.
// ---------------------------------------------------------------------------
Vector EEQSolver::solveWithProjectedPCG(
    const MatrixCRef& A_nn,
    const Vector& rhs_atoms,
    const MatrixCRef& C,
    const Vector& rhs_constraints,
    int natoms,
    int nfrag)
{
    // Claude Generated (Dec 2026, large-system profiling): stamps only while calculateFinalCharges
    // runs at verbosity >= 3 (m_p2prof_on); the wrapped lambdas below call the unchanged kernels.
    using ppclk = std::chrono::high_resolution_clock;
    const bool prof = m_p2prof_on;
    auto ppms = [](ppclk::time_point a, ppclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    struct PpcgTotal {
        bool on;
        EEQSolver::Phase2Profile& p;
        ppclk::time_point t0;
        ~PpcgTotal() { if (on) p.ppcg_total_ms += std::chrono::duration<double, std::milli>(ppclk::now() - t0).count(); }
    } ppcg_total{ prof, m_p2prof, prof ? ppclk::now() : ppclk::time_point{} };
    if (prof) m_p2prof.ppcg = true;
    auto t_pp_setup = ppcg_total.t0;

    // Fragment membership from the 0/1 constraint block.
    // Oct 2026: in Phase 2 the caller passes the atom -> fragment map it built the constraint rows
    // from (O(N)); otherwise it is read off the 0/1 constraint block (O(nfrag*N)). Same result.
    std::vector<int> frag(natoms, 0);
    std::vector<double> nfrag_atoms(nfrag, 0.0);
    if (m_ppcg_atom_frag && static_cast<int>(m_ppcg_atom_frag->size()) == natoms) {
        for (int j = 0; j < natoms; ++j) {
            const int f = (*m_ppcg_atom_frag)[j];
            if (f >= 0) { frag[j] = f; nfrag_atoms[f] += 1.0; }
        }
    } else {
        for (int f = 0; f < nfrag; ++f)
            for (int j = 0; j < natoms; ++j)
                if (C(f, j) != 0.0) { frag[j] = f; nfrag_atoms[f] += 1.0; }
    }
    for (int f = 0; f < nfrag; ++f)
        if (nfrag_atoms[f] == 0.0) return Vector();   // empty fragment: leave it to the direct solver

    // Jacobi preconditioner and its per-fragment sums (for the projected preconditioner).
    // Dec 2026 (H5): with the packed Phase-2 storage every read of A_nn goes through m_ppcg_packed.
    const PackedUpperBlocks* const PK = m_ppcg_packed;
    const Phase1Sparse* const SP = m_ppcg_sparse;   // B5 (Dec 2026): Phase 1 as constant + sparse
    const bool PKT = PK && m_ppcg_packed_tiles;   // P2-1 (Dec 2026): packed Phase-1 matrix, dense tile product
    Vector Minv;
    // C1 (Dec 2026): with FP32 storage the Jacobi diagonal is read from the FP32 matrix (it only steers the CG).
    const PackedUpperBlocks* const PKF = (PK && PK->fp32) ? PK : nullptr;
    // C2-2 (Dec 2026): -gfnff.eeq_matrix_free, no stored matrix: diagonal, local-inverse blocks and every CG product
    // from the build inputs (the same statements as the matrix build, so diagonal and blocks equal the stored path).
    const bool FREE = !PK && !SP && m_phase2_free_active && m_fp32_free_in.geometry && m_fp32_free_in.alpha && m_fp32_free_in.gam;
    constexpr double kTsqrt2piFree = 0.797884560802866;   // TSQRT2PI of calculateFinalCharges
    if (SP) {
        Minv = Eigen::Map<const Eigen::VectorXd>(SP->diag.data(), natoms).cwiseInverse();
    } else if (FREE) {
        Minv.resize(natoms);
        for (int i = 0; i < natoms; ++i)
            Minv(i) = m_fp32_free_in.gam[i] + kTsqrt2piFree / std::sqrt(m_fp32_free_in.alpha[i]);
        Minv = Minv.cwiseInverse();
    } else if (PKF) {
        Minv.resize(natoms);
        for (int i = 0; i < natoms; ++i) Minv(i) = static_cast<double>(PKF->rowf(i)[i]);
        Minv = Minv.cwiseInverse();
    } else if (PK) {
        Minv.resize(natoms);
        for (int i = 0; i < natoms; ++i) Minv(i) = PK->row(i)[i];
        Minv = Minv.cwiseInverse();
    } else {
        Minv = A_nn.diagonal().cwiseInverse();
    }
    // Q48 (Dec 19, 2026): revgfnff hook corrections of the thin path (null otherwise). Only the preconditioner and the
    // products change; the stopping rule is the same, so the converged charges are those of A + H.
    const Phase2HookOperator* const HK = m_ppcg_hook;
    if (HK)
        for (int i = 0; i < natoms; ++i) Minv(i) = 1.0 / (1.0 / Minv(i) + HK->element(i, i));
    std::vector<double> sM(nfrag, 0.0);
    for (int i = 0; i < natoms; ++i) sM[frag[i]] += Minv(i);

    // Oct 2026: local-inverse preconditioner (opt-in, Phase 2 only). Built, or reused while no
    // atom moved more than eeq_localinv_rebuild_bohr; a failed build is kept (ok = false) so the
    // next attempt waits for the same rebuild criterion instead of retrying every step.
    double build_ms_this_call = 0.0;
    const LocalInversePreconditioner* li = nullptr;
    const auto t_pp_li = prof ? ppclk::now() : ppclk::time_point{};
    if (prof) m_p2prof.ppcg_setup_ms += ppms(t_pp_setup, t_pp_li);
    if (m_ppcg_localinv && m_ppcg_geometry && m_ppcg_geometry->rows() == natoms) {
        const Matrix& X = *m_ppcg_geometry;
        // Q48: a different hook operator (pairs, contact components) also rebuilds the blocks
        const size_t hook_sig = HK ? (1u + HK->comp_frags.size() * 7919u + HK->bytes()) : 0u;
        bool rebuild = !m_localinv || m_localinv->natoms != natoms || m_localinv->nfrag != nfrag
            || m_localinv->frag != frag || m_localinv_rebuild <= 0.0 || hook_sig != m_localinv_hook_sig;
        m_localinv_hook_sig = hook_sig;
        if (!rebuild) {
            const double max_dr = (X - m_localinv->geometry).rowwise().norm().maxCoeff();
            rebuild = !(max_dr <= m_localinv_rebuild);
        }
        if (rebuild) {
            const double* a = (PK || FREE) ? nullptr : A_nn.data();
            const Eigen::Index lda = (PK || FREE) ? 0 : A_nn.outerStride();
            auto fill = [this, a, lda, PK, PKF, FREE, kTsqrt2piFree, HK](const std::vector<int>& idx, double* out) {
                const int n = static_cast<int>(idx.size());
                if (HK) {   // Q48: blocks of A + H; the base entries are added by the branches below
                    for (int c = 0; c < n; ++c)
                        for (int rr = c; rr < n; ++rr) out[static_cast<size_t>(c) * n + rr] = HK->element(idx[c], idx[rr]);
                }
                for (int c = 0; c < n; ++c) {
                    if (FREE) {   // C2-2 (Dec 2026): elements formed on the fly, equal to the stored FP64 values
                        const int ic = idx[c];
                        for (int rr = c; rr < n; ++rr)
                            out[static_cast<size_t>(c) * n + rr] = (HK ? out[static_cast<size_t>(c) * n + rr] : 0.0) + ((idx[rr] == ic)
                                ? m_fp32_free_in.gam[ic] + kTsqrt2piFree / std::sqrt(m_fp32_free_in.alpha[ic])
                                : phase2OffdiagFree(ic, idx[rr]));
                        continue;
                    }
                    if (PKF) {   // C1 (Dec 2026): blocks of the FP32 matrix (the matrix the CG multiplies with)
                        for (int rr = c; rr < n; ++rr) out[static_cast<size_t>(c) * n + rr] = (HK ? out[static_cast<size_t>(c) * n + rr] : 0.0) + PKF->atf(idx[c], idx[rr]);
                        continue;
                    }
                    if (PK) {   // Dec 2026 (H5): same values, read from the stored upper side
                        for (int rr = c; rr < n; ++rr) out[static_cast<size_t>(c) * n + rr] = (HK ? out[static_cast<size_t>(c) * n + rr] : 0.0) + PK->at(idx[c], idx[rr]);
                        continue;
                    }
                    const double* col = a + static_cast<size_t>(idx[c]) * lda;
                    for (int rr = c; rr < n; ++rr) out[static_cast<size_t>(c) * n + rr] = (HK ? out[static_cast<size_t>(c) * n + rr] : 0.0) + col[idx[rr]];
                }
            };
            // Claude Generated (Oct 2026): no sparse-Cholesky definiteness check (check_definite = false); the
            // guards of the CG below replace it.
            // Dec 2026: clamp_mode 1 repairs a build whose S is not positive definite, 2 (after one repair) clamps at once.
            m_localinv = buildLocalInverse(X, frag, nfrag, fill, m_localinv_radius, m_localinv_ext,
                                           m_ppcg_pool, m_ppcg_threads, false, false,
                                           m_localinv_clamp ? (m_localinv_clamp_sticky ? 2 : 1) : 0);
            if (prof) m_p2prof.localinv_rebuilt = true;
            build_ms_this_call = m_localinv->build_ms;
            m_localinv_build_ms_total += m_localinv->build_ms;
            if (m_localinv->ok && m_localinv->clamped) {
                m_localinv_clamp_sticky = true;
                ++m_localinv_clamps;
                CurcumaLogger::info(fmt::format("EEQ ppcg localinv: negative row sums of G compensated on the diagonal in {} of {} rows (clamp)",
                                                m_localinv->clamped_rows, natoms));
            }
            // Claude Generated (Dec 2026): diagnostic dump of the FIRST build of the process for the locality
            // analysis (scripts/localinv_locality/, docs/EEQ_LOCALINV_LOCALITY_2026-12.md). Off unless
            // -gfnff.dev_localinv_dump <path prefix> is set. Writes <prefix>.meta (text), .A (N*N doubles, column
            // major, Eh), .X (N*3 doubles, Bohr), .frag (N int32), .b (N doubles), .qfrag (nfrag doubles), .qlast (N
            // doubles, only with a warm start), .Gptr/.Gidx (int32), .Gval
            // (double) = G in CSR form. No numerical path depends on it.
            static std::atomic<bool> dump_done{ false };   // one dump per process, also with several solver instances in threads
            static const char* dump_prefix = curcuma::gfnff::devopt("dev_localinv_dump");
            if (dump_prefix && *dump_prefix && !dump_done.exchange(true)) {
                const std::string pre(dump_prefix);
                auto wr = [&pre](const char* ext, const void* p, size_t sz, size_t n) {
                    FILE* f = std::fopen((pre + ext).c_str(), "wb");
                    if (!f) { CurcumaLogger::warn(fmt::format("dev_localinv_dump: cannot write {}{}", pre, ext)); return false; }
                    const bool ok = !n || std::fwrite(p, sz, n, f) == n;
                    std::fclose(f);
                    if (!ok) CurcumaLogger::warn(fmt::format("dev_localinv_dump: short write to {}{}", pre, ext));
                    return ok;
                };
                FILE* fa = std::fopen((pre + ".A").c_str(), "wb");
                if (fa) {
                    bool ok = true;
                    for (int c = 0; c < natoms && ok; ++c)
                        ok = std::fwrite(a + static_cast<size_t>(c) * lda, sizeof(double), static_cast<size_t>(natoms), fa) == static_cast<size_t>(natoms);
                    std::fclose(fa);
                    if (!ok) CurcumaLogger::warn(fmt::format("dev_localinv_dump: short write to {}.A", pre));
                } else {
                    CurcumaLogger::warn(fmt::format("dev_localinv_dump: cannot write {}.A", pre));
                }
                const Matrix Xrm = X;   // N x 3, copied to a known layout
                std::vector<double> xs(static_cast<size_t>(natoms) * 3);
                for (int i = 0; i < natoms; ++i) for (int d = 0; d < 3; ++d) xs[3 * i + d] = Xrm(i, d);
                wr(".X", xs.data(), sizeof(double), xs.size());
                wr(".frag", frag.data(), sizeof(int), frag.size());
                wr(".b", rhs_atoms.data(), sizeof(double), static_cast<size_t>(natoms));
                wr(".qfrag", rhs_constraints.data(), sizeof(double), static_cast<size_t>(nfrag));   // fragment charges
                if (m_ppcg_last_q.size() == natoms)   // warm start of the CG (previous solve), shifted onto qfrag by the CG
                    wr(".qlast", m_ppcg_last_q.data(), sizeof(double), static_cast<size_t>(natoms));
                if (m_localinv->G.nonZeros() > 0) {
                    wr(".Gptr", m_localinv->G.outerIndexPtr(), sizeof(int), static_cast<size_t>(natoms) + 1);
                    wr(".Gidx", m_localinv->G.innerIndexPtr(), sizeof(int), static_cast<size_t>(m_localinv->G.nonZeros()));
                    wr(".Gval", m_localinv->G.valuePtr(), sizeof(double), static_cast<size_t>(m_localinv->G.nonZeros()));
                }
                FILE* fm = std::fopen((pre + ".meta").c_str(), "w");
                if (fm) {
                    std::fprintf(fm, "N %d\nnfrag %d\nradius_bohr %.17g\next_bohr %.17g\nok %d\nnnz %ld\nnnz_per_row %.6f\nmean_block %.3f\nbuild_ms %.3f\ntol %.17g\n",
                                 natoms, nfrag, m_localinv_radius, m_localinv_ext, m_localinv->ok ? 1 : 0,
                                 static_cast<long>(m_localinv->G.nonZeros()), m_localinv->nnz_per_row, m_localinv->mean_block,
                                 m_localinv->build_ms, m_ppcg_tol);
                    std::fclose(fm);
                }
            }
            if (m_localinv->ok) {
                ++m_localinv_builds;
            } else {
                ++m_localinv_build_failures;
                CurcumaLogger::warn(fmt::format("EEQ ppcg localinv: preconditioner rejected ({}), using diagonal Jacobi "
                                                "until the next rebuild (failures so far: {})",
                                                m_localinv->why, m_localinv_build_failures));
            }
        }
        if (m_localinv->ok) li = m_localinv.get();
    }
    if (prof) {
        t_pp_setup = ppclk::now();
        m_p2prof.localinv_ms += ppms(t_pp_li, t_pp_setup);
    }

    // Claude Generated (Oct 2026): symmetric threaded dense matvec y = A_nn * x. A_nn is symmetric (both
    // triangles are stored, see the matrix assembly), so only the blocks (I,J), J >= I, of FIXED
    // kPpcgMatvecBlockRows x kPpcgMatvecBlockRows tiles are read (half the memory traffic of the full
    // product) and each tile gives two contributions:  y_I += A_IJ x_J  and  y_J += A_IJ^T x_I.
    // Reproducibility without atomics: block row I is processed by exactly one thread (dynamic work
    // counter, the tiles per row differ) and writes (a) own_I = sum_{J>=I} A_IJ x_J, J ascending, and
    // (b) the transposed contributions A_IJ^T x_I into its own private slice tpart_I of length N. After a
    // barrier, y_J = own_J + sum_{I<J} tpart_I[J] is summed with I ascending. Both the tile shapes and
    // every summation order are independent of the thread count (also T = 1 runs the same code), so the
    // result is bitwise identical for all -threads; it differs from a plain row-wise product by rounding.
    // -gfnff.dev_ppcg_matvec_block=<rows> overrides the block size (measurement hook, changes rounding by ulp).
    const int matvec_block = ppcgMatvecBlock();
    const int mv_nblocks = (natoms + matvec_block - 1) / matvec_block;
    // Dec 2026 (H7a): column-major, so column I (block row I's private slice) is contiguous; with the row-major
    // Matrix every tile wrote y with stride nb and threads on neighbouring block rows shared cache lines. Same values.
    Eigen::MatrixXd mv_tpart;        // column I: transposed contributions of block row I (rows >= I*block used)
    Vector mv_own;                   // own_I per block row
    if (natoms > 0 && !SP) {   // B5: the sparse product needs no tile scratch (N^2/block doubles)
        mv_tpart.resize(natoms, mv_nblocks);
        mv_own.resize(natoms);
    }
    if (prof) {
        m_p2prof.matvec_scratch_bytes = static_cast<size_t>(mv_tpart.size() + mv_own.size()) * sizeof(double);
        m_p2prof.ppcg_setup_ms += ppms(t_pp_setup, ppclk::now());
    }
    // Runs fn(t) for t = 0..T-1 on the pool (or std::thread fallback) and waits; T = 1 runs it inline.
    auto run_team = [&](int T, const std::function<void(int)>& fn) {
        if (T <= 1) { fn(0); return; }
        if (m_ppcg_pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t) futures.push_back(m_ppcg_pool->enqueue([&fn](int tt, int) { fn(tt); }, t, T));
            fn(0);
            for (auto& f : futures) f.get();
        } else {
            std::vector<std::thread> threads;
            for (int t = 1; t < T; ++t) threads.emplace_back(fn, t);
            fn(0);
            for (auto& th : threads) th.join();
        }
    };
    auto matvec_kernel = [&](const Vector& x, Vector& y) {
        const int nb = mv_nblocks;
        const int T = std::max(1, std::min(m_ppcg_threads, nb));
        std::atomic<int> next_row(0);
        run_team(T, [&](int) {
            for (int I = next_row.fetch_add(1); I < nb; I = next_row.fetch_add(1)) {
                const int i0 = I * matvec_block;
                const int ni = std::min(matvec_block, natoms - i0);
                auto xi = x.segment(i0, ni);
                auto own = mv_own.segment(i0, ni);
                if (PKT) {
                    // Claude Generated (Dec 2026, P2-1): packed Phase-1 matrix. The tiles of the full-matrix branch
                    // below as views into block row I (the H5 form before H7b): same tile shapes, same kernels, and
                    // every element keeps its address modulo 64 bytes (PackedUpperBlocks::layout), so the product is
                    // bitwise the one with the full matrix.
                    using PackedTile = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>,
                                                  0, Eigen::OuterStride<>>;
                    const double* rp = PK->row(i0);
                    const Eigen::Index st = static_cast<Eigen::Index>(PK->stride[I]);
                    own.noalias() = PackedTile(rp + i0, ni, ni, Eigen::OuterStride<>(st)) * xi;
                    for (int J = I + 1; J < nb; ++J) {
                        const int j0 = J * matvec_block;
                        const int nj = std::min(matvec_block, natoms - j0);
                        const PackedTile blk(rp + j0, ni, nj, Eigen::OuterStride<>(st));
                        own.noalias() += blk * x.segment(j0, nj);
                        mv_tpart.col(I).segment(j0, nj).noalias() = blk.transpose() * xi;
                    }
                    continue;
                }
                if (PK) {
                    // Dec 2026 (H5): the same tiles as views into the packed block row I (stride PK->stride[I];
                    // every element keeps its address modulo 64 bytes, see PackedUpperBlocks).
                    // Dec 2026 (H7b): one streaming pass per stored row (ppcgRowFused) instead of two dgemv calls per
                    // tile; gate class B (another, fixed summation order; thread-count independent as before).
                    const double* rp = PK->row(i0);
                    const size_t st = PK->stride[I];
                    const int j1 = i0 + ni;                       // first column of the tiles J > I
                    const int nr = natoms - j1;
                    double* tcol = mv_tpart.col(I).data() + j1;   // contiguous (column-major, H7a)
                    std::fill(tcol, tcol + nr, 0.0);
                    for (int i = 0; i < ni; ++i)
                        mv_own(i0 + i) = ppcgRowFused(rp + static_cast<size_t>(i) * st + i0, ni, nr, x.data() + i0, x(i0 + i), tcol);
                    continue;
                }
                own.noalias() = A_nn.block(i0, i0, ni, ni) * xi;
                for (int J = I + 1; J < nb; ++J) {
                    const int j0 = J * matvec_block;
                    const int nj = std::min(matvec_block, natoms - j0);
                    const auto blk = A_nn.block(i0, j0, ni, nj);
                    own.noalias() += blk * x.segment(j0, nj);
                    mv_tpart.col(I).segment(j0, nj).noalias() = blk.transpose() * xi;
                }
            }
        });
        std::atomic<int> next_col(0);
        run_team(T, [&](int) {
            for (int J = next_col.fetch_add(1); J < nb; J = next_col.fetch_add(1)) {
                const int j0 = J * matvec_block;
                const int nj = std::min(matvec_block, natoms - j0);
                auto yj = y.segment(j0, nj);
                yj = mv_own.segment(j0, nj);
                for (int I = 0; I < J; ++I) yj += mv_tpart.col(I).segment(j0, nj);
            }
        });
    };
    // Claude Generated (Dec 2026, C1): the same product on the FP32 storage (-gfnff.eeq_fp32): same block rows, tiles,
    // lane order and column reduction as matvec_kernel, FP32 rows widened to FP64 (ppcgRowFusedF32). A separate lambda,
    // so the code of matvec_kernel (FP64 path) stays as before.
    auto matvec_kernel_f32 = [&](const Vector& x, Vector& y) {
        const int nb = mv_nblocks;
        const int T = std::max(1, std::min(m_ppcg_threads, nb));
        std::atomic<int> next_row(0);
        run_team(T, [&](int) {
            for (int I = next_row.fetch_add(1); I < nb; I = next_row.fetch_add(1)) {
                const int i0 = I * matvec_block;
                const int ni = std::min(matvec_block, natoms - i0);
                const float* rp = PKF->rowf(i0);
                const size_t st = PKF->stride[I];
                const int j1 = i0 + ni;
                const int nr = natoms - j1;
                double* tcol = mv_tpart.col(I).data() + j1;
                std::fill(tcol, tcol + nr, 0.0);
                for (int i = 0; i < ni; ++i)
                    mv_own(i0 + i) = ppcgRowFusedF32(rp + static_cast<size_t>(i) * st + i0, ni, nr, x.data() + i0, x(i0 + i), tcol);
            }
        });
        std::atomic<int> next_col(0);
        run_team(T, [&](int) {
            for (int J = next_col.fetch_add(1); J < nb; J = next_col.fetch_add(1)) {
                const int j0 = J * matvec_block;
                const int nj = std::min(matvec_block, natoms - j0);
                auto yj = y.segment(j0, nj);
                yj = mv_own.segment(j0, nj);
                for (int I = 0; I < J; ++I) yj += mv_tpart.col(I).segment(j0, nj);
            }
        });
    };
    // C1 (Dec 2026): measurement variant 4 of -gfnff.eeq_fp32 runs every CG product matrix-free in FP64 (matvec_free below)
    std::function<void(const Vector&, Vector&)> free_all;
    // Claude Generated (Dec 2026, B5): y = c (sum x - x_i) + d_i x_i + sum_j S_ij x_j. Every row is summed by one thread
    // in CSR order, the sum over x serially: the result does not depend on the thread count.
    auto matvec_sparse = [&](const Vector& x, Vector& y) {
        double sx = 0.0;
        for (int i = 0; i < natoms; ++i) sx += x(i);
        constexpr int kRows = 2048;
        const int nchunk = (natoms + kRows - 1) / kRows;
        std::atomic<int> next(0);
        run_team(std::max(1, std::min(m_ppcg_threads, nchunk)), [&](int) {
            for (int b = next.fetch_add(1); b < nchunk; b = next.fetch_add(1)) {
                const int i1 = std::min(natoms, (b + 1) * kRows);
                for (int i = b * kRows; i < i1; ++i) {
                    double acc = SP->c * (sx - x(i)) + SP->diag[i] * x(i);
                    for (size_t k = SP->rowptr[i]; k < SP->rowptr[i + 1]; ++k) acc += SP->val[k] * x(SP->col[k]);
                    y(i) = acc;
                }
            }
        });
    };
    auto matvec_any = [&](const Vector& x, Vector& y) {
        if (SP) { matvec_sparse(x, y); return; }
        if (free_all) { free_all(x, y); return; }   // matvec_free adds the hook part itself
        if (PKF) matvec_kernel_f32(x, y);
        else matvec_kernel(x, y);
        if (HK) HK->apply(x, y);   // Q48
    };
    auto matvec = [&](const Vector& x, Vector& y) {   // Dec 2026: timing wrapper (verbosity 3)
        if (!prof) { matvec_any(x, y); return; }
        const auto t = ppclk::now();
        matvec_any(x, y);
        m_p2prof.matvec_ms += ppms(t, ppclk::now());
        ++m_p2prof.n_matvec;
    };

    // Claude Generated (Dec 2026, C1): matrix-free FP64 product y = A x for -gfnff.eeq_fp32 (variants 2 and 3): the
    // elements are formed on the fly from the build inputs (m_fp32_free_in: coordinates, alpha, gam, cutoff, far
    // field), the FP64 matrix is never stored. Same block rows, lane order and column reduction as matvec_kernel,
    // so the result is independent of the thread count. Cost: N^2/2 distances, sqrt and divisions (erf only inside
    // the exact far-field radius).
    const bool fp32_mode = PKF != nullptr;
    const bool fp32_free_cg = fp32_mode && m_fp32_variant == 4 && m_fp32_free_in.geometry && m_fp32_free_in.alpha;
    const bool fp32_refine = fp32_mode && (m_fp32_variant == 2 || m_fp32_variant == 3) && m_fp32_free_in.geometry && m_fp32_free_in.alpha;
    std::vector<double> fx, fy, fz;
    if (fp32_refine || fp32_free_cg || FREE) {
        const double* g = m_fp32_free_in.geometry->data();   // RowMajor N x 3
        fx.resize(natoms + 8, 0.0); fy.resize(natoms + 8, 0.0); fz.resize(natoms + 8, 0.0);
        for (int i = 0; i < natoms; ++i) { fx[i] = g[3 * static_cast<size_t>(i)]; fy[i] = g[3 * static_cast<size_t>(i) + 1]; fz[i] = g[3 * static_cast<size_t>(i) + 2]; }
    }
    int free_used = 0;
    auto matvec_free = [&](const Vector& x, Vector& y) {
        const auto tf = std::chrono::steady_clock::now();
        const int nb = mv_nblocks;
        const int T = std::max(1, std::min(m_ppcg_threads, nb));
        const double* alpha = m_fp32_free_in.alpha;
        const double* gam = m_fp32_free_in.gam;
        const double cutoff_sq = m_fp32_free_in.cutoff_sq;
        const bool farfield = m_fp32_free_in.farfield;
        constexpr double kTsqrt2pi = 0.797884560802866;   // TSQRT2PI of calculateFinalCharges
        std::atomic<int> next_row(0);
        run_team(T, [&](int) {
            for (int I = next_row.fetch_add(1); I < nb; I = next_row.fetch_add(1)) {
                const int i0 = I * matvec_block;
                const int ni = std::min(matvec_block, natoms - i0);
                const int j1 = i0 + ni;
                const int nr = natoms - j1;
                double* tcol = mv_tpart.col(I).data() + j1;
                std::fill(tcol, tcol + nr, 0.0);
                for (int i = i0; i < j1; ++i)
                    mv_own(i) = phase2FreeRowFused(i, i0, ni, nr, fx.data(), fy.data(), fz.data(), alpha,
                                                   gam[i] + kTsqrt2pi / std::sqrt(alpha[i]), cutoff_sq, farfield,
                                                   x.data() + i0, x(i), tcol);
            }
        });
        std::atomic<int> next_col(0);
        run_team(T, [&](int) {
            for (int J = next_col.fetch_add(1); J < nb; J = next_col.fetch_add(1)) {
                const int j0 = J * matvec_block;
                const int nj = std::min(matvec_block, natoms - j0);
                auto yj = y.segment(j0, nj);
                yj = mv_own.segment(j0, nj);
                for (int I = 0; I < J; ++I) yj += mv_tpart.col(I).segment(j0, nj);
            }
        });
        if (HK) HK->apply(x, y);   // Q48: also the FP64 restarts of eeq_fp32 see A + H
        ++free_used;
        ++m_fp32_free_matvecs;
        m_fp32_free_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tf).count();
    };
    if (fp32_free_cg || FREE) free_all = matvec_free;   // C2-2 (Dec 2026): FREE = -gfnff.eeq_matrix_free

    std::vector<double> s(nfrag);
    // P v = v - C^T (C C^T)^{-1} C v : subtract the per-fragment mean.
    auto project_kernel = [&](Vector& v) {
        std::fill(s.begin(), s.end(), 0.0);
        for (int i = 0; i < natoms; ++i) s[frag[i]] += v(i);
        for (int i = 0; i < natoms; ++i) v(i) -= s[frag[i]] / nfrag_atoms[frag[i]];
    };
    auto project = [&](Vector& v) {   // Dec 2026: timing wrapper (verbosity 3)
        if (!prof) { project_kernel(v); return; }
        const auto t = ppclk::now();
        project_kernel(v);
        m_p2prof.project_ms += ppms(t, ppclk::now());
    };
    // Jacobi: z = M^{-1} r - M^{-1} C^T mu with mu = (C M^{-1} C^T)^{-1} C M^{-1} r, so that C z = 0.
    // localinv: the same constraint preconditioner with M^{-1} = G (see LocalInversePreconditioner).
    Vector t_frag(nfrag);
    auto precondition_kernel = [&](const LocalInversePreconditioner* pc, const Vector& r, Vector& z) {
        if (pc) { pc->apply(r, z, t_frag); return; }
        z = Minv.cwiseProduct(r);
        std::fill(s.begin(), s.end(), 0.0);
        for (int i = 0; i < natoms; ++i) s[frag[i]] += z(i);
        for (int i = 0; i < natoms; ++i) z(i) -= Minv(i) * s[frag[i]] / sM[frag[i]];
    };
    auto precondition = [&](const LocalInversePreconditioner* pc, const Vector& r, Vector& z) {   // Dec 2026: timing wrapper
        if (!prof) { precondition_kernel(pc, r, z); return; }
        const auto t = ppclk::now();
        precondition_kernel(pc, r, z);
        m_p2prof.precond_ms += ppms(t, ppclk::now());
        ++m_p2prof.n_precond;
    };

    // Claude Generated (Nov 15, 2026, CPU thread scaling): no OpenMP team inside the CG. dispatchSolve() raises the
    // OpenMP thread count to -threads (ScopedBlasThreads, for the LAPACK solvers), so the Eigen sparse product
    // G * r in LocalInversePreconditioner::apply() opened a team of that size at every iteration; its threads then
    // spin-wait (libgomp default) while the pool workers run the next matvec, i.e. 2T busy threads. At -threads 32
    // the solve took 60-80 ms instead of 1-3 ms (1296 waters, docs/CPU_THREAD_SCALING.md). The sparse product
    // computes each row by one thread in a fixed order, so the serial product is bitwise the same.
    curcuma::ScopedBlasThreads no_omp_team_in_cg(1);
    const double tol_abs = m_ppcg_tol * (rhs_atoms.norm() + 1.0);
    Vector q(natoms), r(natoms), z(natoms), p(natoms), Ap(natoms);
    double r_norm = 0.0;
    int iters = 0;
    bool converged = false;

    // Claude Generated (Dec 2026, H8): start vector of the Phase-2 solve extrapolated from the converged charges of
    // the last steps (eeq_extrapolation aspc | gauss, curcuma::extrapolation::weights, sum of weights 1). Guards in
    // ppcgExtrapolatedStart(); an empty vector keeps the start used before (previous charges or zero). The stopping
    // test (eeq_ppcg_tol) is unchanged, so the converged charges differ only within the solver tolerance.
    const bool h8_phase2 = m_eeq_extrapolation != "none" && m_ppcg_geometry && m_ppcg_geometry->rows() == natoms;
    if (m_eeq_extrapolation != "none" && !h8_phase2 && !m_ppcg_q_hist.empty())
        clearPpcgHistory();   // a Phase-1 solve in between: the history no longer precedes this solve
    double h8_step = 0.0;
    const char* h8_reason = "";
    const Vector h8_start = h8_phase2 ? ppcgExtrapolatedStart(*m_ppcg_geometry, frag, h8_step, h8_reason) : Vector();
    const bool h8_used = h8_start.size() == natoms;
    double h8_r0 = -1.0;   // residual norm of the start (diagnostic line only)

    // One CG run; returns false only when the local inverse showed indefiniteness (rz <= 0 or
    // pAp <= 0), in which case the caller restarts the whole solve with Jacobi.
    auto run_cg = [&](const LocalInversePreconditioner* pc) -> bool {
        // Feasible start: previous charges (warm start) or zero, shifted per fragment onto qfrag.
        // H8: or the extrapolated charges (eeq_extrapolation), shifted the same way.
        q = h8_used ? h8_start : (m_ppcg_last_q.size() == natoms) ? m_ppcg_last_q : Vector::Zero(natoms);
        std::fill(s.begin(), s.end(), 0.0);
        for (int i = 0; i < natoms; ++i) s[frag[i]] += q(i);
        for (int i = 0; i < natoms; ++i) q(i) += (rhs_constraints(frag[i]) - s[frag[i]]) / nfrag_atoms[frag[i]];
        matvec(q, Ap);
        r = rhs_atoms - Ap;
        project(r);
        precondition(pc, r, z);
        p = z;
        double rz = r.dot(z);
        r_norm = r.norm();
        iters = 0;
        if (h8_r0 < 0.0) h8_r0 = r_norm;   // H8 diagnostic (first start of this solve)
        converged = (r_norm <= tol_abs);
        if (pc && !converged && !(rz > 0.0)) return false;
        while (!converged && iters < m_ppcg_max_iter) {
            matvec(p, Ap);                           // dense matvec: the only O(N^2) step per iteration
            const double pAp = p.dot(Ap);
            if (!(pAp > 0.0)) {                      // lost positive definiteness on the tangent space
                if (pc) return false;
                break;
            }
            const double alpha = rz / pAp;
            q += alpha * p;
            r -= alpha * Ap;
            project(r);                              // keeps the residual in the tangent space
            ++iters;
            r_norm = r.norm();
            if (r_norm <= tol_abs) { converged = true; break; }
            precondition(pc, r, z);
            const double rz_new = r.dot(z);
            if (pc && !(rz_new > 0.0)) return false;
            p = z + (rz_new / rz) * p;
            rz = rz_new;
        }
        return true;
    };
    // Claude Generated (Dec 2026, C1): -gfnff.eeq_fp32 variants 2/3 (defect correction, as the CUDA solver): FP32-matrix
    // CG rounds end at max(tol, rho |r_start|) (variant 3: rho = 0), then the true residual b - A q is formed with the
    // matrix-free FP64 product and the CG restarts from it until |P r| <= tol. After m_fp32_max_free FP64 products a
    // round that reaches tol is accepted without a further check (variant 2 with cap 1 = "V2m1", the default).
    // Variant 1 runs run_cg on the FP32 matrix (charges of the rounded matrix). Same guards as run_cg.
    int rounds = 0;
    auto exact_restart = [&](const LocalInversePreconditioner* pc, double& rz) {
        matvec_free(q, Ap);
        r = rhs_atoms - Ap;
        project(r);
        precondition(pc, r, z);
        p = z;
        rz = r.dot(z);
        r_norm = r.norm();
    };
    auto run_cg_fp32 = [&](const LocalInversePreconditioner* pc) -> bool {
        const double rho = (m_fp32_variant == 2) ? m_fp32_rho : 0.0;
        const auto cap_reached = [&] { return m_fp32_max_free > 0 && free_used >= m_fp32_max_free; };
        free_used = 0;
        rounds = 1;
        q = h8_used ? h8_start : (m_ppcg_last_q.size() == natoms) ? m_ppcg_last_q : Vector::Zero(natoms);   // H8 as run_cg
        std::fill(s.begin(), s.end(), 0.0);
        for (int i = 0; i < natoms; ++i) s[frag[i]] += q(i);
        for (int i = 0; i < natoms; ++i) q(i) += (rhs_constraints(frag[i]) - s[frag[i]]) / nfrag_atoms[frag[i]];
        matvec(q, Ap);                               // start residual on the FP32 matrix
        r = rhs_atoms - Ap;
        project(r);
        precondition(pc, r, z);
        p = z;
        double rz = r.dot(z);
        r_norm = r.norm();
        iters = 0;
        if (h8_r0 < 0.0) h8_r0 = r_norm;   // H8 diagnostic (first start of this solve)
        converged = (r_norm <= tol_abs);
        double round_tol = std::max(tol_abs, rho * r_norm);
        if (converged) {                             // warm start within tol on FP32: accept only after the FP64 check
            exact_restart(pc, rz);
            converged = (r_norm <= tol_abs);
            round_tol = cap_reached() ? tol_abs : std::max(tol_abs, rho * r_norm);
        }
        if (pc && !converged && !(rz > 0.0)) return false;
        while (!converged && iters < m_ppcg_max_iter) {
            matvec(p, Ap);
            const double pAp = p.dot(Ap);
            if (!(pAp > 0.0)) {
                if (pc) return false;
                break;
            }
            const double alpha = rz / pAp;
            q += alpha * p;
            r -= alpha * Ap;
            project(r);
            ++iters;
            r_norm = r.norm();
            if (r_norm <= round_tol) {
                if (cap_reached() && r_norm <= tol_abs) { converged = true; break; }
                if (++rounds > 12) break;
                exact_restart(pc, rz);
                if (r_norm <= tol_abs) { converged = true; break; }
                if (pc && !(rz > 0.0)) return false;
                round_tol = cap_reached() ? tol_abs : std::max(tol_abs, rho * r_norm);
                continue;
            }
            precondition(pc, r, z);
            const double rz_new = r.dot(z);
            if (pc && !(rz_new > 0.0)) return false;
            p = z + (rz_new / rz) * p;
            rz = rz_new;
        }
        return true;
    };
    auto run_solve = [&](const LocalInversePreconditioner* pc) -> bool { return fp32_refine ? run_cg_fp32(pc) : run_cg(pc); };
    int iters_discarded = 0;
    // Claude Generated (Oct 2026): guards that replace the definiteness check of the build (see buildLocalInverse).
    // A local inverse is dropped for Jacobi (until the next rebuild) when (a) the CG sees rz <= 0 or pAp <= 0,
    // (b) it does not converge within eeq_ppcg_max_iter, or (c) after the FIRST converged solve with a new build
    // the true projected residual |P(b - A q)| exceeds kTrueResidualFactor x tol (one extra dense matvec per
    // build). (c) catches a recurrence residual that drifted from the true one, which an indefinite G could cause
    // without ever producing rz <= 0. The solve is then repeated with Jacobi from the same start.
    // Dec 2026: before that, a G that failed (a), (b) or (c) gets one repair by the row-sum clamp (see the header).
    constexpr double kTrueResidualFactor = 10.0;
    double true_res_ratio = -1.0;
    // One CG attempt with pc; returns the reason of a failed guard, nullptr when the solve is usable.
    auto attempt = [&](const LocalInversePreconditioner* pc) -> const char* {
        if (!run_solve(pc)) return "indefinite in the CG (rz <= 0 or pAp <= 0)";
        if (pc && !converged) return "no convergence with the local inverse";
        if (pc && !m_localinv->verified) {
            // C1 (Dec 2026): variants 2/3 check the FP64 residual (matrix-free); the FP32 matrix differs from A by
            // |A - A32| |q| > tol, so the FP32 product would reject every build. Variant 1 checks its own (FP32) system.
            if (fp32_refine) matvec_free(q, Ap);
            else matvec(q, Ap);
            Vector r_true = rhs_atoms - Ap;
            project(r_true);
            true_res_ratio = r_true.norm() / tol_abs;
            static const bool test_true_res_fail = [] { const char* e = curcuma::gfnff::devopt("dev_localinv_test_indefinite"); return e && std::atoi(e) == 3; }();
            if (test_true_res_fail) true_res_ratio = 1e30;   // test hook, see buildLocalInverse
            if (true_res_ratio <= kTrueResidualFactor) m_localinv->verified = true;
            else return "true residual above the tolerance after the first solve";
        }
        return nullptr;
    };
    const char* li_failure = attempt(li);
    if (li_failure && li && m_localinv_clamp && !m_localinv->clamped) {
        const int nclamp = m_localinv->clampRowSums();
        std::string why;
        if (nclamp > 0 && m_localinv->factorise(m_ppcg_threads, false, why)) {
            iters_discarded += iters;
            m_localinv->clamped = true;
            m_localinv->verified = false;      // the true residual is checked again for the repaired G
            m_localinv_clamp_sticky = true;
            ++m_localinv_clamps;
            CurcumaLogger::info(fmt::format("EEQ ppcg localinv: {} ({} iterations); negative row sums of G compensated in {} of {} rows, solve repeated",
                                            li_failure, iters, nclamp, natoms));
            true_res_ratio = -1.0;
            li_failure = attempt(li);
        }
    }
    if (li_failure) {
        // Never continue with an M that failed a guard: drop it, redo with Jacobi.
        iters_discarded += iters;
        ++m_localinv_runtime_fallbacks;
        CurcumaLogger::warn(fmt::format("EEQ ppcg localinv: preconditioner unusable ({}) after {} iterations, "
                                        "solve repeated with diagonal Jacobi (fallbacks so far: {})",
                                        li_failure, iters, m_localinv_runtime_fallbacks));
        m_localinv->ok = false;
        m_localinv->why = li_failure;
        li = nullptr;
        run_solve(nullptr);
    }
    m_pcg_total_calls++;
    m_pcg_total_iters += iters + iters_discarded;
    if (prof) {
        m_p2prof.iters += iters;
        m_p2prof.iters_discarded += iters_discarded;
    }
    // Claude Generated (Oct 2026): -gfnff.dev_ppcg_iters=1 prints the iteration count of every solve, also in MD
    // (the verbosity of the solver is fixed at construction); same variable and format as the GPU solver.
    static const bool print_iters = [] { const char* e = curcuma::gfnff::devopt("dev_ppcg_iters"); return e && *e && *e != '0'; }();
    if (print_iters && FREE)   // C2-2 (Dec 2026): one extra line, the FP64 lines below are unchanged
        fprintf(stderr, "PPCG-FREE N=%d matrix_free_matvecs=%d free_ms_total=%.1f\n", natoms, free_used, m_fp32_free_ms);
    if (print_iters && fp32_mode)   // C1 (Dec 2026): one extra line, the FP64 lines below are unchanged
        fprintf(stderr, "PPCG-FP32 N=%d variant=%d rounds=%d fp64_free_matvecs=%d free_ms_total=%.1f\n", natoms,
                (fp32_refine || fp32_free_cg) ? m_fp32_variant : 1, fp32_refine ? rounds : 0, free_used, m_fp32_free_ms);
    if (print_iters) {
        if (m_ppcg_localinv)
            fprintf(stderr, "PPCG N=%d nfrag=%d iters=%d converged=%d |r|=%.3e precond=%s build_ms=%.1f blocks_ms=%.1f check_ms=%.1f discarded=%d nnz_row=%.1f block=%.0f true_res/tol=%.3g clamped=%d\n",
                    natoms, nfrag, iters, converged ? 1 : 0, r_norm, li ? "localinv" : "diag", build_ms_this_call,
                    build_ms_this_call > 0 ? m_localinv->blocks_ms : 0.0, build_ms_this_call > 0 ? m_localinv->check_ms : 0.0,
                    iters_discarded, li ? li->nnz_per_row : 0.0, li ? li->mean_block : 0.0, true_res_ratio, (li && li->clamped) ? 1 : 0);
        else
            fprintf(stderr, "PPCG N=%d nfrag=%d iters=%d converged=%d |r|=%.3e\n", natoms, nfrag, iters, converged ? 1 : 0, r_norm);
    }
    // H8 (Dec 2026): -gfnff.dev_ppcg_iters=1 adds one line per Phase-2 solve (the lines above are unchanged): start
    // used, residual of the start over the tolerance, history length, guard reason (mode=none: the plain start).
    if (print_iters && m_ppcg_geometry && m_ppcg_geometry->rows() == natoms)
        fprintf(stderr, "EEQ-PPCG-START mode=%s used=%d r0/tol=%.3e iters=%d hist=%d step=%.4e reason=%s\n",
                m_eeq_extrapolation.c_str(), h8_used ? 1 : 0, h8_r0 / tol_abs, iters + iters_discarded,
                static_cast<int>(m_ppcg_q_hist.size()), h8_step, h8_reason);
    if (h8_phase2) {
        // H8: record the converged charges; a solve that did not converge, or an extrapolated start that needed
        // more than 2 iterations above the previous solve, restarts the history (next start = previous charges).
        const int it_all = iters + iters_discarded;
        const bool slower = h8_used && m_ppcg_hist_last_iters >= 0 && it_all > m_ppcg_hist_last_iters + 2;
        if (!converged || slower) {
            if (slower) ++m_ppcg_extrap_resets;
            clearPpcgHistory();
        }
        if (converged) {
            m_ppcg_q_hist.push_front(q);
            m_ppcg_hist_geom = *m_ppcg_geometry;
            m_ppcg_hist_frag = frag;
            m_ppcg_hist_step = m_ppcg_q_hist.size() >= 2 ? h8_step : 0.0;
            m_ppcg_hist_last_iters = it_all;
            const int maxlen = (m_eeq_extrapolation == "aspc") ? std::max(m_eeq_extrap_order + 2, 2)
                                                               : std::min(2 * m_eeq_extrap_order + 2, 10);
            while (static_cast<int>(m_ppcg_q_hist.size()) > maxlen) m_ppcg_q_hist.pop_back();
        }
        if (h8_used) ++m_ppcg_extrap_count;
    }
    if (!converged) {
        m_pcg_nonconv_calls++;
        if (r_norm > m_pcg_worst_residual) m_pcg_worst_residual = r_norm;
        return Vector();
    }
    if (m_verbosity >= 2)
        CurcumaLogger::info(fmt::format("[EEQ] projected PCG converged in {} iterations (|Pr|={:.2e}, nfrag={})",
                                        iters, r_norm, nfrag));
    m_ppcg_last_q = q;
    return q;
}

// Claude Generated (Dec 2026, H8): start vector of the Phase-2 projected PCG from the converged charges of the last
// steps, q0 = sum_j w_j q_(n-1-j) with the weights of curcuma::extrapolation::weights (aspc: Kolafa, J. Comput. Chem.
// 25, 335 (2004); gauss: least-squares polynomial), sum w_j = 1, so every fragment charge of the history is kept (the
// caller projects onto the constraints anyway). Guards, each clears the history and returns an empty vector (start =
// previous charges, the behaviour without the switch):
//  - other atom count or atom -> fragment map than the history (setMolecule, topology change);
//  - any atom moved more than eeq_extrapolation_max_step_bohr since the newest history entry (independent geometries:
//    a new -sp structure, conformer scans, a restart);
//  - irregular step: |x_n - x_(n-1)| outside [0.5, 2] x the previous step (optimiser line search or back-step; the
//    weights assume equal steps).
Vector EEQSolver::ppcgExtrapolatedStart(const Matrix& X, const std::vector<int>& frag, double& step, const char*& reason)
{
    step = 0.0;
    reason = "nohist";
    if (m_ppcg_q_hist.empty()) return Vector();
    const int natoms = static_cast<int>(X.rows());
    if (m_ppcg_hist_geom.rows() != natoms || m_ppcg_hist_geom.cols() != X.cols() || m_ppcg_hist_frag != frag
        || m_ppcg_q_hist.front().size() != natoms) {
        reason = "system";
        ++m_ppcg_extrap_resets;
        clearPpcgHistory();
        return Vector();
    }
    const Matrix d = X - m_ppcg_hist_geom;
    const double max_dr = d.rowwise().norm().maxCoeff();
    step = d.norm();
    if (!(max_dr <= m_eeq_extrap_max_step)) {
        reason = "jump";
        ++m_ppcg_extrap_resets;
        clearPpcgHistory();
        step = 0.0;
        return Vector();
    }
    if (m_ppcg_hist_step > 0.0 && (step > 2.0 * m_ppcg_hist_step || step < 0.5 * m_ppcg_hist_step)) {
        reason = "irregular";
        ++m_ppcg_extrap_resets;
        clearPpcgHistory();
        step = 0.0;
        return Vector();
    }
    const Eigen::VectorXd w = curcuma::extrapolation::weights(m_eeq_extrapolation, m_eeq_extrap_order,
                                                              static_cast<int>(m_ppcg_q_hist.size()));
    if (w.size() < 2) { reason = "short"; return Vector(); }
    Vector q0 = Vector::Zero(natoms);
    for (int j = 0; j < w.size(); ++j) q0.noalias() += w(j) * m_ppcg_q_hist[j];
    if (!q0.allFinite()) { reason = "nonfinite"; return Vector(); }
    if (!m_eeq_extrap_cited) {
        m_eeq_extrap_cited = true;
        CurcumaLogger::citation(m_eeq_extrapolation == "aspc" ? "aspc" : "density_extrapolation");
    }
    reason = "ok";
    return q0;
}

Vector EEQSolver::solveWithSchurCholesky(
    const MatrixCRef& A_nn,
    const Vector& rhs_atoms,
    const MatrixCRef& C,
    const Vector& rhs_constraints,
    int natoms,
    int nfrag)
{
    // WP-EEQ-Cache (May 2026, fix May 2026): Skip O(N^3/6) Cholesky factorization
    // when geometry displacement since last factorization is below m_refactor_eps.
    //
    // Contract: m_pending_geometry / m_pending_cn are populated only by Phase 2
    // (calculateFinalCharges). Phase 1 (calculateTopologyCharges) reaches this
    // function with empty pending buffers — in that case we must solve locally and
    // leave the cache untouched, otherwise Phase 2 would later subtract a 0xN matrix
    // from an NxN one and segfault.
    //
    // m_refactor_eps <= 0 disables the cache entirely (every call refactors —
    // bit-identical to pre-WP behavior).

    // BUGFIX (Jun 2026): the cache key is geometry + CN only, but the factorized matrix is
    // A_nn(geometry,CN) + B(reaction field). With implicit solvation B changes (self-consistent
    // reaction field) while geometry/CN do not, so a geometry-keyed cache hit reuses a STALE
    // factor → wrong solvated charges (~3 mEh on gfnff+ALPB). The freeze that used to mask this
    // is gone (transient now), so bypass the cache whenever a reaction field is active. Solvation
    // is not the perf-critical large-system path. !m_reaction_field == gas phase (B==0).
    const bool cache_size_ok = (m_refactor_eps > 0.0)
        && !m_reaction_field
        && m_chol_cache.valid
        && m_chol_cache.cached_natoms == natoms
        && m_chol_cache.cached_nfrag  == nfrag
        && m_pending_geometry.rows()  == natoms
        && m_pending_cn.size()        == natoms;

    bool need_refactor = !cache_size_ok;

    if (cache_size_ok) {  // m_refactor_eps > 0 implied
        // O(N) displacement check — much cheaper than O(N^3) factorization
        const double max_dr  = (m_pending_geometry - m_chol_cache.last_geometry)
                                   .rowwise().norm().maxCoeff();
        const double max_dcn = (m_pending_cn - m_chol_cache.last_cn)
                                   .cwiseAbs().maxCoeff();
        if (max_dr > m_refactor_eps || max_dcn > 0.05)
            need_refactor = true;
    }
    if (m_refactor_force_every > 0
        && m_chol_cache.steps_since_refactor >= m_refactor_force_every)
        need_refactor = true;

    if (need_refactor) {
        // Threaded LAPACK Cholesky (column-major copy of the row-major A_nn). The
        // factorization and the nfrag+1 RHS back-substitutions run on the linked
        // BLAS/LAPACK (OpenBLAS/MKL); see the eeqCholesky* helpers above. The BLAS
        // thread count for this region is set by the ScopedBlasThreads guard in
        // calculateFinalCharges (driven by the EnergyCalculator budget).
        ColMatrix chol = A_nn;  // row-major → column-major copy (symmetric: same values)
        if (!eeqCholeskyFactorize(chol)) {
            // A_nn not SPD. In practice this only happens with the implicit-solvation
            // reaction field (A_nn += Born matrix B can be indefinite); gas-phase A_nn is SPD
            // by construction. Fall back to the augmented-system LU (PartialPivLU on the full
            // (N+nfrag) saddle-point KKT), the numerically robust, xtb-validated path for the
            // constrained indefinite solve.
            //
            // NOTE (Jun 2026): a Schur-on-A_nn LDL^T (Bunch-Kaufman) was tried here, but it
            // gives a different (~3 mEh-off) constrained solution when A_nn is indefinite —
            // forming the Schur complement requires inverting the indefinite N×N block, which
            // is ill-conditioned — and it broke gfnff+ALPB validation vs xtb. So LDL^T must
            // NOT replace the augmented LU here; it remains available only as the explicit
            // -eeq_solver.solve_method ldlt (intended for SPD A_nn, where it equals cholesky).
            if (m_verbosity >= 1)
                CurcumaLogger::warn("EEQ Schur-Cholesky: A_nn not SPD, falling back to augmented LU");
            m_chol_cache.reset();
            return Vector();  // Empty = signal to fall back to LU
        }

        // Persist into cache ONLY when (a) the cache is enabled (eps > 0) and
        // (b) the pending buffers reflect this call's geometry (Phase 2 contract).
        // Phase 1 has empty m_pending_geometry — local-solve path keeps the cache
        // clean so the next Phase 2 call sees valid=false and refactors normally.
        const bool can_persist = (m_refactor_eps > 0.0)
            && !m_reaction_field   // do not store a solvated factor (would poison a later gas-phase solve)
            && (m_pending_geometry.rows() == natoms)
            && (m_pending_cn.size()       == natoms);

        if (can_persist) {
            m_chol_cache.chol_factor      = std::move(chol);
            ColMatrix Z2cm                = C.transpose();   // col-major N×nfrag RHS
            eeqCholeskySolve(m_chol_cache.chol_factor, Z2cm); // Z2 = A_nn^{-1}·C^T
            m_chol_cache.Z2               = Z2cm;            // store as row-major Matrix
            m_chol_cache.S                = schurComplementCZ(C, m_chol_cache.Z2, natoms, nfrag);
            m_chol_cache.last_geometry    = m_pending_geometry;
            m_chol_cache.last_cn          = m_pending_cn;
            m_chol_cache.cached_natoms    = natoms;
            m_chol_cache.cached_nfrag     = nfrag;
            m_chol_cache.steps_since_refactor = 0;
            m_chol_cache.valid            = true;
            if (m_verbosity >= 3)
                fmt::print(stderr, "[EEQ-Cache] Refactorized + persisted (N={}, nfrag={})\n",
                           natoms, nfrag);
        } else {
            // Phase 1 OR cache disabled — local solve, no cache writes
            m_chol_cache.valid = false;
            if (m_verbosity >= 3)
                fmt::print(stderr, "[EEQ-Cache] Local solve (Phase 1 or cache off, N={})\n",
                           natoms);
            Vector z1_local = rhs_atoms;
            eeqCholeskySolve(chol, z1_local);
            ColMatrix Z2cm_local = C.transpose();
            eeqCholeskySolve(chol, Z2cm_local);
            Matrix Z2_local = Z2cm_local;   // col-major → row-major
            Matrix S_local  = schurComplementCZ(C, Z2_local, natoms, nfrag);
            Vector schur_rhs_local = C * z1_local - rhs_constraints;
            Vector lambda_local;
            if (nfrag == 1) {
                lambda_local = Vector::Constant(1, schur_rhs_local(0) / S_local(0, 0));
            } else {
                lambda_local = S_local.partialPivLu().solve(schur_rhs_local);
            }
            return z1_local - Z2_local * lambda_local;
        }
    } else {
        if (m_verbosity >= 3)
            fmt::print(stderr, "[EEQ-Cache] Cache hit (step {})\n",
                       m_chol_cache.steps_since_refactor);
    }

    // Cache-hit path: factor was either freshly persisted above OR carried over.
    // O(N^2) triangular solve with cached factorization.
    Vector z1 = rhs_atoms;
    eeqCholeskySolve(m_chol_cache.chol_factor, z1);
    ++m_chol_cache.steps_since_refactor;

    // Schur complement with cached Z2 and S (both constant when A is cached)
    Vector schur_rhs = C * z1 - rhs_constraints;
    Vector lambda;
    if (nfrag == 1) {
        lambda = Vector::Constant(1, schur_rhs(0) / m_chol_cache.S(0, 0));
    } else {
        lambda = m_chol_cache.S.partialPivLu().solve(schur_rhs);
    }
    Vector q = z1 - m_chol_cache.Z2 * lambda;

    // A4 (Jul 2026): iterative refinement against the FRESH matrix.
    //
    // On a cache hit the factor describes A_old but the RHS and A_nn are current,
    // so q solves the OLD system exactly, not the new one. That is the
    // Hellmann-Feynman hazard flagged in docs/wp4/WP-EEQ-Cholesky-Cache.md: q is
    // not the exact EEQ charge for this geometry, so dE/dR is inconsistent and MD
    // drifts. Refinement removes the error while keeping the O(N^2) cost.
    //
    // The augmented system is  A q + C^T lambda = b ,  C q = c.
    // The cached solve satisfies the SECOND row exactly (C q = C z1 - S lambda =
    // C z1 - schur_rhs = c holds for any factor), so the constraint residual is
    // identically zero and only the first row needs correcting:
    //     r = b - A_new q - C^T lambda      (= (A_old - A_new) q )
    // Solving the same augmented system for the correction with the cached factor
    // reuses Z2 and S unchanged.
    if (m_refine_iters > 0 && m_chol_cache.valid) {
        for (int it = 0; it < m_refine_iters; ++it) {
            Vector r = rhs_atoms - A_nn * q - C.transpose() * lambda;
            Vector dz = r;
            eeqCholeskySolve(m_chol_cache.chol_factor, dz);
            Vector dschur = C * dz;                      // constraint residual is 0
            Vector dlambda;
            if (nfrag == 1) {
                dlambda = Vector::Constant(1, dschur(0) / m_chol_cache.S(0, 0));
            } else {
                dlambda = m_chol_cache.S.partialPivLu().solve(dschur);
            }
            q      += dz - m_chol_cache.Z2 * dlambda;
            lambda += dlambda;
        }
    }

    return q;
}

// ===== Block-Jacobi Preconditioner =====
// Claude Generated - May 2026 (Stage 2 of EEQ multi-fragment optimization)
//
// Replaces the diagonal Jacobi M^-1 = diag(A)^-1 with M^-1 = blockdiag(A_ff^-1),
// where A_ff is the sub-block of A_nn restricted to fragment f's atoms. Each
// block is dense Cholesky-factorized once at build time.
//
// For multi-fragment EEQ systems where intra-fragment Coulomb >> inter-fragment
// Coulomb (typical for solvated clusters and condensed phases), this preconditioner
// captures the dominant structure exactly. PCG then only iterates on the weak
// inter-fragment coupling, dropping k from 30-100 to 2-5 typical iterations.

Vector EEQSolver::BlockJacobiPC::apply(const Vector& r) const {
    Vector z = r;  // identity baseline (atoms not in any fragment)
    if (!valid) return z;
    for (size_t f = 0; f < blocks.size(); ++f) {
        const auto& ids = atom_ids[f];
        if (ids.empty()) continue;
        const int nf = static_cast<int>(ids.size());
        Vector r_f(nf);
        for (int i = 0; i < nf; ++i) r_f[i] = r[ids[i]];
        Vector z_f = blocks[f].solve(r_f);
        for (int i = 0; i < nf; ++i) z[ids[i]] = z_f[i];
    }
    return z;
}

// Claude Generated (Oct 2026): the multi-RHS PCG applied apply() column by column, i.e.
// nfrag x m gathers, small solves and heap allocations per application (polymer_2x: 1502 x 1503,
// 0.59 s per application, 13 of 57 s per EEQ solve). Here each fragment's rows of R are gathered
// once (R is row-major, so a row is contiguous) and solved for all m columns together (Eigen's
// blocked triangular solve). Measured: 13.0 -> 4.1 s per solve; the charges move by up to
// 4e-9 e against the column-wise solve (different operation order inside a loosely converged PCG).
Matrix EEQSolver::BlockJacobiPC::applyColumns(const Matrix& R) const {
    Matrix Z = R;  // identity baseline (atoms not in any fragment)
    if (!valid) return Z;
    const int m = static_cast<int>(R.cols());
    Matrix Rf;
    for (size_t f = 0; f < blocks.size(); ++f) {
        const auto& ids = atom_ids[f];
        if (ids.empty()) continue;
        const int nf = static_cast<int>(ids.size());
        Rf.resize(nf, m);
        for (int i = 0; i < nf; ++i) Rf.row(i) = R.row(ids[i]);
        blocks[f].solveInPlace(Rf);
        for (int i = 0; i < nf; ++i) Z.row(ids[i]) = Rf.row(i);
    }
    return Z;
}

EEQSolver::BlockJacobiPC EEQSolver::buildBlockJacobi(const MatrixCRef& A_nn, const MatrixCRef& C) {
    BlockJacobiPC pc;
    const int nfrag = static_cast<int>(C.rows());
    const int natoms = static_cast<int>(C.cols());
    pc.atom_ids.resize(nfrag);
    pc.blocks.reserve(nfrag);

    // C(f, j) = 1 iff atom j ∈ fragment f. Reconstruct atom-id lists.
    for (int f = 0; f < nfrag; ++f) {
        for (int j = 0; j < natoms; ++j) {
            if (C(f, j) != 0.0) pc.atom_ids[f].push_back(j);
        }
    }

    // Per-fragment Cholesky. If any fragment block is not SPD, mark PC invalid;
    // caller will fall back to diagonal Jacobi.
    for (int f = 0; f < nfrag; ++f) {
        const auto& ids = pc.atom_ids[f];
        const int nf = static_cast<int>(ids.size());
        if (nf == 0) {
            pc.blocks.emplace_back();
            continue;
        }
        Matrix A_ff(nf, nf);
        for (int i = 0; i < nf; ++i)
            for (int j = 0; j < nf; ++j)
                A_ff(i, j) = A_nn(ids[i], ids[j]);
        Eigen::LLT<Matrix> llt(A_ff);
        if (llt.info() != Eigen::Success) {
            // One fragment block not SPD → entire PC is unsafe to apply (would break
            // PCG symmetry-preservation). Caller falls back to diagonal Jacobi.
            return BlockJacobiPC{};  // valid stays false
        }
        pc.blocks.push_back(std::move(llt));
    }
    pc.valid = true;
    return pc;
}

// ===== Preconditioned Conjugate Gradient Solver =====
// Claude Generated - March 2026 (Performance optimization)
//
// Iterative solver: O(N²·k) per call where k = iteration count.
// With warm start from previous MD/optimization step, k ≈ 10-20 (vs 50-100 cold).
// Jacobi preconditioner (diagonal inverse) is cheap and effective for diagonally
// dominant EEQ matrices. Block-Jacobi (Stage 2) drops k further when nfrag>1.

Vector EEQSolver::solveWithPCG(
    const MatrixCRef& A,
    const Vector& b,
    const Vector& x0,
    int max_iter,
    double tol,
    const BlockJacobiPC* block_pc)
{
    const int n = b.size();
    // Stage 2 (May 2026): if block_pc is provided and valid, use blockwise Cholesky
    // inversion as preconditioner. Otherwise fall back to diagonal Jacobi.
    const bool use_block_pc = (block_pc != nullptr && block_pc->valid);
    Vector M_inv;
    if (!use_block_pc) {
        M_inv = A.diagonal().cwiseInverse();
    }
    auto applyPC = [&](const Vector& r) -> Vector {
        return use_block_pc ? block_pc->apply(r) : Vector(M_inv.cwiseProduct(r));
    };

    Vector x = x0;
    Vector r = b - A * x;
    Vector z = applyPC(r);
    Vector p = z;
    double rz = r.dot(z);

    // Progress tracking: 10% intervals at verbosity >=2, 1%+residual at verbosity >=3
    int progress_10pct = std::max(1, max_iter / 10);
    int progress_1pct = std::max(1, max_iter / 100);
    bool show_simple = (m_verbosity >= 2 && max_iter >= 50);
    bool show_detailed = (m_verbosity >= 3 && max_iter >= 50);

    if (show_detailed) {
        fmt::print("[EEQ] PCG {} iters (tol={:.0e}): ", max_iter, tol);
        fflush(stdout);
    } else if (show_simple) {
        fmt::print("[EEQ] PCG {} iters: ", max_iter);
        fflush(stdout);
    }

    for (int k = 0; k < max_iter; ++k) {
        Vector Ap = A * p;                       // O(N²) matvec — the dominant cost
        double pAp = p.dot(Ap);
        if (std::abs(pAp) < 1e-30) break;       // Degenerate direction
        double alpha = rz / pAp;
        x += alpha * p;
        r -= alpha * Ap;

        // Progress output: 10% steps with (or without) residual norm
        if ((k + 1) % progress_10pct == 0) {
            if (show_detailed) {
                fmt::print(" {}%({:.0e})", (100 * (k + 1)) / max_iter, r.norm());
            } else if (show_simple) {
                fmt::print(" {}%", (100 * (k + 1)) / max_iter);
            }
            fflush(stdout);
        } else if (show_detailed && (k + 1) % progress_1pct == 0) {
            fmt::print(".");
            fflush(stdout);
        }

        double r_norm = r.norm();
        if (r_norm < tol) {
            m_pcg_total_calls++;
            m_pcg_total_iters += k + 1;
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info(fmt::format("[EEQ] PCG converged in {} iterations (|r|={:.2e})", k + 1, r_norm));
            }
            return x;
        }

        Vector z_new = applyPC(r);
        double rz_new = r.dot(z_new);
        double beta = rz_new / rz;
        p = z_new + beta * p;
        rz = rz_new;
    }

    // Accumulate non-convergence statistics
    m_pcg_total_calls++;
    m_pcg_nonconv_calls++;
    m_pcg_total_iters += max_iter;
    double final_r = r.norm();
    if (final_r > m_pcg_worst_residual) m_pcg_worst_residual = final_r;
    if (show_detailed) {
        fmt::print(" NOT CONVERGED (|r|={:.2e})\n", final_r);
    } else if (show_simple) {
        fmt::print(" NOT CONVERGED\n");
    }
    return x;  // Return best estimate
}

// ===== Multi-RHS Block-PCG Solver =====
// Claude Generated - May 2026 (Stage 3 of EEQ multi-fragment optimization)
//
// Solves A·X = B simultaneously for all m RHS columns. The matvec A·P becomes a
// GEMM (BLAS-3) over Matrix(N×m), replacing m independent BLAS-2 matvecs in the
// per-fragment PCG loop. For nfrag ≫ 1, this typically gives 2-4× wall-time
// reduction even at the same iteration count, because BLAS-3 amortizes memory
// bandwidth across columns. Combined with Stage-2's BlockJacobi PC (k=2-5 typical),
// total cost approaches that of one Cholesky factorization.
//
// Each column has its own α, β, residual norm; column-wise convergence is checked
// against the max residual norm. No deflation — converged columns continue to be
// updated harmlessly until all columns reach tolerance or max_iter is hit.

Matrix EEQSolver::solveWithPCG_multiRHS(
    const MatrixCRef& A,
    const Matrix& B,
    const Matrix& X0,
    int max_iter,
    double tol,
    const BlockJacobiPC* block_pc)
{
    const int n = static_cast<int>(B.rows());
    const int m = static_cast<int>(B.cols());

    const bool use_block_pc = (block_pc != nullptr && block_pc->valid);
    Vector M_inv;
    if (!use_block_pc) {
        M_inv = A.diagonal().cwiseInverse();
    }
    auto applyPC = [&](const Matrix& Rin) -> Matrix {
        if (use_block_pc) {
            return block_pc->applyColumns(Rin);
        } else {
            // Diagonal Jacobi: Z(i,c) = M_inv(i) * R(i,c)
            return M_inv.asDiagonal() * Rin;
        }
    };

    // Claude Generated (Oct 2026): verbosity-2 breakdown (GEMM vs preconditioner vs rest).
    using mclock = std::chrono::steady_clock;
    const auto t_all0 = mclock::now();
    double t_gemm = 0.0, t_pc = 0.0;
    auto ms_since = [](mclock::time_point t) {
        return std::chrono::duration<double, std::milli>(mclock::now() - t).count();
    };

    Matrix X = X0;
    auto t_g = mclock::now();
    Matrix R = B - A * X;                                              // GEMM
    t_gemm += ms_since(t_g);
    auto t_p = mclock::now();
    Matrix Z = applyPC(R);
    t_pc += ms_since(t_p);
    Matrix P = Z;
    Eigen::RowVectorXd rz = (R.array() * Z.array()).colwise().sum();

    bool show_simple = (m_verbosity >= 2 && max_iter >= 50);
    if (show_simple) {
        fmt::print("[EEQ] multi-RHS PCG {} iters, m={}: ", max_iter, m);
        fflush(stdout);
    }
    int progress_10pct = std::max(1, max_iter / 10);

    int k = 0;
    int total_iters_for_stats = 0;
    bool converged = false;
    for (k = 0; k < max_iter; ++k) {
        t_g = mclock::now();
        Matrix AP = A * P;                                             // GEMM — dominant cost
        t_gemm += ms_since(t_g);
        Eigen::RowVectorXd pAp = (P.array() * AP.array()).colwise().sum();

        // Per-column α = rz / pAp; guard against degenerate directions.
        Eigen::RowVectorXd alpha(m);
        for (int c = 0; c < m; ++c) {
            alpha(c) = (std::abs(pAp(c)) < 1e-30) ? 0.0 : rz(c) / pAp(c);
        }

        // X += P · diag(α);  R -= AP · diag(α) — Eigen evaluates this as one GEMM each.
        X += P * alpha.asDiagonal();
        R -= AP * alpha.asDiagonal();

        // Convergence check — max column-residual norm
        double max_r_norm = 0.0;
        for (int c = 0; c < m; ++c) {
            double rn = R.col(c).norm();
            if (rn > max_r_norm) max_r_norm = rn;
        }
        if ((k + 1) % progress_10pct == 0 && show_simple) {
            fmt::print(" {}%({:.1e})", (100 * (k + 1)) / max_iter, max_r_norm);
            fflush(stdout);
        }
        if (max_r_norm < tol) {
            converged = true;
            total_iters_for_stats = k + 1;
            if (show_simple) fmt::print(" done({} iters, |r|max={:.2e})\n", k + 1, max_r_norm);
            break;
        }

        t_p = mclock::now();
        Matrix Z_new = applyPC(R);
        t_pc += ms_since(t_p);
        Eigen::RowVectorXd rz_new = (R.array() * Z_new.array()).colwise().sum();

        Eigen::RowVectorXd beta(m);
        for (int c = 0; c < m; ++c) {
            beta(c) = (std::abs(rz(c)) < 1e-30) ? 0.0 : rz_new(c) / rz(c);
        }

        // P = Z_new + P · diag(β)
        P = Z_new + P * beta.asDiagonal();
        rz = rz_new;
    }

    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format(
            "EEQ multi-RHS PCG: N={}, m={} columns, {} iterations, {} preconditioner, total {:.1f} ms "
            "(GEMM {:.1f} ms, preconditioner {:.1f} ms, rest {:.1f} ms)",
            n, m, converged ? total_iters_for_stats : max_iter, use_block_pc ? "block-Jacobi" : "diagonal",
            ms_since(t_all0), t_gemm, t_pc, ms_since(t_all0) - t_gemm - t_pc));

    // Update PCG statistics — count m solves' worth of work for fair comparison
    // with the per-fragment loop.
    if (converged) {
        m_pcg_total_calls += m;
        m_pcg_total_iters += total_iters_for_stats * m;
    } else {
        m_pcg_total_calls += m;
        m_pcg_nonconv_calls += m;
        m_pcg_total_iters += max_iter * m;
        double final_r = 0.0;
        for (int c = 0; c < m; ++c) final_r = std::max(final_r, R.col(c).norm());
        if (final_r > m_pcg_worst_residual) m_pcg_worst_residual = final_r;
        if (show_simple) fmt::print(" NOT CONVERGED (|r|max={:.2e})\n", final_r);
    }

    return X;
}

/**
 * @brief Solve augmented EEQ linear system with corrected parameters
 * @param A Augmented EEQ matrix (natoms+1) × (natoms+1)
 * @param atoms Atomic numbers
 * @param cn Coordination numbers
 * @param dxi Electronegativity corrections (WITHOUT CNF)
 * @param total_charge Total molecular charge
 * @param topology Optional topology for integer neighbor count in CNF term
 * @return Vector of atomic charges (natoms elements)
 *
 * RHS setup: x(i) = -chi + dxi + CNF*sqrt(nb)
 *
 * Claude Generated - January 4, 2026
 */
Vector EEQSolver::solveEEQ(
    const Matrix& A,
    const std::vector<int>& atoms,
    const Vector& cn,
    const Vector& dxi,
    int total_charge,
    const std::optional<TopologyInput>& topology,
    bool use_cnf_term,
    bool use_integer_nb)  // NEW: Controls whether integer nb or fractional cn is used for CNF
{
    const int natoms = atoms.size();
    int nfrag = topology.has_value() ? topology->nfrag : 1;
    int m = natoms + nfrag;
    Vector x = Vector::Zero(m);

    // Setup RHS
    // CRITICAL: CNF term handling follows Fortran reference exactly:
    // - Phase 1 (goedeckera): chieeq includes CNF with integer nb (gfnff_ini.f90:411)
    // - Phase 2 preparation: chieeq OVERWRITTEN without CNF (gfnff_ini.f90:715)
    // - Phase 3 (goed_gfnff): RHS adds CNF with fractional CN (gfnff_engrad.F90:1504)
    //
    // Curcuma implements Phase 1+2 only (no separate Phase 3 goed_gfnff call).
    // Phase 2 here mimics Parameter Preparation + implicit goed_gfnff solve.
    const double CNMAX = 4.4;
    const double MCHISHIFT = -0.09;  // Metal chi-shift from gfnff_param.f90:800

    for (int i = 0; i < natoms; ++i) {
        int z_i = atoms[i];
        EEQParameters params_i = getParameters(z_i, cn(i));

        // chi_corrected = -chi + dxi (always included)
        double chi_corrected = -params_i.chi + dxi(i);

        // Metal Charge Shift Correction - Phase 1 ONLY
        // Reference: gfnff_ini.f90:413-418 (Phase 1 parameter setup)
        // Phase 2 overwrites chieeq at line 715 WITHOUT mchishift.
        // Formula: chieeq(i) = chieeq(i) - mchishift (for transition metals only)
        // Claude Generated: Metal identification based on Z value
        if (use_integer_nb) {  // Phase 1 only - Fortran applies mchishift before goedeckera
            bool is_transition_metal = false;
            if (z_i >= 21 && z_i <= 30) is_transition_metal = true;  // Sc-Zn
            else if (z_i >= 39 && z_i <= 48) is_transition_metal = true;  // Y-Cd
            else if (z_i >= 72 && z_i <= 80) is_transition_metal = true;  // Hf-Hg

            if (is_transition_metal) {
                chi_corrected -= MCHISHIFT;  // Subtracts -0.09, effectively adds +0.09
            }
        }

        // Amide Hydrogen Electronegativity Shift (Phase 2.9 - January 17, 2026)
        // Reference: gfnff_ini.f90:717
        // Formula: chieeq(ji) = chieeq(ji) - 0.02 (for Hydrogen bonded to pi-system Nitrogen)
        if (z_i == 1 && topology.has_value()) {
            for (int neighbor : topology->neighbor_lists[i]) {
                if (atoms[neighbor] == 7) { // Bonded to Nitrogen
                    int hyb_n = detectElementSpecificHybridization(atoms[neighbor], cn(neighbor), atoms, topology, neighbor);
                    if (hyb_n == 1 || hyb_n == 2) {
                        chi_corrected -= 0.02;
                        break;
                    }
                }
            }
        }

        if (use_cnf_term) {
            // Phase 1: Add CNF term for topology charges using INTEGER nb
            // Phase 2: Add CNF term using FRACTIONAL coordination number (cn)
            // Reference: CHARGE_DATAFLOW.md and gfnff_engrad.F90:1504
            double nb_count;

            if (use_integer_nb && topology.has_value() && i < static_cast<int>(topology->neighbor_lists.size())) {
                // Phase 1: integer neighbor count with cnmax cap (gfnff_ini.f90:409)
                nb_count = static_cast<double>(topology->neighbor_lists[i].size());
                nb_count = std::min(nb_count, CNMAX);
            } else {
                // Phase 2: fractional CN WITHOUT cnmax cap (gfnff_engrad.F90:1577)
                // Fortran goed_gfnff uses sqrt(cn(i)) directly, no cnmax limit
                nb_count = cn(i);
            }
            double cnf_term = params_i.cnf * std::sqrt(nb_count);
            x(i) = chi_corrected + cnf_term;

            // DEBUG: Print RHS calculation for first 3 atoms
            if (m_verbosity >= 3 && i < 3) {
                std::cout << fmt::format(
                    "RHS[{}]: chi_corr={:.6f} (-chi={:.6f} + dxi={:.6f}), cnf_term={:.6f} (cnf={:.6f} * sqrt(nb={:.1f})), total={:.6f}",
                    i, chi_corrected, -params_i.chi, dxi(i), cnf_term, params_i.cnf, nb_count, x(i)
                ) << std::endl;
            }
        } else {
            // Phase 2: NO CNF term for final charges!
            x(i) = chi_corrected;
        }
    }

    for (int f = 0; f < nfrag; ++f) {
        int row = natoms + f;
        double q_target = (topology.has_value() && f < static_cast<int>(topology->qfrag.size()))
                         ? topology->qfrag[f]
                         : (f == 0 ? static_cast<double>(total_charge) : 0.0);
        x(row) = q_target;
    }

    // Claude Generated (March 2026): Use unified dispatchSolve instead of duplicated solver logic
    // Sep 2026: pin the BLAS to one thread here (this legacy single-phase path passes no
    // thread budget) so the LAPACK result does not depend on the machine load.
    Vector charges;
    {
        curcuma::ScopedBlasThreads _blas_threads(1);
        charges = dispatchSolve(A, x, natoms, nfrag, total_charge);
    }

    // DEBUG: Verify linear solve accuracy
    if (m_verbosity >= 3) {
        // Reconstruct full solution for residual check
        Vector full_sol = Vector::Zero(m);
        full_sol.head(natoms) = charges;
        // Approximate Lagrange multipliers from constraint equation
        Vector residual = A * full_sol - x;
        // For proper residual, we'd need λ too, but charge accuracy is what matters
        double max_charge_residual = residual.head(natoms).cwiseAbs().maxCoeff();
        std::cout << fmt::format("Linear solve max charge residual: {:.2e}", max_charge_residual) << std::endl;

        if (use_cnf_term && natoms >= 3) {
            std::cout << "Solution charges (first 3 atoms):" << std::endl;
            for (int i = 0; i < std::min(3, natoms); ++i) {
                std::cout << fmt::format("  q[{}] = {:.8f}", i, charges(i)) << std::endl;
            }
        }
    }

    return charges;
}

// ===== Phase 1: Topology Charges ===== (DEPRECATED - use single-solve instead)

// A1 (Jul 2026): thin wrapper — one solve with the topology's own qfrag.
Vector EEQSolver::calculateTopologyCharges(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& cn,
    const std::optional<TopologyInput>& topology,
    bool use_corrections,
    CxxThreadPool* pool,
    int num_threads)
{
    auto res = calculateTopologyChargesMultiRHS(atoms, geometry_bohr, total_charge, cn,
                                                topology, {}, use_corrections, pool, num_threads);
    return res.empty() ? Vector() : res.front();
}

// ===== Topological (bond-graph) distances: shared helpers =====
// Claude Generated (Dec 2026): split out of computeTopologicalDistancesSparse so the Phase-1 matrix
// build can run one Dijkstra row at a time (no dense N x N distance matrix, no N^2 float array).
// The arithmetic is the former statement for statement: float32 edge weights and path sums
// (Fortran real(sp)), early termination above TDIST_THR, cutoff RABD_CUTOFF, then
// RFGOED1 * d / autoaa in double.
namespace {
constexpr float kRabdCutoffF = 13.0f;   // Fortran gfnff_ini.f90:88, real(sp)
constexpr float kTdistThrF   = 12.0f;   // Fortran gfnff_param.f90:776, real(sp)
constexpr double kRfgoed1    = 1.175;   // gfnff_param.f90:817
}  // namespace

/// Undirected bond graph with float32 weights r_cov(i) + r_cov(j) (Angstrom). Claude Generated (Dec 2026).
EEQSolver::TopoGraph EEQSolver::buildTopologicalGraph(const std::vector<int>& atoms, const TopologyInput& topology)
{
    const int natoms = atoms.size();
    TopoGraph adj(natoms);
    for (int i = 0; i < natoms; ++i) {
        float rad_i = static_cast<float>(topology.covalent_radii[i]);
        for (int j : topology.neighbor_lists[i]) {
            float bond = rad_i + static_cast<float>(topology.covalent_radii[j]);
            // BUGFIX (Jul 2026): symmetrize the graph, matching Fortran
            // (gfnff_ini.f90:438-441 sets BOTH rabd(k,i) and rabd(i,k)) and the
            // Floyd-Warshall variant of this function. neighbor_lists (== Fortran
            // nbdum/topo%nb) is ASYMMETRIC for eta bonds: the metal lists the eta
            // ligand (nbf) but the eta ligand omits the metal (nbm, gfnff_ini2.f90:199).
            // A directed adjacency therefore left the eta ligand disconnected from the
            // metal in the topological graph, so its Phase-1 topology charge (qa) — and
            // hence the metal-bond fqq — was wrong (e.g. PR15 eta C: +0.030 vs -0.070).
            adj[i].push_back({j, bond});
            adj[j].push_back({i, bond});
        }
    }
    return adj;
}

/// Dijkstra from src with early termination at TDIST_THR; dist[0..N) receives the float32 path
/// lengths (RABD_CUTOFF where unreached, 0 at src). pq is a reusable (empty) heap. Claude Generated (Dec 2026).
void EEQSolver::topologicalDistanceRow(int src, const TopoGraph& adj, float* dist, TopoDijkstraQueue& pq)
{
    const int natoms = static_cast<int>(adj.size());
    std::fill(dist, dist + natoms, kRabdCutoffF);
    dist[src] = 0.0f;

    pq.push({0.0f, src});
    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();

        // Skip if we already found a shorter path
        if (d > dist[u]) continue;

        // Early termination: no need to explore beyond cutoff
        if (d > kTdistThrF) continue;

        for (const auto& edge : adj[u]) {
            // float32 addition matching Fortran real(sp) arithmetic
            float new_dist = d + edge.weight;

            if (new_dist < dist[edge.to]) {
                dist[edge.to] = new_dist;
                pq.push({new_dist, edge.to});
            }
        }
    }
}

/// Cutoff and Angstrom -> Bohr scaling of one float32 path length (former conversion loop). Claude Generated (Dec 2026).
double EEQSolver::topologicalDistanceToBohr(float rij)
{
    const double BOHR_TO_ANGSTROM = GFNFFParameters::gfnff_autoaa;  // reference-table constant (0.52917726 in a legacy-unit build), Sep 2026
    double val = (rij > kTdistThrF)
        ? static_cast<double>(kRabdCutoffF)
        : static_cast<double>(rij);
    return kRfgoed1 * val / BOHR_TO_ANGSTROM;
}

/// Verbosity-3 dump of the first rows (former output of computeTopologicalDistancesSparse). Claude Generated (Dec 2026).
void EEQSolver::printTopologicalDistanceHead(const TopoGraph& adj, int natoms)
{
    const double BOHR_TO_ANGSTROM = GFNFFParameters::gfnff_autoaa;
    std::vector<float> row(natoms);
    TopoDijkstraQueue pq;
    std::cerr << "\n=== Dijkstra Topological Distances (float32, Bohr) ===" << std::endl;
    for (int i = 0; i < std::min(5, natoms); ++i) {
        topologicalDistanceRow(i, adj, row.data(), pq);
        for (int j = 0; j < i; ++j) {
            double d = topologicalDistanceToBohr(row[j]);
            if (d < kRfgoed1 * kRabdCutoffF / BOHR_TO_ANGSTROM - 1.0)
                std::cerr << fmt::format("  d_topo[{},{}] = {:.6f} Bohr", i, j, d) << std::endl;
        }
    }
    std::cerr << "========================================\n" << std::endl;
}

std::vector<Vector> EEQSolver::calculateTopologyChargesMultiRHS(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& cn,
    const std::optional<TopologyInput>& topology,
    const std::vector<std::vector<double>>& qfrag_variants,
    bool use_corrections,
    CxxThreadPool* pool,
    int num_threads)
{
    const int natoms = atoms.size();
    // An empty variant list means "one solve, using topology->qfrag as-is" — the
    // historical single-solve behaviour.
    const int n_variants = qfrag_variants.empty() ? 1 : static_cast<int>(qfrag_variants.size());
    const double TSQRT2PI = 0.797884560802866;  // sqrt(2/π)

    // BUGFIX (Jul 2026): re-arm the Phase-1 contract of solveWithSchurCholesky.
    // That function has no explicit notion of which phase called it — it infers
    // "this is Phase 2" from m_pending_geometry/m_pending_cn being non-empty
    // (see eeq_solver.cpp:2113-2119 cache_size_ok and :2166-2169 can_persist).
    // Those buffers are written ONLY by calculateFinalCharges (Phase 2) and were
    // never cleared, so from the second topology build onward Phase 1 looked like
    // Phase 2 and either consumed the Phase-2 geometric factor or — after an
    // invalidateCholeskyCache(), which is exactly what GFNFF::getCachedTopology()
    // does before every full MD/opt topology rebuild — persisted its own
    // TOPOLOGICAL-distance factor, which Phase 2 of the same call then consumed
    // (max_dr == 0 => cache hit). Either way Phase 1 qa is wrong, and the error
    // propagates through dgam/alpeeq/gam_corrected into the Phase-2 charges and
    // the GFN-FF Coulomb energy.
    //
    // Clearing here restores the documented invariant "Phase 1 reaches
    // solveWithSchurCholesky with empty pending buffers" for EVERY call, not just
    // the first one on a fresh solver.
    m_pending_geometry.resize(0, 0);
    m_pending_cn.resize(0);

    // Augmented system size: n atoms + n fragments
    int nfrag = topology.has_value() ? topology->nfrag : 1;
    int m = natoms + nfrag;

    // CRITICAL FIX (Jan 29, 2026): Enable dxi corrections to match Fortran goedeckera
    // Reference: Fortran gfnff_ini.f90:377-402 applies dxi corrections BEFORE Phase 1 EEQ solve
    // - use_corrections=true for Phase 1 topology charges (matching Fortran)
    // - use_corrections=false was incorrect and caused 0.0025 e error per hydroxyl oxygen
    Vector dxi = use_corrections ? calculateDxi(atoms, geometry_bohr, cn, topology) : Vector::Zero(natoms);

    // Setup EEQ parameters with CN-dependence
    Vector chi(natoms);
    Vector gam(natoms);
    Vector alpha(natoms);

    for (int i = 0; i < natoms; ++i) {
        int z_i = atoms[i];
        EEQParameters params_i = getParameters(z_i, cn(i));

        // Claude Generated (December 2025, Session 11): CRITICAL FIX - Add CNF term in Phase 1
        // Reference: XTB gfnff_ini.f90:409-411
        // XTB uses INTEGER neighbor count, NOT fractional CN for CNF term:
        //   dum = min(dble(topo%nb(20,i)),gen%cnmax)  ! nb(20,i) = neighbor count
        //   topo%chieeq(i) = -param%chi(ati) + dxi(i) + param%cnf(ati)*sqrt(dum)

        // CRITICAL BUG FIX (Jan 2, 2026): Use integer neighbor count, not fractional CN!
        // This was causing ~1.8e-2 error on carbon atoms in CH3OCH3 test
        // Reference: gfnff_param.f90:462 and 756: param%cnmax = 4.4
        const double CNMAX = 4.4;  // Maximum CN limit from XTB reference
        double nb_count;
        if (topology.has_value() && i < static_cast<int>(topology->neighbor_lists.size())) {
            nb_count = static_cast<double>(topology->neighbor_lists[i].size());  // Integer count
            nb_count = std::min(nb_count, CNMAX);  // Apply cnmax limit
        } else {
            nb_count = std::min(cn(i), CNMAX);  // Fallback to fractional CN with limit
        }
        double cnf_term = params_i.cnf * std::sqrt(nb_count);

        chi(i) = -params_i.chi + dxi(i) + cnf_term;

        // Metal chi-shift (Phase 1 topology charges ONLY) — Claude Generated (Jul 2026)
        // Reference: Fortran gfnff_ini.f90:413-418
        //   if (imetal(i).eq.2) topo%chieeq(i) = topo%chieeq(i) - gen%mchishift
        //   gen%mchishift = -0.09 (gfnff_param.f90:756), so chieeq += 0.09
        // Rationale (Fortran comment): the "true" charges of transition metals are small, so the
        // non-geometry-dependent topology charges use a LESS electronegative metal → more q+ on the
        // metal, which better reflects the polarity used for guessing bond/angle parameters.
        // imetal==2 (metal_type==2) are the d-block TMs; all have periodic group <=2 or negative, so
        // the Fortran line-274 caveat (nb<=4 & group>3 → imetal=0) can never clear a "2", making the
        // PeriodicTable::getMetalType(z)==2 test faithful. Phase 2 overwrites chieeq WITHOUT this shift
        // (gfnff_ini.f90:715), so this is deliberately Phase-1 only. Missing here caused metal
        // complexes (e.g. RhCl(CO)2) to put too little topology charge on the metal → wrong fqq bond
        // factor + Coulomb (ED39 native gfnff 12.9 mEh above xtb --gfnff).
        if (z_i >= 1 && z_i <= 86 && PeriodicTable::getMetalType(z_i) == 2) {
            constexpr double MCHISHIFT = -0.09;  // gfnff_param.f90:756
            chi(i) -= MCHISHIFT;  // effectively += 0.09
        }

        gam(i) = params_i.gam;
        alpha(i) = params_i.alp;  // Already squared
    }

    // Build AUGMENTED EEQ matrix A (m x m)
    // Claude Generated (Dec 2026, P2-1): on the projected-PCG path the atom block is stored as upper block rows
    // (PackedUpperBlocks, as the Phase-2 matrix since H5: half the memory) and the 0/1 constraint block only as the
    // atom -> fragment map the PCG reads. The PCG product runs the dense tile kernels on views into the block rows
    // (m_ppcg_packed_tiles), so the charges are bitwise those of the full matrix; a direct-solver fallback expands the
    // full A first (m_packed_fallback_expand). Same gate as the packed Phase-2 matrix (size, resolved method, block).
    // B5 (Dec 2026): -gfnff.dev_eeq_p1_test_min_atoms lowers the size gate of the constant + sparse path for validation on
    // small structures (only together with CURCUMA_EEQ_P1_SPARSE); -gfnff.dev_eeq_p1_trace prints the path taken to stderr.
    int p1_min_atoms = kPackedPhase2MinAtoms;
    if (const char* t = curcuma::gfnff::devopt("dev_eeq_p1_test_min_atoms"))
        if (const char* e = curcuma::gfnff::devopt("eeq_p1_sparse"))
            if (std::atoi(e) != 0) p1_min_atoms = std::max(1, std::atoi(t));
    static const bool p1_trace = curcuma::gfnff::devflag("dev_eeq_p1_trace");
    bool p1_packed = topology.has_value() && nfrag > 0 && natoms >= p1_min_atoms
        && !m_method_override
        && resolveMethod(m_solve_method, natoms, nfrag, m_ppcg_min_atoms, m_ppcg_min_nfrag) == EEQSolveMethod::ProjectedPCG
        && ppcgMatvecBlock() == kPpcgMatvecBlockRows
        && !m_sqe_ctx && !m_rec_p1_def;   // merge Dec 19, 2026: rev-gfnff split-charge / P1-definite check need the dense A
    // Claude Generated (Dec 2026, B5): CURCUMA_EEQ_P1_SPARSE=1 stores the Phase-1 matrix as constant + sparse (Phase1Sparse).
    // Only if the far-pair element is the same for every pair, i.e. erf saturates for the largest alpha; else dense.
    bool p1_sparse = false;
    bool p1_per_fragment = false;   // =2: one projected CG per fragment (the far-pair constant drops out, see solve below)
    Phase1Sparse P1S;
    if (p1_packed) {
        const char* e = curcuma::gfnff::devopt("eeq_p1_sparse");
        if (e && std::atoi(e) != 0) {
            double amax = 0.0;
            for (int i = 0; i < natoms; ++i) amax = std::max(amax, static_cast<double>(alpha(i)));
            const double R0 = topologicalDistanceToBohr(kRabdCutoffF);
            if (curcuma_erf(R0 / std::sqrt(2.0 * amax)) == 1.0) {
                p1_sparse = true;
                p1_per_fragment = std::atoi(e) >= 2;
                P1S.c = 1.0 / R0;
                P1S.diag.assign(natoms, 0.0);
            } else
                CurcumaLogger::warn(fmt::format("Phase 1 EEQ: erf not saturated at the far distance (max alpha {:.3f}), "
                                                "using the dense matrix", amax));
        }
    }
    if (!p1_sparse && natoms < kPackedPhase2MinAtoms) p1_packed = false;   // the packed dense layout keeps its size gate
    PackedUpperBlocks P1;                 // P2-1: packed atom block (p1_packed), else empty
    std::vector<int> p1_atom_frag;        // P2-1: atom -> fragment (0-based, -1 none) instead of the constraint rows
    std::vector<double*> p1_rows;         // P2-1: P1.row(i), so the build needs no division per element
    Matrix A;
    // Claude Generated (Dec 2026, P2-3): the packed Phase-2 storage has the same layout (n atoms, ld = natoms + nfrag);
    // Phase 1 borrows it (pass 2 of the q-loop, topology rebuilds) instead of allocating a second 0.5 N^2 block, and
    // hands its block back afterwards, so the Phase-2 build after it reuses the touched pages. Every slot a reader uses
    // is written by the build that precedes the read (Phase 1 here, Phase 2 in calculateFinalCharges); the Phase-2
    // storage is marked inactive. Not with eeq_fp32 / eeq_matrix_free (their Phase 2 keeps no FP64 block).
    const bool p1_share = p1_packed && !p1_sparse && !m_eeq_fp32 && !m_eeq_matrix_free;
    auto p1_swap_storage = [&]() {
        std::swap(P1.n, m_phase2_packed.n);
        P1.off.swap(m_phase2_packed.off);
        P1.stride.swap(m_phase2_packed.stride);
        P1.data.swap(m_phase2_packed.data);
        m_phase2_packed.active = false;
        P1.active = false;
    };
    if (p1_share && m_phase2_packed.data.size() > 0 && !m_phase2_packed.fp32) p1_swap_storage();
    if (p1_sparse) {
        p1_atom_frag.assign(natoms, -1);
    } else if (p1_packed) {
        P1.layout(natoms, m);             // stride and offsets keep the address modulo 64 B of the full m x m matrix
                                          // (keeps a borrowed block of this layout, else frees it and allocates)
        p1_atom_frag.assign(natoms, -1);
        p1_rows.resize(natoms);
        for (int i = 0; i < natoms; ++i) p1_rows[i] = P1.row(i);
    } else {
        A = Matrix::Zero(m, m);
    }
    Vector x = Vector::Zero(m);

    // Phase 1 EEQ diagnostic output (Claude Generated February 2026)
    // Format matches Fortran goedeckera debug output for direct comparison
    if (m_verbosity >= 3 && natoms >= 1) {
        CurcumaLogger::info("\nEEQ_PHASE1_PARAMS: Curcuma Phase 1 EEQ parameters");
        CurcumaLogger::info("EEQ_PHASE1_PARAMS: atom, Z, chieeq, gameeq, sqrt_alpeeq, dxi, nb_count");
        for (int i = 0; i < natoms; ++i) {
            int z_i = atoms[i];
            int nb = (topology.has_value() && i < static_cast<int>(topology->neighbor_lists.size()))
                     ? static_cast<int>(topology->neighbor_lists[i].size()) : 0;
            CurcumaLogger::info(fmt::format("EEQ_PHASE1_PARAMS: {:3d}, {:2d}, {:12.6f}, {:12.6f}, {:12.6f}, {:12.6f}, {:d}",
                i, z_i, chi(i), gam(i), std::sqrt(alpha(i)), dxi(i), nb));
        }
    }

    // 1. Setup RHS and diagonal
    for (int i = 0; i < natoms; ++i) {
        // CRITICAL FIX (Dec 30, 2025, Session 13): CNF term added ONCE, not twice!
        // XTB Phase 1 reference: gfnff_ini2.f90:1184 (goedeckera subroutine)
        // gfnff_ini.f90:411: topo%chieeq = -chi + dxi + CNF*√CN (stored in topo%chieeq)
        // gfnff_ini2.f90:1184: x(i) = topo%chieeq (NO additional CNF!)
        // Total: x = -chi + dxi + CNF*√CN (1× CNF, not 2×!)
        //
        // Our chi(i) already includes CNF term once (line 765), so just use it directly:
        x(i) = chi(i);  // ✅ FIXED: chi already includes CNF from line 765
        if (p1_sparse)
            P1S.diag[i] = gam(i) + TSQRT2PI / std::sqrt(alpha(i));
        else if (p1_packed)
            p1_rows[i][i] = gam(i) + TSQRT2PI / std::sqrt(alpha(i));
        else
            A(i, i) = gam(i) + TSQRT2PI / std::sqrt(alpha(i));
    }

    // (RHS diagnostic moved to full A-matrix diagnostic block below)

    // 2. Setup off-diagonal Coulomb matrix
    //
    // CRITICAL TODO (Dec 28, 2025): XTB uses TOPOLOGICAL distances, NOT geometric!
    // Reference: gfnff_ini.f90:431-461 (Floyd-Warshall shortest-path algorithm)
    //
    // XTB Algorithm:
    //   1. Build bond distance matrix from topology (covalent radii)
    //   2. Floyd-Warshall to compute shortest topological paths
    //   3. Scale by gen%rfgoed1 (typically 1.0-1.2)
    //   4. Use scaled topological distances in EEQ matrix
    //
    // FIXED (Dec 2025): Now uses Floyd-Warshall topological distances when topology provided
    // Impact: Topology charges now match XTB (4-5× smaller than wrong geometric distance version)
    //
    // Geometric distances are SHORTER than topological (direct line vs through bonds)
    // → Larger Coulomb terms → Larger charges → Wrong dispersion
    //
    // Claude Generated December 2025
    if (topology.has_value() && p1_sparse) {
        // Claude Generated (Dec 2026, B5): near pairs only. Same Dijkstra as topologicalDistanceRow (float32 path sums,
        // row i decides the pair (i, j) with j < i, as in the dense build), but only the touched entries are visited
        // and reset, so a row costs O(neighbourhood) instead of O(N).
        const TopoGraph topo_graph = buildTopologicalGraph(atoms, *topology);
        std::vector<std::vector<std::pair<int, double>>> lower(natoms);
        #pragma omp parallel
        {
        std::vector<float> dist(natoms, kRabdCutoffF);
        std::vector<int> touched;
        TopoDijkstraQueue pq;
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < natoms; ++i) {
            touched.clear();
            dist[i] = 0.0f;
            touched.push_back(i);
            pq.push({0.0f, i});
            while (!pq.empty()) {
                auto [d, u] = pq.top();
                pq.pop();
                if (d > dist[u]) continue;
                if (d > kTdistThrF) continue;
                for (const auto& edge : topo_graph[u]) {
                    const float nd = d + edge.weight;
                    if (nd < dist[edge.to]) {
                        if (dist[edge.to] == kRabdCutoffF) touched.push_back(edge.to);
                        dist[edge.to] = nd;
                        pq.push({nd, edge.to});
                    }
                }
            }
            std::sort(touched.begin(), touched.end());
            for (int j : touched) {
                if (j < i && dist[j] <= kTdistThrF) {
                    const double r = topologicalDistanceToBohr(dist[j]);
                    const double gammij = 1.0 / std::sqrt(alpha(i) + alpha(j));
                    lower[i].push_back({j, curcuma_erf(gammij * r) / r - P1S.c});
                }
                dist[j] = kRabdCutoffF;
            }
        }
        }  // omp parallel
        P1S.rowptr.assign(natoms + 1, 0);
        for (int i = 0; i < natoms; ++i)
            for (const auto& [j, v] : lower[i]) { ++P1S.rowptr[i + 1]; ++P1S.rowptr[j + 1]; }
        for (int i = 0; i < natoms; ++i) P1S.rowptr[i + 1] += P1S.rowptr[i];
        P1S.col.resize(P1S.rowptr[natoms]);
        P1S.val.resize(P1S.rowptr[natoms]);
        std::vector<size_t> fill_at(P1S.rowptr.begin(), P1S.rowptr.end() - 1);
        for (int i = 0; i < natoms; ++i) {
            for (const auto& [j, v] : lower[i]) {
                P1S.col[fill_at[i]] = j; P1S.val[fill_at[i]++] = v;
                P1S.col[fill_at[j]] = i; P1S.val[fill_at[j]++] = v;
            }
            std::vector<std::pair<int, double>>().swap(lower[i]);
        }
        if (m_verbosity >= 1)
            CurcumaLogger::info(fmt::format("Phase 1 EEQ: constant + sparse matrix, {:.1f} near pairs per atom, {:.0f} MB "
                                            "(CURCUMA_EEQ_P1_SPARSE)", 0.5 * P1S.col.size() / natoms,
                                            P1S.col.size() * 12.0 / 1048576.0));
    } else if (topology.has_value()) {
        // Use Dijkstra topological distances (sparse graph, O(N·E·logN))
        // Claude Generated (Dec 2026): computed one source row at a time inside the matrix build
        // (per-thread float row + heap) instead of a dense N x N double matrix plus an N^2 float
        // array next to A (peak 2.5 N^2 doubles -> 1.0 at 25k atoms). Row i is the same Dijkstra
        // run as row i of computeTopologicalDistancesSparse, so every r below is bitwise the former
        // topo_dist(i, j).
        const TopoGraph topo_graph = buildTopologicalGraph(atoms, *topology);
        if (m_verbosity >= 3) printTopologicalDistanceHead(topo_graph, natoms);

        // Setup off-diagonal Coulomb matrix with topological distances.
        // Claude Generated (Sep 2026): each (i,j)/(j,i) pair is written by exactly one row i,
        // so the rows can run in parallel with an identical result (7320 atoms: 26.8 M erf
        // evaluations, previously serial in both q-loop passes). The OpenMP team size is the
        // GFN-FF budget opened by GFNFF::calculateTopologyInfo.
        #pragma omp parallel
        {
        std::vector<float> topo_row(natoms);
        TopoDijkstraQueue topo_pq;
        #pragma omp for schedule(dynamic, 32)
        for (int i = 0; i < natoms; ++i) {
            topologicalDistanceRow(i, topo_graph, topo_row.data(), topo_pq);
            // P2-1 (Dec 2026): packed storage keeps (j, i) in row j (j < i) and, inside the diagonal tile of row i
            // (j >= i0), also (i, j); every slot the PCG reads is written exactly once, by this row i.
            const int i0 = p1_packed ? (i / P1.block) * P1.block : 0;
            double* const ri = p1_packed ? p1_rows[i] : nullptr;
            for (int j = 0; j < i; ++j) {
                double r = topologicalDistanceToBohr(topo_row[j]);  // Topological distance in Bohr

                if (r > 1e6) {
                    // Unconnected atoms - use zero Coulomb term
                    if (p1_packed) {
                        p1_rows[j][i] = 0.0;
                        if (j >= i0) ri[j] = 0.0;
                        continue;
                    }
                    A(i, j) = 0.0;
                    A(j, i) = 0.0;
                    continue;
                }

                // J_ij = erf(gamma_ij * r) / r
                // gamma_ij = 1/sqrt(alpha_i + alpha_j)
                double gammij = 1.0 / std::sqrt(alpha(i) + alpha(j));
                double erf_gamma = curcuma_erf(gammij * r);
                double coulomb = erf_gamma / r;

                if (p1_packed) {
                    p1_rows[j][i] = coulomb;
                    if (j >= i0) ri[j] = coulomb;
                    continue;
                }
                A(i, j) = coulomb;
                A(j, i) = coulomb;
            }
        }
        }  // omp parallel
    } else {
        // Fallback to geometric distances (old behavior, acceptable for non-GFN-FF uses like D4)
        // Only warn at high verbosity since this is expected for universal EEQ usage
        if (m_verbosity >= 3) {
            CurcumaLogger::warn("EEQSolver: Using geometric distances (Floyd-Warshall topological distances not available)");
        }

        // CRITICAL FIX (Jan 2, 2026): Also cache geometric distances for Phase 2
        // D4 and other non-GFN-FF users call calculateCharges() without topology
        // Phase 2 needs to reuse whatever distances Phase 1 computed
        Matrix geom_dist = Matrix::Zero(natoms, natoms);

        for (int i = 0; i < natoms; ++i) {
            for (int j = 0; j < i; ++j) {
                double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                double r_sq = dx*dx + dy*dy + dz*dz;
                double r = std::sqrt(r_sq);

                if (r < 1e-10) {
                    CurcumaLogger::error("EEQSolver::calculateTopologyCharges: Zero distance between atoms");
                    return std::vector<Vector>(
                        n_variants, generateFallbackCharges(natoms, total_charge, "zero distance in Phase 1"));
                }

                // Store distance for both Coulomb matrix and cache
                geom_dist(i, j) = r;
                geom_dist(j, i) = r;

                // J_ij = erf(gamma_ij * r) / r
                // gamma_ij = 1/sqrt(alpha_i + alpha_j)
                double gammij = 1.0 / std::sqrt(alpha(i) + alpha(j));
                double erf_gamma = curcuma_erf(gammij * r);
                double coulomb = erf_gamma / r;

                A(i, j) = coulomb;
                A(j, i) = coulomb;
            }
        }

        // Cache geometric distances for Phase 2 reuse
    }

    // 3. Setup fragment charge constraints
    // A1 (Jul 2026): the constraint PATTERN depends on fraglist/nfrag only. The
    // qfrag-dependent part is the RHS entry x(natoms+f), which is (re)written per
    // variant in the solve loop below — that is what makes multi-RHS reuse exact.
    for (int f = 0; f < nfrag; ++f) {
        int row = natoms + f;
        double q_target = (topology.has_value() && f < static_cast<int>(topology->qfrag.size()))
                         ? topology->qfrag[f]
                         : (f == 0 ? static_cast<double>(total_charge) : 0.0);

        x(row) = q_target;

        for (int j = 0; j < natoms; ++j) {
            bool in_fragment = false;
            if (topology.has_value() && j < static_cast<int>(topology->fraglist.size())) {
                in_fragment = (topology->fraglist[j] == f + 1); // 1-indexed
            } else {
                in_fragment = (f == 0); // Default all atoms to first fragment
            }

            if (in_fragment) {
                if (p1_packed) {   // P2-1 (Dec 2026): the map the PCG reads instead of the 0/1 rows
                    p1_atom_frag[j] = f;
                    continue;
                }
                A(row, j) = 1.0;
                A(j, row) = 1.0;
            }
        }
    }

    if (eeqMemCheckpointOn()) {   // P1 (Dec 2026): what lives next to the Phase-1 matrix
        auto items = memoryReport();
        items.emplace_back("phase1_A", static_cast<size_t>(A.size()) * sizeof(double));
        items.emplace_back("phase1_packed", static_cast<size_t>(P1.data.size()) * sizeof(double));
        eeqMemCheckpoint("p1_matrix_built", items);
    }

    // 4. Solve augmented system
    // Claude Generated (March 2026): Full A-matrix diagnostic for HCN investigation
    if (m_verbosity >= 3 && natoms <= 10) {
        std::cerr << "\n========== PHASE 1 EEQ FULL DIAGNOSTICS ==========" << std::endl;

        // Print topological distances (Dec 2026: recomputed here, the build above keeps no matrix)
        Matrix topo_dist;
        if (topology.has_value()) {
            const TopoGraph g = buildTopologicalGraph(atoms, *topology);
            std::vector<float> row(natoms);
            TopoDijkstraQueue pq;
            topo_dist.resize(natoms, natoms);
            for (int i = 0; i < natoms; ++i) {
                topologicalDistanceRow(i, g, row.data(), pq);
                for (int j = 0; j < natoms; ++j) topo_dist(i, j) = topologicalDistanceToBohr(row[j]);
            }
        }
        if (topology.has_value()) {
            std::cerr << "\nTopological distances (Bohr):" << std::endl;
            for (int i = 0; i < natoms; ++i) {
                for (int j = 0; j < i; ++j) {
                    double d = topo_dist(i, j);
                    if (d < 1e6)
                        std::cerr << fmt::format("  d_topo[{},{}] = {:12.6f}", i, j, d) << std::endl;
                }
            }
        }

        // Print per-atom parameter decomposition
        std::cerr << "\nPer-atom parameters:" << std::endl;
        for (int i = 0; i < natoms; ++i) {
            std::cerr << fmt::format("  Atom {:2d} (Z={:2d}): gam={:12.6f}  TSQRT2PI/sqrt(alp)={:12.6f}  A(i,i)={:12.6f}",
                i, atoms[i], gam(i), TSQRT2PI / std::sqrt(alpha(i)), A(i, i)) << std::endl;
        }

        // Print off-diagonal decomposition
        std::cerr << "\nOff-diagonal elements:" << std::endl;
        for (int i = 0; i < natoms; ++i) {
            for (int j = 0; j < i; ++j) {
                double gammij = 1.0 / std::sqrt(alpha(i) + alpha(j));
                double r = topology.has_value() ? topo_dist(i, j) : 0.0;
                std::cerr << fmt::format("  A[{},{}] = {:12.6f}  (gammij={:12.6f}, r={:12.6f}, erf={:12.6f})",
                    i, j, A(i, j), gammij, r, curcuma_erf(gammij * r)) << std::endl;
            }
        }

        // Print complete A-matrix
        std::cerr << "\nComplete A matrix (" << m << "x" << m << "):" << std::endl;
        for (int i = 0; i < m; ++i) {
            std::cerr << fmt::format("  Row {:2d}:", i);
            for (int j = 0; j < m; ++j) {
                std::cerr << fmt::format(" {:12.6f}", A(i, j));
            }
            std::cerr << std::endl;
        }

        // Print RHS vector
        std::cerr << "\nRHS vector x:" << std::endl;
        for (int i = 0; i < m; ++i) {
            std::cerr << fmt::format("  x({:2d}) = {:12.6f}", i, x(i)) << std::endl;
        }
        std::cerr << "==================================================" << std::endl;
    }

    // Claude Generated (Dec 2026, B5): Phase 1 fragment by fragment. With A = c J + B (J all ones, B = S + diag(A_ii - c))
    // the term c J q = c Q 1 is fixed by the constraints (Q = total charge) and only shifts the Lagrange multipliers, and
    // B has no entries between atoms without a short bond path. If no entry of B connects two constraint fragments, the
    // problem is exactly one independent constrained solve per fragment: projected CG with the Jacobi constraint
    // preconditioner of solveWithProjectedPCG. Each fragment is solved serially by one thread (thread-count independent).
    // Returns an empty vector (-> global solve) if the blocks are coupled or a fragment does not converge.
    std::vector<int> p1f_ptr, p1f_atoms, p1f_local;
    if (p1_per_fragment) {
        bool separable = true;
        for (int i = 0; i < natoms && separable; ++i) {
            if (p1_atom_frag[i] < 0) { separable = false; break; }
            for (size_t k = P1S.rowptr[i]; k < P1S.rowptr[i + 1]; ++k)
                if (p1_atom_frag[P1S.col[k]] != p1_atom_frag[i]) { separable = false; break; }
        }
        if (separable) {
            p1f_ptr.assign(nfrag + 1, 0);
            p1f_atoms.resize(natoms);
            p1f_local.resize(natoms);
            for (int i = 0; i < natoms; ++i) ++p1f_ptr[p1_atom_frag[i] + 1];
            for (int f = 0; f < nfrag; ++f) p1f_ptr[f + 1] += p1f_ptr[f];
            std::vector<int> at(p1f_ptr.begin(), p1f_ptr.end() - 1);
            for (int i = 0; i < natoms; ++i) {
                const int f = p1_atom_frag[i];
                p1f_local[i] = at[f] - p1f_ptr[f];
                p1f_atoms[at[f]++] = i;
            }
        } else {
            p1_per_fragment = false;
            if (m_verbosity >= 1)
                CurcumaLogger::info("Phase 1 EEQ: constraint fragments are coupled by short bond paths, using the global solve");
        }
    }
    auto solve_per_fragment = [&](const Vector& rhs) -> Vector {
        const auto t_start = std::chrono::steady_clock::now();
        Vector out(natoms);
        std::atomic<bool> ok(true);
        std::atomic<int> max_iters(0);
        #pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads > 0 ? num_threads : 1)
        for (int f = 0; f < nfrag; ++f) {
            if (!ok.load()) continue;
            const int a0 = p1f_ptr[f], n = p1f_ptr[f + 1] - a0;
            if (n == 0) { ok = false; continue; }
            const int* at = p1f_atoms.data() + a0;
            Eigen::VectorXd b(n), Minv(n), q(n), r(n), z(n), pv(n), Ap(n);
            for (int k = 0; k < n; ++k) { b(k) = rhs(at[k]); Minv(k) = 1.0 / P1S.diag[at[k]]; }
            const double sM = Minv.sum();
            auto matvec = [&](const Eigen::VectorXd& v, Eigen::VectorXd& y) {
                for (int k = 0; k < n; ++k) {
                    const int i = at[k];
                    double acc = (P1S.diag[i] - P1S.c) * v(k);
                    for (size_t e = P1S.rowptr[i]; e < P1S.rowptr[i + 1]; ++e) acc += P1S.val[e] * v(p1f_local[P1S.col[e]]);
                    y(k) = acc;
                }
            };
            auto project = [&](Eigen::VectorXd& v) { v.array() -= v.sum() / n; };
            auto precondition = [&]() {
                z = Minv.cwiseProduct(r);
                z -= Minv * (z.sum() / sM);
            };
            q.setConstant(rhs(natoms + f) / n);
            matvec(q, Ap);
            r = b - Ap;
            project(r);
            const double tol_abs = m_ppcg_tol * (b.norm() + 1.0);
            int it = 0;
            bool conv = r.norm() <= tol_abs;
            if (!conv) {
                precondition();
                pv = z;
                double rz = r.dot(z);
                while (it < m_ppcg_max_iter) {
                    matvec(pv, Ap);
                    const double pAp = pv.dot(Ap);
                    if (!(pAp > 0.0)) break;
                    const double a = rz / pAp;
                    q += a * pv;
                    r -= a * Ap;
                    project(r);
                    ++it;
                    if (r.norm() <= tol_abs) { conv = true; break; }
                    precondition();
                    const double rz_new = r.dot(z);
                    pv = z + (rz_new / rz) * pv;
                    rz = rz_new;
                }
            }
            if (!conv || !q.allFinite()) { ok = false; continue; }
            int seen = max_iters.load();
            while (it > seen && !max_iters.compare_exchange_weak(seen, it)) {}
            for (int k = 0; k < n; ++k) out(at[k]) = q(k);
        }
        if (!ok.load()) {
            CurcumaLogger::warn("Phase 1 EEQ: a fragment solve did not converge, using the global solve");
            return Vector();
        }
        if (m_verbosity >= 1)
            CurcumaLogger::info(fmt::format("Phase 1 EEQ: {} independent fragment solves, at most {} CG iterations, {:.2f} s",
                                            nfrag, max_iters.load(),
                                            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()));
        return out;
    };

    // A1 (Jul 2026): solve the SAME system for each fragment-charge assignment.
    // Only the constraint rows of the RHS differ between variants.
    std::vector<Vector> results;
    results.reserve(n_variants);

    for (int v = 0; v < n_variants; ++v) {
    if (!qfrag_variants.empty()) {
        const std::vector<double>& qf = qfrag_variants[v];
        for (int f = 0; f < nfrag; ++f) {
            x(natoms + f) = (f < static_cast<int>(qf.size()))
                                ? qf[f]
                                : (f == 0 ? static_cast<double>(total_charge) : 0.0);
        }
    }

    // Claude Generated (March 2026): Use configurable solver dispatch instead of hardcoded LU
    // This allows the user to select solve_method (lu, schur_cholesky, pcg, auto) for Phase 1 too
    // Claude Generated (WP2, May 2026): forward pool/num_threads so Stage-4 batched LU runs in parallel
    // Sep 2026: same BLAS-thread guard as the Phase-2 solve. Without it the Phase-1 dpotrf/
    // dpotrs ran with OpenBLAS's default thread count (all cores), which made the topology
    // charges differ by ~1e-13 depending on machine load (threaded kernels reassociate) and
    // turned the 10 ps MD tests into load-dependent coin flips.
    Vector topology_charges;
    if (p1_per_fragment && A.size() == 0) topology_charges = solve_per_fragment(x);
    if (p1_trace)
        std::fprintf(stderr, "P1PATH %s natoms=%d nfrag=%d\n",
                     topology_charges.size() == natoms ? "per_fragment" : (p1_sparse && A.size() == 0 ? "global_sparse" : "dense"),
                     natoms, nfrag);
    if (topology_charges.size() != natoms) {
        curcuma::ScopedBlasThreads _blas_threads(num_threads > 0 ? num_threads : 1);
        // Dec 2026 (H19): the projected PCG of Phase 1 gets the caller's pool and thread budget, as Phase 2 does.
        // Before, its matvec ran on whatever m_ppcg_threads the last Phase-2 solve had left (1 on the first
        // q-loop pass: serial). The matvec result does not depend on the thread count (fixed tiles and order).
        // No geometry is handed over, so the local-inverse preconditioner stays off here as before.
        CxxThreadPool* const saved_pool = m_ppcg_pool;
        const int saved_threads = m_ppcg_threads;
        m_ppcg_pool = pool;
        m_ppcg_threads = num_threads > 0 ? num_threads : 1;
        // P2-1 (Dec 2026): hand the packed matrix and its fragment map to the PCG; after a fallback expansion
        // (P1.data freed, A full) a further variant runs on the full A as before.
        const bool use_p1 = p1_packed && A.size() == 0;
        const std::vector<int>* const saved_atom_frag = m_ppcg_atom_frag;
        auto restore_p1 = [&]() {
            m_ppcg_packed = nullptr;
            m_ppcg_sparse = nullptr;
            m_ppcg_packed_tiles = false;
            m_packed_fallback_expand = nullptr;
            m_ppcg_atom_frag = saved_atom_frag;
        };
        if (use_p1) {
            if (p1_sparse) m_ppcg_sparse = &P1S;
            else { m_ppcg_packed = &P1; m_ppcg_packed_tiles = true; }
            m_ppcg_atom_frag = &p1_atom_frag;
            m_packed_fallback_expand = [&]() {
                // Full augmented A with the values of the dense build: both triangles, constraint rows, zeros elsewhere.
                A = Matrix::Zero(m, m);
                if (p1_sparse) {
                    A.topLeftCorner(natoms, natoms).setConstant(P1S.c);
                    for (int i = 0; i < natoms; ++i) {
                        for (size_t k = P1S.rowptr[i]; k < P1S.rowptr[i + 1]; ++k) A(i, P1S.col[k]) += P1S.val[k];
                        A(i, i) = P1S.diag[i];
                    }
                } else
                for (int i = 0; i < natoms; ++i) {
                    const double* r = P1.row(i);
                    for (int j = i; j < natoms; ++j) {
                        A(i, j) = r[j];
                        A(j, i) = r[j];
                    }
                }
                for (int j = 0; j < natoms; ++j) {
                    const int f = p1_atom_frag[j];
                    if (f >= 0) {
                        A(natoms + f, j) = 1.0;
                        A(j, natoms + f) = 1.0;
                    }
                }
                Eigen::VectorXd().swap(P1.data);
            };
        }
        try {
            // Merge Dec 19, 2026: the rev-gfnff split-charge hook (revgfnff) inside the H19/P2-1 pool hand-over
            // (feature/gfnff-large-systems). The packed/sparse Phase-1 storage is off while m_sqe_ctx is set (see
            // p1_packed), so A is the dense matrix the split-charge solve reads.
            // rev-gfnff P2 (Claude Generated, Sep 23, 2026): the split-charge model on the Phase-1
            // matrix (calculateTopologySplitCharges / calculateTopologyChemicalPotential install
            // the context). Same hook, same A/x semantics as the Phase-2 one in
            // calculateFinalCharges: A q = x with x = chieeq, so kappa = 0 on a connected graph
            // reproduces the constrained solve below.
            if (m_sqe_ctx && m_sqe_ctx->q0 && m_sqe_ctx->q0->size() == natoms) {
                const MatrixCRef A_nn = A.topLeftCorner(natoms, natoms);
                topology_charges = solveSplitChargeSystem(A_nn, x.head(natoms), natoms, *m_sqe_ctx);
            } else {
                topology_charges = dispatchSolve(A, x, natoms, nfrag, total_charge, pool, num_threads, "topology charges");
            }
        } catch (...) {
            m_ppcg_pool = saved_pool;
            m_ppcg_threads = saved_threads;
            if (use_p1) restore_p1();
            throw;
        }
        m_ppcg_pool = saved_pool;
        m_ppcg_threads = saved_threads;
        if (use_p1) restore_p1();

    }
    // Claude Generated (Nov 2026, rev_react_p1_definite): the EEQ functional chi q + 1/2 q A q has a minimum on the
    // constraint set only if A_nn is positive definite on it; Z^T A Z with Z the per-fragment difference basis
    // (e_a - e_first) has the same inertia as the projection (Sylvester), so one Cholesky decides it.
    if (m_rec_p1_def && natoms > 1 && A.rows() >= natoms) {   // merge Dec 19: dense A only (p1_packed is off with m_rec_p1_def)
        std::vector<std::vector<int>> members(nfrag);
        for (int j = 0; j < natoms; ++j) {
            int f = 0;
            if (topology.has_value() && j < static_cast<int>(topology->fraglist.size()))
                f = topology->fraglist[j] - 1;
            if (f >= 0 && f < nfrag)
                members[f].push_back(j);
        }
        std::vector<std::pair<int, int>> zc; // (atom, first atom of its fragment)
        for (const auto& m : members)
            for (size_t q = 1; q < m.size(); ++q)
                zc.push_back({ m[q], m[0] });
        const int nz = static_cast<int>(zc.size());
        if (nz > 0) {
            Matrix P(nz, nz);
            for (int a = 0; a < nz; ++a)
                for (int b = 0; b <= a; ++b) {
                    const int i1 = zc[a].first, i0 = zc[a].second, j1 = zc[b].first, j0 = zc[b].second;
                    const double v = A(i1, j1) - A(i1, j0) - A(i0, j1) + A(i0, j0);
                    P(a, b) = v;
                    P(b, a) = v;
                }
            Eigen::LLT<Matrix> llt(P);
            if (llt.info() != Eigen::Success)
                m_p1_indef_seen = true;
        }
    }
    if (eeqMemCheckpointOn()) {   // P1 (Dec 2026)
        auto items = memoryReport();
        items.emplace_back("phase1_A", static_cast<size_t>(A.size()) * sizeof(double));
        items.emplace_back("phase1_packed", static_cast<size_t>(P1.data.size()) * sizeof(double));
        eeqMemCheckpoint("p1_after_solve", items);
    }

    // Claude Generated (March 2026): Print Phase 1 charge summary
    if (m_verbosity >= 3 && natoms <= 10) {
        std::cerr << "\nPhase 1 charges:" << std::endl;
        for (int i = 0; i < natoms; ++i) {
            std::cerr << fmt::format("  q({:2d}) = {:12.6f}  (Z={:2d})", i, topology_charges(i), atoms[i]) << std::endl;
        }
        std::cerr << fmt::format("  charge sum = {:12.6f}", topology_charges.sum()) << std::endl;
    }

    // Empty return signals solver failure — fall back to uniform charges for Phase 1
    // (uniform is the only available fallback here since no topology_charges exist yet)
    if (topology_charges.size() != natoms) {
        if (m_allow_unconverged) {
            CurcumaLogger::warn(fmt::format("Phase 1 EEQ: solver did not converge for N={} (allow_unconverged_charges=true)", natoms));
        } else {
            CurcumaLogger::error(fmt::format("Phase 1 EEQ: solver failed for N={}", natoms));
        }
        results.push_back(generateFallbackCharges(natoms, total_charge, "Phase 1 solver failure"));
        continue;
    }

    // Check for NaN/Inf - fallback to uniform charges instead of hard fail
    bool invalid_charge = false;
    for (int i = 0; i < natoms; ++i) {
        if (std::isnan(topology_charges[i]) || std::isinf(topology_charges[i])) {
            if (m_allow_unconverged) {
                CurcumaLogger::warn(fmt::format("Phase 1 EEQ: Invalid charge[{}] = {} (Z={}) (allow_unconverged_charges=true)",
                                                i, topology_charges[i], atoms[i]));
            } else {
                CurcumaLogger::error(fmt::format("Phase 1 EEQ: Invalid charge[{}] = {} (Z={})",
                                                 i, topology_charges[i], atoms[i]));
            }
            topology_charges = generateFallbackCharges(natoms, total_charge, "NaN/Inf in Phase 1 solution");
            invalid_charge = true;
            break;
        }
    }
    if (invalid_charge) {
        results.push_back(topology_charges);
        continue;
    }

    // Phase 1 charge diagnostic output (Claude Generated February 2026)
    if (m_verbosity >= 2) {
        CurcumaLogger::info("Phase 1 EEQ: Topology charges calculated");
        for (int i = 0; i < std::min(5, natoms); ++i) {
            CurcumaLogger::result(fmt::format("Atom {} qa = {:.6f}", i, topology_charges(i)));
        }
    }
    if (m_verbosity >= 3) {
        CurcumaLogger::info("\nEEQ_PHASE1_CHARGES: atom, Z, qa");
        for (int i = 0; i < natoms; ++i) {
            CurcumaLogger::info(fmt::format("EEQ_PHASE1_CHARGES: {:3d}, {:2d}, {:12.6f}",
                i, atoms[i], topology_charges(i)));
        }
        double sum_q = topology_charges.sum();
        CurcumaLogger::info(fmt::format("EEQ_PHASE1_CHARGES: sum = {:.6f}", sum_q));
    }

    results.push_back(std::move(topology_charges));
    }  // end variant loop (A1)

    // P2-3 (Dec 2026): hand the block to the Phase-2 storage (empty after a fallback expansion: nothing to hand).
    if (p1_share && P1.data.size() > 0 && m_phase2_packed.data.size() == 0 && !m_phase2_packed.fp32) p1_swap_storage();
    return results;
}

// ===== Multi-Source Dijkstra Topological Distances (Performance Replacement) =====
// Claude Generated (March 2026): O(N·E·logN) replacement for O(N³) Floyd-Warshall
// For sparse molecular graphs (degree ~3-4), this is ~50-100× faster for N>500

Matrix EEQSolver::computeTopologicalDistancesSparse(
    const std::vector<int>& atoms,
    const TopologyInput& topology
) const {
    const int natoms = atoms.size();

    // Claude Generated (Dec 2026): row-wise. The former version filled a flat float array of
    // natoms*natoms entries (int index, overflow above 46340 atoms; 0.5 N^2 doubles of memory next
    // to the result) and converted it afterwards. Each source row is an independent Dijkstra run, so
    // computing it into a per-thread row buffer and converting it at once gives the same values.
    const auto graph = buildTopologicalGraph(atoms, topology);

    Matrix result(natoms, natoms);
    #pragma omp parallel
    {
        std::vector<float> row(natoms);
        TopoDijkstraQueue pq;
        #pragma omp for schedule(dynamic)
        for (int src = 0; src < natoms; ++src) {
            topologicalDistanceRow(src, graph, row.data(), pq);
            for (int j = 0; j < natoms; ++j)
                result(src, j) = topologicalDistanceToBohr(row[j]);
        }
    }

    if (m_verbosity >= 3) printTopologicalDistanceHead(graph, natoms);

    return result;
}

// ===== Phase 2: Final Refined Charges =====
// CRITICAL REQUIREMENT (Jan 2, 2026):
//   Phase 2 MUST use cached topological distances from Phase 1!
//   XTB reference (gfnff_ini2.f90:1189-1199) uses same 'pair' array for both phases.
//   Using geometric distances here causes 1.5e-3 RMS charge error (4.0e-3 max on oxygen).
//
// Algorithm:
//   1. Apply environment corrections: dxi, dgam
//   2. Calculate charge-dependent alpha: (alpha_base + ff*qa)²
//   3. Build Coulomb matrix A with TOPOLOGICAL distances from Phase 1
//   4. Solve linear system A*q = x for final charges
//
// Reference: XTB gfnff_ini.f90:693-707, gfnff_ini2.f90:1140-1246
// Claude Generated - December 2025, Updated January 2, 2026

// PCG convergence bookkeeping (printed once per Phase-2 solve, verbosity-gated).
void EEQSolver::printConvergenceSummary() {
    if (m_pcg_total_calls == 0) return;
    if (m_pcg_nonconv_calls > 0 && m_verbosity >= 1) {
        int conv = m_pcg_total_calls - m_pcg_nonconv_calls;
        CurcumaLogger::warn(fmt::format(
            "EEQ PCG: {}/{} converged, {} not (worst |r|={:.2e}, {} iters total)",
            conv, m_pcg_total_calls, m_pcg_nonconv_calls,
            m_pcg_worst_residual, m_pcg_total_iters));
    } else if (m_pcg_nonconv_calls == 0 && m_verbosity >= 2) {
        CurcumaLogger::info(fmt::format(
            "EEQ PCG: {}/{} converged ({} iters total)",
            m_pcg_total_calls, m_pcg_total_calls, m_pcg_total_iters));
    }
    if (m_ppcg_localinv && m_verbosity >= 2)
        CurcumaLogger::info(fmt::format(
            "EEQ ppcg localinv: {} builds ({:.1f} ms in total), {} rejected builds, {} CG fallbacks to Jacobi, {} clamp repairs{}",
            m_localinv_builds, m_localinv_build_ms_total, m_localinv_build_failures, m_localinv_runtime_fallbacks, m_localinv_clamps,
            m_localinv ? fmt::format(", last: {:.1f} entries/row, block {:.0f} atoms", m_localinv->nnz_per_row,
                                     m_localinv->mean_block) : std::string()));
    resetConvergenceStats();
}

void EEQSolver::resetConvergenceStats() {
    m_pcg_total_calls = 0;
    m_pcg_nonconv_calls = 0;
    m_pcg_total_iters = 0;
    m_pcg_worst_residual = 0.0;
}

// Claude Generated (Dec 4, 2026): process-wide counters of rejected Phase-2 solves (see eeq_solver.h). Counters only.
static std::atomic<long long> s_phase2_implausible_count{0};
static std::atomic<long long> s_phase2_ratio_reject_count{0};
long long EEQSolver::phase2ImplausibleCount() { return s_phase2_implausible_count.load(std::memory_order_relaxed); }
long long EEQSolver::phase2RatioRejectCount() { return s_phase2_ratio_reject_count.load(std::memory_order_relaxed); }

void EEQSolver::phase2ChiGam(const std::vector<int>& atoms, const Matrix& geometry_bohr, const Vector& topology_charges,
    const Vector& cn, const std::vector<int>& hybridization, const std::optional<TopologyInput>& topology,
    std::vector<double>& chi_static, std::vector<double>& gam)
{
    // Claude Generated (Dec 4, 2026): the statements of calculateFinalCharges() (use_corrections true) up to the RHS
    const int natoms = atoms.size();
    Vector dxi = calculateDxi(atoms, geometry_bohr, cn, topology);
    std::vector<bool> is_pi_atom = detectPiSystem(atoms, hybridization, topology);
    std::vector<bool> is_amide = detectAmideNitrogens(atoms, hybridization, is_pi_atom, topology, cn, m_dgam_pi_membership);
    std::vector<bool> is_amide_for_h = detectAmideNitrogens(atoms, hybridization, is_pi_atom, topology, cn, /*exact_pi_membership=*/true);
    std::vector<bool> is_amide_h = detectAmideHydrogens(atoms, hybridization, is_amide_for_h, topology);
    Vector dgam = calculateDgam(atoms, topology_charges, hybridization, is_pi_atom, is_amide, topology);
    chi_static.resize(natoms);
    gam.resize(natoms);
    for (int i = 0; i < natoms; ++i) {
        const int z_i = atoms[i];
        EEQParameters params_i = getParameters(z_i, cn(i));
        double chi_corrected = -params_i.chi + dxi(i);
        if (z_i == 1 && is_amide_h[i])
            chi_corrected -= 0.02;
        chi_static[i] = chi_corrected;
        gam[i] = params_i.gam + dgam(i);
    }
}

Vector EEQSolver::calculateFinalCharges(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& topology_charges,
    const Vector& cn,
    const std::vector<int>& hybridization,
    const std::optional<TopologyInput>& topology,
    bool use_corrections,
    const std::optional<Vector>& alpeeq,
    CxxThreadPool* pool,
    int num_threads)
{
    const int natoms = atoms.size();
    const double TSQRT2PI = 0.797884560802866;  // sqrt(2/π)

    // Claude Generated (April 2026): skip_phase2 option — bypass Phase 2 entirely
    if (m_skip_phase2) {
        if (m_verbosity >= 1) {
            CurcumaLogger::warn("EEQSolver: skip_phase2=true - bypassing Phase 2 refinement, using Phase 1 topology charges");
        }
        return topology_charges;
    }

    // Claude Generated (Jun 2026): a previously-implausible Phase-2 result no longer
    // permanently freezes the charges. We always re-attempt Phase-2 so a single transient
    // bad geometry (a close contact during a hot MD or aggressive opt step) does not demote
    // the run to fixed Phase-1 charges forever — the force field stays polarizing. A bad
    // individual step still falls back to Phase-1 via the per-step plausibility guard, and
    // m_phase2_historically_implausible is reset on the next plausible solve.
    // See docs/GFNFF_POLARIZATION_AUDIT.md.

    const auto t_p2_start = std::chrono::high_resolution_clock::now();
    // Claude Generated (Dec 2026, large-system profiling): phase stamps at verbosity >= 3 only;
    // timing only, no value below depends on it. The guard switches the flag off on every exit.
    using p2clk = std::chrono::high_resolution_clock;
    m_p2prof_on = CurcumaLogger::get_verbosity() >= 3;
    if (m_p2prof_on) {
        m_p2prof = Phase2Profile{};
        m_p2prof.natoms = natoms;
    }
    struct P2ProfOff {
        bool& flag;
        ~P2ProfOff() { flag = false; }
    } p2prof_off{ m_p2prof_on };
    auto p2now = [this]() { return m_p2prof_on ? p2clk::now() : p2clk::time_point{}; };
    auto p2ms = [](p2clk::time_point a, p2clk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    if (m_verbosity >= 2) {
        fmt::print(stderr, "[EEQ] Phase 2: preparing corrections (dxi, dgam, pi/amide detection)...\n");
    }

    // CRITICAL FIX (Jan 4, 2026): Only use corrections if explicitly requested
    // gfnff_final.cpp achieves 0.0000025 e accuracy using ONLY base parameters (NO dxi, NO dgam)
    // Curcuma's complex corrections add noise instead of improving accuracy
    Vector dxi = use_corrections ? calculateDxi(atoms, geometry_bohr, cn, topology) : Vector::Zero(natoms);

    // Claude Generated (January 17, 2026): Detect pi-system and amide nitrogens for dgam
    std::vector<bool> is_pi_atom = use_corrections ? detectPiSystem(atoms, hybridization, topology) : std::vector<bool>(natoms, false);
    std::vector<bool> is_amide = use_corrections ? detectAmideNitrogens(atoms, hybridization, is_pi_atom, topology, cn, m_dgam_pi_membership) : std::vector<bool>(natoms, false);
    // Claude Generated (February 2026): Proper amideH detection for Phase 2 chi correction
    // Reference: Fortran gfnff_ini.f90:717 uses amideH() function from gfnff_ini2.f90:1575
    // Requires: H with 1 neighbor, that neighbor is amide N, amide N has exactly 1 sp3 C
    // Claude Generated (Sep 2026, S30L-CI system 17): amideH()'s internal amide() call uses
    // piadr2 (true pi membership), NOT the piadr index-cutoff `is_amide` above - reusing
    // `is_amide` here silently dropped the -0.02 amide-H chi correction whenever a
    // molecule's pi atoms weren't exactly atoms 1..npiall (e.g. a plain cyclic bis-amide
    // with an sp3 CH2 interleaved between the two amide units), overpolarizing the amide N
    // and its H by ~0.03-0.04 e and costing ~5 kcal/mol in the Coulomb term. See
    // detectAmideNitrogens()'s exact_pi_membership parameter for the full explanation.
    std::vector<bool> is_amide_for_h = use_corrections
        ? detectAmideNitrogens(atoms, hybridization, is_pi_atom, topology, cn, /*exact_pi_membership=*/true)
        : std::vector<bool>(natoms, false);
    std::vector<bool> is_amide_h = use_corrections ? detectAmideHydrogens(atoms, hybridization, is_amide_for_h, topology) : std::vector<bool>(natoms, false);

    Vector dgam = use_corrections ? calculateDgam(atoms, topology_charges, hybridization, is_pi_atom, is_amide, topology) : Vector::Zero(natoms);

    // DEBUG: Print topology charges used for dgam
    if (m_verbosity >= 3) {
        std::cerr << "\n=== Phase 2 Topology Charges (used for dgam) ===" << std::endl;
        for (int i = 0; i < std::min(3, natoms); ++i) {
            std::cerr << "Atom " << i << " (Z=" << atoms[i] << "): qa = " << topology_charges(i)
                      << ", dgam = " << dgam(i) << std::endl;
        }
        std::cerr << "================================================\n" << std::endl;
    }

    // Initialize final_charges variable (will be overwritten by solve)
    Vector final_charges;

    // Augmented system size: n atoms + n fragments
    int nfrag = topology.has_value() ? topology->nfrag : 1;
    int m = natoms + nfrag;

    // Claude Generated (December 2025, Session 13): Pre-calculate CONSTANT corrected parameters
    // chi and gam are constant. Alpha is calculated ONCE using topology_charges (Phase 1).
    Vector chi_corrected(natoms);
    Vector gam_corrected(natoms);

    for (int i = 0; i < natoms; ++i) {
        int z_i = atoms[i];
        EEQParameters params_i = getParameters(z_i, cn(i));

        // CRITICAL FIX (Session 11 - CORRECTED): chi_corrected WITHOUT CNF!
        // Reference: XTB gfnff_ini.f90:696 (Phase 2)
        // chieeq = -χ + dxi (OHNE CNF!)
        // Then RHS adds CNF once: x = chieeq + CNF·√CN = -χ + dxi + CNF·√CN
        chi_corrected(i) = -params_i.chi + dxi(i);  // WITHOUT CNF!
        gam_corrected(i) = params_i.gam + dgam(i);
    }
    if (m_p2prof_on) {
        m_p2prof.nfrag = nfrag;
        m_p2prof.corrections_ms = p2ms(t_p2_start, p2clk::now());
    }

    // ===== CRITICAL (Jan 5, 2026): Phase 2 uses GEOMETRIC distances (from XYZ) =====
    // Reference: CHARGE_DATAFLOW.md - "Echte Distanzen aus Koordinaten (xyz)"
    // Reference: Fortran gfnff_engrad.F90:341 - goed_gfnff receives sqrab, srab (geometric!)
    //
    // ARCHITECTURE DIFFERENCE:
    //   Phase 1 (goedeckera):  Topological distances (Floyd-Warshall bond graph)
    //   Phase 2 (goed_gfnff):  Geometric distances (real xyz coordinates)
    //
    // WHY DIFFERENT?
    //   Phase 1: Topology-based for initial parameter generation
    //   Phase 2: Geometry-dependent for energy/gradient calculation
    //   This is BY DESIGN - not a bug!
    //
    // REGRESSION FIXED:
    //   Jan 2, 2026 "fix" used topological distances → 1.53e-02 RMS error (10× WORSE!)
    //   Jan 5, 2026: Reverted to geometric distances → expect 1.5e-3 RMS error
    //
    // WP-EEQ-Cache (May 2026): expose geometry/CN so solveWithSchurCholesky can check cache.
    // Skip the ~45 KB/step copy when the cache is disabled (eps <= 0).
    if (m_refactor_eps > 0.0) {
        m_pending_geometry = geometry_bohr;
        m_pending_cn       = cn;
    }

    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B3): with a periodic cell and coulomb_ewald the
    // Coulomb block is the Ewald matrix; no distance buffer, no tile build, no matrix cache (own function).
    if (m_ewald) {
        if (m_reaction_field)
            throw std::runtime_error("EEQSolver: the periodic (Ewald) EEQ cannot be combined with an implicit-solvation reaction field");
        if (m_config.get<bool>("use_iterative_refinement", false))
            throw std::runtime_error("EEQSolver: use_iterative_refinement is not available with the periodic (Ewald) EEQ");
        Vector alpha_corrected(natoms);
        if (alpeeq.has_value() && alpeeq->size() == natoms) {
            alpha_corrected = *alpeeq;
        } else {
            for (int i = 0; i < natoms; ++i) {   // same fallback as the non-periodic loop below (base alpha^2)
                const int z_i = atoms[i];
                double alpha_base = (z_i >= 1 && z_i <= 86) ? m_tables->alpha_eeq[z_i - 1] : 0.903430;  // runtime tables (F1.12 correction)
                if (z_i == 6) alpha_base = 0.906988;
                else if (z_i == 8) alpha_base = 0.915779;
                alpha_corrected(i) = alpha_base * alpha_base;
            }
        }
        return calculateFinalChargesPeriodic(atoms, geometry_bohr, total_charge, topology_charges, cn, topology,
            chi_corrected, gam_corrected, alpha_corrected, is_amide_h, pool, num_threads);
    }

    // Claude Generated (Mar 2026): Pre-allocated distance buffer — avoids 13 MB alloc per step (N=1280)
    // WP-FF-Packed-Triangular (May 2026): buffer is now packed lower-triangular (N(N+1)/2 doubles).
    const auto t_p2_srab = p2now();
    // Dec 2026 (H5): on the projected-PCG path A_nn is stored as upper block rows only (half the memory, half
    // the writes of the build); the constraint block is deferred there anyway. Off for the cases that read the
    // full matrix: reaction field (added to the full block), matrix cache, small-system diagnostics, a direct
    // or overridden method, another matvec block size, and below the tiled plausibility threshold.
    // C1 (Dec 2026): -gfnff.eeq_fp32 uses the packed storage (in FP32) at every size that reaches the projected PCG.
    const bool ppcg_packable = nfrag > 0
        && !m_method_override
        && resolveMethod(m_solve_method, natoms, nfrag, m_ppcg_min_atoms, m_ppcg_min_nfrag) == EEQSolveMethod::ProjectedPCG
        && !(m_verbosity >= 3 && natoms <= 100)
        && !m_reaction_field && !(m_matrix_rebuild_eps > 0.0)
        && ppcgMatvecBlock() == kPpcgMatvecBlockRows
        // Q48 (Dec 19, 2026): the revgfnff hooks soft-fragment charge, scaled 1,4 pairs and phase2 regularisation
        // run on this path as corrections of the operator (Phase2HookOperator, thin_hooks below); only the
        // split-charge (SQE) solve keeps the stored dense matrix (it assembles B^T A B from rows of A).
        // Q48: SQE runs thin as well (solveSplitChargeSystemOp) unless a pair hook acts on the same matrix
        && !(m_sqe_ctx && (!m_scaled_pairs.empty() || m_p2reg.enabled));
    // Q48: soft-fragment charge (same condition as its dense KKT branch below) and the thin hook path
    const bool soft_now = m_frag_soft_contacts && nfrag >= 2 && m_frag_soft_nfrag == nfrag;
    const bool thin_hooks = ppcg_packable && (soft_now || !m_scaled_pairs.empty() || m_p2reg.enabled);
    // C2-2 (Dec 2026): -gfnff.eeq_matrix_free on the same path: no matrix at all (wins over eeq_fp32). Elsewhere
    // (direct solver resolved, reaction field, matrix cache, small-system diagnostics) the stored matrix is built.
    const bool matrix_free = m_eeq_matrix_free && ppcg_packable;
    if (m_eeq_matrix_free && !matrix_free && !m_matrix_free_skip_reported && m_verbosity >= 1) {
        m_matrix_free_skip_reported = true;
        CurcumaLogger::info("EEQ: eeq_matrix_free not used for this Phase-2 solve (needs the projected PCG without "
                            "reaction field, matrix cache or solver override); the matrix is stored");
    }
    const bool use_packed = !matrix_free && ppcg_packable && (natoms >= kPackedPhase2MinAtoms || m_eeq_fp32);
    ensurePhase2Buffers(natoms, nfrag, use_packed, matrix_free);

    // WP-FF-DistMatrix-Sharing (May 2026): consume externally-computed packed srab
    // when GFNFF provides it - skip the O(N^2) sqrt loop entirely.
    // Layout: srab[i*(i+1)/2 + j] = r_ij for i > j (identical to m_phase2_distances).
    // Oct 2026: the external buffer is read in place (no 214 MB zero + copy per step). Its lifetime
    // is the whole energy call (GFNFF::m_shared_srab, set in GFNFF::Calculation before prepareCNAndEEQ),
    // and calculateFinalCharges only reads it. The atoms-too-close scan runs on the pool.
    const Eigen::Index srab_expected = static_cast<Eigen::Index>(natoms) * (natoms + 1) / 2;   // 64-bit (Dec 2026)
    const bool use_external_srab = (m_external_srab != nullptr)
                                && (m_external_srab->size() == srab_expected);
    const double* srab = nullptr;   // packed lower triangle, srab[i*(i+1)/2 + j]; set below
    // Dec 2026 (H4): with inline distances the matrix build computes r_ij from geometry_bohr (srab stays
    // nullptr); the atoms-too-close test then runs inside the build (inline_too_close below).
    const bool use_inline_r = m_inline_distances && !use_external_srab;
    if (use_inline_r) {
        // nothing to prepare: no buffer, no pass
    } else if (use_external_srab) {
        srab = m_external_srab->data();
        // Quick atoms-too-close scan (only off-diagonal slots); rows striped over the workers.
        // Oct 2026: skipped when the owner of srab (GFNFF::computeSharedDistances) computed the same
        // flag (r < 1e-10 on the same stored values) while writing the buffer.
        std::atomic<bool> ext_too_close{false};
        if (m_external_srab_too_close) {
            ext_too_close.store(*m_external_srab_too_close);
        } else {
            auto scan_worker = [&](int t_id, int T) {
                for (int i = 1 + t_id; i < natoms; i += T) {
                    const double* row = srab + static_cast<size_t>(i) * (i + 1) / 2;
                    for (int j = 0; j < i; ++j) {
                        if (row[j] < 1e-10) { ext_too_close.store(true, std::memory_order_relaxed); return; }
                    }
                }
            };
            const int Ts = (num_threads > 1 && natoms > 64) ? std::min(num_threads, natoms) : 1;
            if (Ts > 1 && pool) {
                std::vector<std::future<void>> futures;
                futures.reserve(Ts - 1);
                for (int t = 1; t < Ts; ++t) futures.push_back(pool->enqueue(scan_worker, t, Ts));
                scan_worker(0, Ts);
                for (auto& f : futures) f.get();
            } else {
                scan_worker(0, 1);
            }
        }
        if (ext_too_close.load()) {
            CurcumaLogger::error("EEQSolver::calculateFinalCharges: atoms too close (external srab)");
            return generateFallbackCharges(natoms, total_charge, "zero distance in Phase 2 (external srab)");
        }
    } else {
    // Dec 2026: the own buffer is allocated here on demand (no longer by ensurePhase2Buffers), so
    // it exists only while a caller without external distances needs it (releaseOwnDistanceBuffer).
    if (m_phase2_distances.size() != srab_expected)
        m_phase2_distances.resize(srab_expected);
    srab = m_phase2_distances.data();
    m_phase2_distances_written = true;   // Dec 2026: memory balance (pages of the own buffer are touched)
    m_phase2_distances.setZero();

    // Claude Generated (Mar 2026): Internal std::thread parallelisation for O(N²) distance matrix
    std::atomic<bool> atoms_too_close{false};
    int dist_progress_10pct = std::max(1, natoms / 10);
    bool show_dist_progress = (m_verbosity >= 3 && natoms >= 200);
    if (show_dist_progress) {
        fmt::print(stderr, "[EEQ] Phase 2: distance matrix ({} atoms):", natoms);
        fflush(stderr);
    }
    if (num_threads > 1 && natoms > 64) {
        int T = std::min(num_threads, natoms);
        auto dist_worker = [&](int t_id) {
            for (int i = t_id; i < natoms; i += T) {
                const size_t ii = static_cast<size_t>(i) * (i + 1) / 2;  // packed row offset (64-bit, Dec 2026)
                for (int j = 0; j < i; ++j) {
                    double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                    double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                    double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                    double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (r < 1e-10) atoms_too_close.store(true, std::memory_order_relaxed);
                    m_phase2_distances[ii + j] = r;
                }
                if (show_dist_progress && t_id == 0 && i > 0 && i % dist_progress_10pct == 0) {
                    fmt::print(stderr, " {}%", (100 * i) / natoms);
                    fflush(stderr);
                }
            }
        };
        // Claude Generated (Mar 2026): pool->enqueue() reuses persistent workers
        if (pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(dist_worker, t));
            dist_worker(0);
            for (auto& f : futures) f.get();
        } else {
            std::vector<std::thread> threads(T - 1);
            for (int t = 1; t < T; ++t) threads[t - 1] = std::thread(dist_worker, t);
            dist_worker(0);
            for (auto& th : threads) th.join();
        }
    } else {
        for (int i = 0; i < natoms; ++i) {
            const size_t ii = static_cast<size_t>(i) * (i + 1) / 2;   // 64-bit (Dec 2026)
            for (int j = 0; j < i; ++j) {
                double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                if (r < 1e-10) atoms_too_close.store(true, std::memory_order_relaxed);
                m_phase2_distances[ii + j] = r;
            }
            if (show_dist_progress && i > 0 && i % dist_progress_10pct == 0) {
                fmt::print(stderr, " {}%", (100 * i) / natoms);
                fflush(stderr);
            }
        }
    }
    if (show_dist_progress) fmt::print(stderr, " done\n");
    if (atoms_too_close) {
        CurcumaLogger::error("EEQSolver::calculateFinalCharges: atoms too close");
        return generateFallbackCharges(natoms, total_charge, "zero distance in Phase 2");
    }
    }  // end if (!use_external_srab)
    std::atomic<bool> inline_too_close{false};   // Dec 2026 (H4): set by the matrix build with inline distances
    if (eeqMemCheckpointOn()) eeqMemCheckpoint("p2_after_distances", memoryReport());   // P1 (Dec 2026)
    if (m_p2prof_on) {
        m_p2prof.srab_ms = p2ms(t_p2_srab, p2clk::now());
        m_p2prof.external_srab = use_external_srab;
    }
    // WP-FF-Packed-Triangular: lookup helper. Assumes j < i (Coulomb-build only reads lower triangle).
    auto dist = [&](int i, int j) -> double {
        if (!srab) {   // Dec 2026 (H4): inline distances, same expression as the matrix build
            const double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
            const double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
            const double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
            return std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
        }
        return srab[static_cast<size_t>(i) * (i + 1) / 2 + j];   // 64-bit (Dec 2026)
    };

    // Oct 2026: the WP7-D contact scan (minimum inter-fragment distance, O(N^2) per call) is gone:
    // nothing read it since auto stopped selecting batched; batched now uses an energy estimate.

    if (m_verbosity >= 3) {
        CurcumaLogger::info("EEQ Phase 2: Using geometric distances from xyz coordinates (matches Fortran goed_gfnff)");
    }

    // Claude Generated (December 2025, Session 13): Distance matrix pre-calculation
    // Coulomb matrix A will be built once with alpha based on topology_charges (qa)
    if (m_verbosity >= 3) {
        CurcumaLogger::info(fmt::format("EEQ Phase 2: Pre-computed distance matrix ({}x{})", natoms, natoms));
        CurcumaLogger::info("Alpha calculated once using topology charges (Phase 1)");
    }

    // Claude Generated (December 2025, Session 13): Debug output for constant parameters
    if (m_verbosity >= 3) {
        std::cerr << "\n=== EEQ Phase 2: Constant Corrected Parameters ===" << std::endl;
        for (int i = 0; i < std::min(3, natoms); ++i) {
            int z_i = atoms[i];
            EEQParameters params_i = getParameters(z_i, cn(i));

            std::cerr << "Atom " << i << " (Z=" << z_i << "):" << std::endl;
            std::cerr << "  chi_base = " << params_i.chi << std::endl;
            std::cerr << "  gam_base = " << params_i.gam << std::endl;
            std::cerr << "  CN = " << cn(i) << std::endl;
            std::cerr << "  dxi = " << dxi(i) << std::endl;
            std::cerr << "  dgam = " << dgam(i) << std::endl;
            std::cerr << "  chieeq = " << chi_corrected(i) << " (WITHOUT CNF)" << std::endl;
            std::cerr << "  gameeq = " << gam_corrected(i) << std::endl;
        }
        std::cerr << "===========================================================\n" << std::endl;
    }

    // ===== Iterative Refinement Implementation =====
    // Claude Generated (January 2026): Self-consistent iterative refinement for alpha-charge relationship
    Vector current_charges = topology_charges;  // Start with Phase 1 charges

    // Check if iterative refinement is enabled
    bool use_iterative = m_config.get<bool>("use_iterative_refinement", false);
    int max_iterations = m_config.get<int>("max_iterations", 50);
    double convergence_threshold = m_config.get<double>("convergence_threshold", 1e-6);

    if (m_verbosity >= 3) {
        const char* solver_name = (m_solve_method == EEQSolveMethod::PCG) ? "PCG"
            : (m_solve_method == EEQSolveMethod::ProjectedPCG) ? "projected PCG"
            : (m_solve_method == EEQSolveMethod::SchurCholesky) ? "Cholesky"
            : (m_solve_method == EEQSolveMethod::Auto) ? "auto"
            : (m_solve_method == EEQSolveMethod::Sytrf) ? "sytrf" : "LU";
        if (use_iterative)
            fmt::print(stderr, "[EEQ] Phase 2: iterative refinement ({}, max {} iters, thr={:.0e})\n",
                       solver_name, max_iterations, convergence_threshold);
        else
            fmt::print(stderr, "[EEQ] Phase 2: single solve ({})\n", solver_name);
    }

    // Iterative refinement loop
    int iteration = 0;
    bool converged = false;
    Vector previous_charges = Vector::Zero(natoms);

    do {
        // ===== Calculate Alpha using Current Charges =====
        // Reference: XTB gfnff_ini.f90:699-706, gfnff_ini.f90:718-725
        Vector alpha_corrected(natoms);

        // Claude Generated (January 2026): Use pre-computed charge-dependent alpha if available
        if (alpeeq.has_value() && alpeeq->size() == natoms) {
            // Use pre-computed charge-dependent alpha from Phase 1B
            // Formula: alpeeq(i) = (alpha_base + ff*qa(i))²
            // Reference: Fortran gfnff_ini.f90:718-725
            // These values are SQUARED and charge-corrected, used UNCHANGED
            alpha_corrected = *alpeeq;

            if (m_verbosity >= 3 && iteration == 0) {
                CurcumaLogger::info("EEQ Phase 2: Using pre-computed charge-dependent alpha (alpeeq)");
            }
        } else {
            // Fallback: Calculate alpha from base parameters (backward compatibility)
            // CRITICAL: This is the OLD behavior - retained for backward compatibility only
            for (int i = 0; i < natoms; ++i) {
                int z_i = atoms[i];

                // Get base alpha (UNSQUARED) from gfnff_par.h
                double alpha_base = (z_i >= 1 && z_i <= 86) ? m_tables->alpha_eeq[z_i - 1] : 0.903430;

                // CRITICAL FIX (Jan 7, 2026): Phase 2-specific alpha corrections
                // Fortran goed_gfnff uses different alpha values than goedeckera (Phase 1)
                // Reference: PHASE2_CHARGE_ANALYSIS.md - extracted from Fortran debug output
                if (z_i == 6) {  // Carbon
                    alpha_base = 0.906988;  // Phase 2: (0.906988)² = 0.822628
                } else if (z_i == 8) {  // Oxygen
                    alpha_base = 0.915779;  // Phase 2: (0.915779)² = 0.838652
                }

                // CRITICAL (Jan 7, 2026): Phase 2 alpha parameters
                // Unlike dxi/dgam, alpha is NOT charge-corrected in Phase 2 energy calculation
                // Reference: XTB gfnff_engrad.F90:1507-1520 uses topo%alpeeq unchanged
                // The (alpha_base + ff*qa)² correction is ONLY for Phase 1c (gfnff_ini.f90:712-726)
                // Phase 2 uses BASE alpha values: alpha_eeq[Z-1]² with NO qa modification
                alpha_corrected(i) = alpha_base * alpha_base;
            }

            if (m_verbosity >= 3 && iteration == 0) {
                CurcumaLogger::warn("EEQ Phase 2: No alpeeq provided - using base alpha (backward compat)");
            }
        }

        // ===== Build A Matrix with Current Alpha =====
        // Claude Generated (Mar 2026): Pre-allocated A buffer — avoids 13 MB alloc per step
        const auto t_p2_cz = p2now();
        Matrix& A = m_phase2_A;
        Vector& x = m_phase2_rhs;
        // Only the constraint rows/columns need clearing: every entry of the natoms x natoms
        // block is (re)written below (diagonal, both triangles, cutoff zeros, or the cached
        // off-diagonal copy). Zeroing the full (N+nfrag)^2 matrix cost O(N^2) per solve.
        // Claude Generated (Oct 2026): the projected PCG never reads the constraint rows/columns -
        // it takes the atom -> fragment map (m_ppcg_atom_frag, set below for this solve). On that
        // path the block is left unwritten (zeroing and the 1.0 entries cost 11 ms at N = 5747,
        // nfrag = 1831, strided writes into every row) and filled only if the PPCG fails and
        // dispatchSolve falls back to a direct solver (fillDeferredConstraintBlock). The verbosity-3
        // diagnostics of small systems print/decompose the full A, so they keep the eager block.
        const bool defer_constraints = nfrag > 0
            && resolveMethod(m_solve_method, natoms, nfrag, m_ppcg_min_atoms, m_ppcg_min_nfrag) == EEQSolveMethod::ProjectedPCG
            && !(m_verbosity >= 3 && natoms <= 100);
        if (nfrag > 0 && !defer_constraints) {
            A.bottomRows(nfrag).setZero();
            A.rightCols(nfrag).setZero();
        }
        x.setZero();
        if (m_p2prof_on) {
            m_p2prof.constraints_rhs_ms += p2ms(t_p2_cz, p2clk::now());
            m_p2prof.constraints_deferred = defer_constraints;
        }
        const auto t_p2_mat = p2now();

        // WP-EEQ-Matrix-Cache (May 2026): check if we can reuse the cached
        // Coulomb off-diagonal from a previous step.  Off-diag values are
        // gamma_ij·erf-quotients of r_ij — they depend on geometry AND on
        // alpha (charges, CN). We reuse only when BOTH geometry drift AND
        // CN drift are below thresholds; the diagonal is always rebuilt
        // because it folds in gam_corrected + alpha_corrected fresh.
        bool reuse_offdiag = false;
        if (m_matrix_rebuild_eps > 0.0 && m_A_cache_valid
            && m_cached_A_natoms == natoms
            && m_cached_A_geometry.rows() == natoms
            && m_cached_A_cn.size() == natoms
            && m_cached_A_offdiag.rows() == natoms
            && m_cached_A_offdiag.cols() == natoms) {
            const double max_dr = (geometry_bohr - m_cached_A_geometry).rowwise().norm().maxCoeff();
            const double max_dcn = (cn - m_cached_A_cn).cwiseAbs().maxCoeff();
            if (max_dr < m_matrix_rebuild_eps && max_dcn < 0.05) {
                reuse_offdiag = true;
                if (m_verbosity >= 3)
                    fmt::print(stderr, "[EEQ-Matrix-Cache] Hit (max_dr={:.3e} Bohr, max_dcn={:.3e})\n",
                               max_dr, max_dcn);
            }
        }

        // 1+2. Build Coulomb matrix (off-diagonal + diagonal)
        //
        // Distance cutoff for large systems: erf(gamma*r)/r decays to ~1/r for large r.
        // Truncating long-range elements reduces matrix condition number for polymers but
        // shifts the energy surface away from full-Coulomb — Fortran XTB GFN-FF uses no
        // truncation here (cutoff = 0). The canonical PARAM default in eeq_solver.h:965 is
        // 0.0 to match Fortran. The previous 30.0 inline fallback masked that default
        // whenever m_config did not carry the explicit registry entry, which silently
        // truncated all default-config calls and produced the +0.93 Eh polymer bias vs.
        // Fortran reported as WP-V (May 2026 finding, fix in WP6 follow-up).
        // WP-S3 (May 2026): honour the post-init override set by GFNFF auto-detection.
        double eeq_dist_cutoff = getEEQDistanceCutoffEffective();
        const double EEQ_CUTOFF_SQ = (natoms > GFNFFCutoffs::kEEQCutoffMinAtoms && eeq_dist_cutoff > 0.0)
            ? eeq_dist_cutoff * eeq_dist_cutoff : 0.0;
        const bool farfield = m_farfield_shortcut;

        bool show_coulomb_progress = (m_verbosity >= 3 && natoms >= 200 && iteration == 0);
        if (show_coulomb_progress && !reuse_offdiag) {
            fmt::print(stderr, "[EEQ] Phase 2: Coulomb matrix ({} atoms):", natoms);
            fflush(stderr);
        }

        if (matrix_free) {
            // C2-2 (Dec 2026): nothing to build; the solver forms the elements on the fly (m_fp32_free_in below).
            // The atoms-too-close test of the inline build is made here in O(N^2) without storage.
            if (use_inline_r) {
                const double* g = geometry_bohr.data();
                std::atomic<bool> close{ false };
                auto scan = [&](int t_id, int T) {
                    for (int i = 1 + t_id; i < natoms && !close.load(std::memory_order_relaxed); i += T) {
                        // r^2 < 4e-20 is a superset of r < 1e-10 (the build's test): a sqrt-free pass without early
                        // exit (vectorises), the exact test only for a row with a candidate.
                        auto r2 = [&](int j) {
                            const double dx = g[3 * static_cast<size_t>(i)] - g[3 * static_cast<size_t>(j)];
                            const double dy = g[3 * static_cast<size_t>(i) + 1] - g[3 * static_cast<size_t>(j) + 1];
                            const double dz = g[3 * static_cast<size_t>(i) + 2] - g[3 * static_cast<size_t>(j) + 2];
                            return std::fma(dz, dz, std::fma(dy, dy, dx * dx));
                        };
                        bool cand = false;
                        for (int j = 0; j < i; ++j) cand |= (r2(j) < 4e-20);
                        if (!cand) continue;
                        for (int j = 0; j < i; ++j)
                            if (std::sqrt(r2(j)) < 1e-10) { close = true; return; }
                    }
                };
                const int Ts = (pool && num_threads > 1 && natoms > 64) ? std::min(num_threads, natoms) : 1;
                if (Ts > 1) {
                    std::vector<std::future<void>> futures;
                    futures.reserve(Ts - 1);
                    for (int t = 1; t < Ts; ++t) futures.push_back(pool->enqueue(scan, t, Ts));
                    scan(0, Ts);
                    for (auto& f : futures) f.get();
                } else {
                    scan(0, 1);
                }
                if (close.load()) inline_too_close.store(true);
            }
        } else if (reuse_offdiag) {
            // Cache hit: copy cached N×N block (off-diag + stale diag), then overwrite diagonal
            // with fresh gam_corrected + TSQRT2PI/sqrt(alpha_corrected).
            A.topLeftCorner(natoms, natoms) = m_cached_A_offdiag;
            for (int i = 0; i < natoms; ++i) {
                A(i, i) = gam_corrected(i) + TSQRT2PI / std::sqrt(alpha_corrected(i));
            }
        } else {
            // Claude Generated (Oct 2026): tiled build of the N x N Coulomb block.
            // The lower triangle is cut into TILE x TILE tiles (I >= J). Each element
            // diagonal: gam_i + sqrt(2/pi) / sqrt(alpha_i)) is computed once, with the same
            // expression and inputs as the former row loop, into a thread-local tile buffer;
            // the tile is then stored row by row to A(i, J-block) and, transposed, to
            // A(j, I-block), with non-temporal stores (the 428 MB matrix does not fit any cache,
            // and a normal store first reads the line). The former row loop with a stride
            // partition wrote A(j,i) column-wise over the whole matrix. Threads take contiguous
            // ranges of the tile list. Element values depend neither on order nor on thread:
            // the matrix is bitwise identical (checked by a full-matrix hash, docs/EEQ_SOLVER_CONTROL.md).
            static constexpr int TILE = 64;  // static: the [&] lambda below must not capture it, or MSVC (C2131) no longer treats it as a constant in `buf[TILE * TILE]`
            const int nb = (natoms + TILE - 1) / TILE;
            const long long ntiles = static_cast<long long>(nb) * (nb + 1) / 2;
            double* const A_data = A.data();                       // RowMajor: A(i,j) = A_data[i*ld + j]
            const size_t ld = static_cast<size_t>(A.cols());
            // Dec 2026 (H5): packed storage keeps the diagonal tiles and the transposed lower tiles (= upper side)
            PackedUpperBlocks* const PK = use_packed ? &m_phase2_packed : nullptr;
            PackedUpperBlocks* const PKF = (PK && PK->fp32) ? PK : nullptr;   // C1 (Dec 2026): FP32 storage
            static_assert(TILE == kPpcgMatvecBlockRows, "packed block rows = build tiles = matvec tiles");
            const double* const alpha_p = alpha_corrected.data();
            const double* const gam_p = gam_corrected.data();
            const double cutoff_sq = EEQ_CUTOFF_SQ;
            const bool use_farfield = farfield;
            // Non-temporal stores only when the N x N block (8 N^2 bytes) is larger than ~32 MB
            // (N > 2048); a small matrix stays in cache for the solve that follows.
            const bool streaming = natoms > 2048;
            // Dec 2026 (H4): r_ij from the coordinates (inline) or from the packed buffer; INLINE is a
            // compile-time switch so the buffer loop keeps its former code. The inline expression is the one
            // of GFNFF::computeSharedDistances (explicit FMA order), so both give the same r bit for bit.
            const double* const gxyz = geometry_bohr.data();      // RowMajor N x 3: (i, c) = gxyz[3*i + c]
            auto tile_worker_impl = [&, A_data, ld, alpha_p, gam_p, cutoff_sq, use_farfield, streaming, gxyz](auto inline_tag, int t_id, int T) {
                // P2-2 (Dec 2026): 0 = distance buffer, 1 = inline FMA order (H4), 2 = inline with the own buffer's rounding
                constexpr int INLINE_MODE = decltype(inline_tag)::value;
                constexpr bool INLINE = INLINE_MODE != 0;
                bool local_too_close = false;
                const long long t_begin = ntiles * t_id / T;
                const long long t_end   = ntiles * (t_id + 1) / T;
                if (t_begin >= t_end) return;
                alignas(64) double buf[TILE * TILE];               // buf[(i-i0)*TILE + (j-j0)]
                // Tile index t = I*(I+1)/2 + J (row-major over the lower triangle of tiles).
                int I = 0;
                while (static_cast<long long>(I + 1) * (I + 2) / 2 <= t_begin) ++I;
                int J = static_cast<int>(t_begin - static_cast<long long>(I) * (I + 1) / 2);
                for (long long t = t_begin; t < t_end; ++t) {
                    const int i0 = I * TILE, i1 = std::min(natoms, i0 + TILE);
                    const int j0 = J * TILE, j1 = std::min(natoms, j0 + TILE);
                    for (int i = i0; i < i1; ++i) {
                        const double* row = INLINE ? nullptr : srab + static_cast<size_t>(i) * (i + 1) / 2;
                        const double xi = INLINE ? gxyz[3 * static_cast<size_t>(i)] : 0.0;
                        const double yi = INLINE ? gxyz[3 * static_cast<size_t>(i) + 1] : 0.0;
                        const double zi = INLINE ? gxyz[3 * static_cast<size_t>(i) + 2] : 0.0;
                        const int jend = (I == J) ? i : j1;
                        double* b = buf + (i - i0) * TILE;     // b[j - j0] = A(i, j)
                        for (int j = j0; j < jend; ++j) {
                            double r;
                            if constexpr (INLINE) {
                                const double dx = xi - gxyz[3 * static_cast<size_t>(j)];
                                const double dy = yi - gxyz[3 * static_cast<size_t>(j) + 1];
                                const double dz = zi - gxyz[3 * static_cast<size_t>(j) + 2];
                                if constexpr (INLINE_MODE == 2)
                                    r = std::sqrt(dx*dx + dy*dy + dz*dz);   // the own buffer's statement (P2-2)
                                else
                                    r = std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
                                local_too_close |= (r < 1e-10);
                            } else {
                                r = row[j];
                            }
                            double coulomb;
                            if (cutoff_sq > 0.0 && r * r > cutoff_sq) {
                                coulomb = 0.0;
                            } else {
                                const double a_sum = alpha_p[i] + alpha_p[j];
                                if (use_farfield && r * r >= EEQ_FARFIELD_X2 * a_sum) {
                                    coulomb = 1.0 / r;  // exact: erf(gamma r) == 1.0 (EEQ_FARFIELD_X2)
                                } else {
                                    double gamma_ij = 1.0 / std::sqrt(a_sum);
                                    coulomb = curcuma_erf(gamma_ij * r) / r;
                                }
                            }
                            b[j - j0] = coulomb;
                        }
                        if (I == J) {
                            b[i - j0] = gam_p[i] + TSQRT2PI / std::sqrt(alpha_p[i]);
                            for (int j = j0; j < i; ++j) buf[(j - i0) * TILE + (i - j0)] = b[j - j0];  // mirror in tile
                        }
                    }
                    // C1 (Dec 2026): FP32 storage, each FP64 element rounded once; same positions as the FP64 packed path
                    if (PKF) {
                        for (int i = i0; i < i1 && I == J; ++i) {
                            const double* b = buf + (i - i0) * TILE;
                            float* dst = PKF->rowf(i) + j0;
                            for (int k = 0; k < j1 - j0; ++k) dst[k] = static_cast<float>(b[k]);
                        }
                        if (I != J) {
                            for (int j = j0; j < j1; ++j) {
                                float* dst = PKF->rowf(j) + i0;
                                const double* col = buf + (j - j0);
                                if (streaming) { for (int k = 0; k < i1 - i0; ++k) stream_store_float(dst + k, static_cast<float>(col[k * TILE])); }
                                else           { for (int k = 0; k < i1 - i0; ++k) dst[k] = static_cast<float>(col[k * TILE]); }
                            }
                        }
                        if (++J > I) { ++I; J = 0; }
                        continue;
                    }
                    // Rows i of the tile -> A(i, j0..j1) (packed: diagonal tiles only, the lower side is not stored)
                    for (int i = i0; i < i1 && (!PK || I == J); ++i) {
                        const double* b = buf + (i - i0) * TILE;
                        double* dst = PK ? PK->row(i) + j0 : A_data + static_cast<size_t>(i) * ld + j0;
                        if (streaming) { for (int k = 0; k < j1 - j0; ++k) stream_store_double(dst + k, b[k]); }
                        else           { for (int k = 0; k < j1 - j0; ++k) dst[k] = b[k]; }
                    }
                    // Transposed tile -> A(j, i0..i1) (off-diagonal tiles only)
                    if (I != J) {
                        for (int j = j0; j < j1; ++j) {
                            double* dst = PK ? PK->row(j) + i0 : A_data + static_cast<size_t>(j) * ld + i0;
                            const double* col = buf + (j - j0);   // col[k * TILE] = A(i0 + k, j)
                            if (streaming) { for (int k = 0; k < i1 - i0; ++k) stream_store_double(dst + k, col[k * TILE]); }
                            else           { for (int k = 0; k < i1 - i0; ++k) dst[k] = col[k * TILE]; }
                        }
                    }
                    if (++J > I) {
                        ++I;
                        J = 0;
                        if (show_coulomb_progress && t_id == 0 && I % std::max(1, nb / 10) == 0) {
                            fmt::print(stderr, " {}%", (100 * (t - t_begin + 1)) / (t_end - t_begin));
                            fflush(stderr);
                        }
                    }
                }
                if (streaming) stream_store_fence();   // order the non-temporal stores before the join
                if (INLINE && local_too_close) inline_too_close.store(true, std::memory_order_relaxed);
            };
            auto tile_worker = [&](int t_id, int T) {
                if (use_inline_r && m_inline_plain) tile_worker_impl(std::integral_constant<int, 2>{}, t_id, T);
                else if (use_inline_r)              tile_worker_impl(std::integral_constant<int, 1>{}, t_id, T);
                else                                tile_worker_impl(std::integral_constant<int, 0>{}, t_id, T);
            };
            const int T = (num_threads > 1 && natoms > 64)
                ? static_cast<int>(std::min<long long>(num_threads, ntiles)) : 1;
            if (T > 1 && pool) {
                // Claude Generated (Mar 2026): pool->enqueue() reuses persistent workers
                std::vector<std::future<void>> futures;
                futures.reserve(T - 1);
                for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(tile_worker, t, T));
                tile_worker(0, T);
                for (auto& f : futures) f.get();
            } else if (T > 1) {
                std::vector<std::thread> threads(T - 1);
                for (int t = 1; t < T; ++t) threads[t - 1] = std::thread(tile_worker, t, T);
                tile_worker(0, T);
                for (auto& th : threads) th.join();
            } else {
                tile_worker(0, 1);
            }
            // Claude Generated (Nov 2026, coulomb_14_oo_scale): the scaled pairs of the Phase-2 matrix (same
            // factor as the workspace's pair kernel, so the charges minimise the evaluated functional). Applied
            // before the cache snapshot below, so a reused block carries the factor too. Empty = reference.
            // Q48: on the thin hook path the pairs enter as an operator correction instead (A may be empty there).
            if (!m_scaled_pairs.empty() && !thin_hooks) {
                for (const auto& [i, j] : m_scaled_pairs) {
                    if (i < 0 || j < 0 || i >= natoms || j >= natoms || i == j) continue;
                    A(i, j) *= m_scaled_pair_factor;
                    A(j, i) *= m_scaled_pair_factor;
                }
            }
        }
        if (show_coulomb_progress) fmt::print(stderr, " done\n");
        m_phase2_packed.active = use_packed;
        if (inline_too_close.load()) {   // Dec 2026 (H4): same fallback as the buffer paths, now after the build
            CurcumaLogger::error("EEQSolver::calculateFinalCharges: atoms too close (inline distances)");
            return generateFallbackCharges(natoms, total_charge, "zero distance in Phase 2 (inline distances)");
        }
        const auto t_p2_mat_end = p2now();
        if (eeqMemCheckpointOn()) eeqMemCheckpoint("p2_matrix_built", memoryReport());   // P1 (Dec 2026)
        if (m_p2prof_on) {
            m_p2prof.matrix_ms += p2ms(t_p2_mat, t_p2_mat_end);
            m_p2prof.matrix_from_cache = reuse_offdiag;
        }

        // WP-EEQ-Matrix-Cache: snapshot fresh A_nn block for next-step reuse.
        // Skip when cache is disabled (eps=0) or we just reused (no change). Cache
        // stores entire N×N including the diagonal; reuse-path overwrites diagonal.
        if (m_matrix_rebuild_eps > 0.0 && !reuse_offdiag) {
            if (m_cached_A_offdiag.rows() != natoms || m_cached_A_offdiag.cols() != natoms) {
                m_cached_A_offdiag.resize(natoms, natoms);
            }
            m_cached_A_offdiag    = A.topLeftCorner(natoms, natoms);
            m_cached_A_geometry   = geometry_bohr;
            m_cached_A_cn         = cn;
            m_cached_A_natoms     = natoms;
            m_A_cache_valid       = true;
            if (m_verbosity >= 3)
                fmt::print(stderr, "[EEQ-Matrix-Cache] Persisted (N={})\n", natoms);
        }

        // 3. Setup fragment charge constraints
        // Oct 2026: O(N) from fraglist (atom -> fragment) instead of nfrag x N tests; same entries.
        // atom_frag (0-based, -1 = in no fragment) is also handed to the projected PCG.
        const auto t_p2_rhs = p2now();
        if (m_p2prof_on) m_p2prof.matrix_cache_store_ms += p2ms(t_p2_mat_end, t_p2_rhs);
        std::vector<int> atom_frag(natoms, -1);
        for (int j = 0; j < natoms; ++j) {
            int f = -1;
            if (topology.has_value() && j < static_cast<int>(topology->fraglist.size())) {
                f = topology->fraglist[j] - 1;                 // fraglist is 1-indexed
            } else if (nfrag > 0) {
                f = 0;                                          // default: all atoms in the first fragment
            }
            if (f < 0 || f >= nfrag) f = -1;
            atom_frag[j] = f;
            if (f >= 0 && !defer_constraints) {
                A(natoms + f, j) = 1.0;
                A(j, natoms + f) = 1.0;
            }
        }

        // 4. Setup RHS with CNF*sqrt(CN) term
        // Reference: XTB gfnff_engrad.F90:1504 (used during gradient calculation)
        // x(i) = topo%chieeq(i) + param%cnf(at(i))*sqrt(cn(i))
        // where chieeq = -chi + dxi (from gfnff_ini.f90:696 for Phase 2)
        for (int i = 0; i < natoms; ++i) {
            int z_i = atoms[i];
            EEQParameters params_i = getParameters(z_i, cn(i));
            double chi_corrected_val = chi_corrected(i);

            // Amide Hydrogen Electronegativity Shift (Phase 2 - February 2026)
            // Reference: Fortran gfnff_ini.f90:717 - amideH() from gfnff_ini2.f90:1575
            // Requires proper amide detection: H→N(amide, pi, sp3)→C(pi)→O(pi, nn=1)
            // Previous check was too broad (any H bonded to sp/sp2 N)
            if (z_i == 1 && is_amide_h[i]) {
                chi_corrected_val -= 0.02;
            }

            x(i) = chi_corrected_val + params_i.cnf * std::sqrt(cn(i));
        }
        for (int f = 0; f < nfrag; ++f) {
            int row = natoms + f;
            double q_target = (topology.has_value() && f < static_cast<int>(topology->qfrag.size()))
                             ? topology->qfrag[f]
                             : (f == 0 ? static_cast<double>(total_charge) : 0.0);
            x(row) = q_target;
        }
        if (m_p2prof_on) m_p2prof.constraints_rhs_ms += p2ms(t_p2_rhs, p2clk::now());

        // Claude Generated (March 2026): Full Phase 2 A-matrix diagnostic for HCN investigation
        if (m_verbosity >= 3 && iteration == 0 && natoms <= 10) {
            std::cerr << "\n========== PHASE 2 EEQ FULL DIAGNOSTICS ==========" << std::endl;

            // Print geometric distances
            std::cerr << "\nGeometric distances (Bohr):" << std::endl;
            for (int i = 0; i < natoms; ++i) {
                for (int j = 0; j < i; ++j) {
                    std::cerr << fmt::format("  d_geom[{},{}] = {:12.6f}", i, j, dist(i, j)) << std::endl;
                }
            }

            // Print per-atom parameter decomposition
            std::cerr << "\nPer-atom Phase 2 parameters:" << std::endl;
            for (int i = 0; i < natoms; ++i) {
                int z_i = atoms[i];
                EEQParameters params_i = getParameters(z_i, cn(i));
                std::cerr << fmt::format("  Atom {:2d} (Z={:2d}): qa={:12.6f}  alpeeq={:12.6f}  gameeq={:12.6f}  chieeq={:12.6f}  CN={:8.4f}  cnf={:12.6f}",
                    i, z_i, topology_charges(i), alpha_corrected(i), gam_corrected(i), chi_corrected(i), cn(i), params_i.cnf) << std::endl;
                std::cerr << fmt::format("           gam_base={:12.6f}  dgam={:12.6f}  TSQRT2PI/sqrt(alp)={:12.6f}  A(i,i)={:12.6f}",
                    params_i.gam, dgam(i), TSQRT2PI / std::sqrt(alpha_corrected(i)), A(i, i)) << std::endl;
            }

            // Print off-diagonal decomposition
            std::cerr << "\nOff-diagonal elements:" << std::endl;
            for (int i = 0; i < natoms; ++i) {
                for (int j = 0; j < i; ++j) {
                    double gammij = 1.0 / std::sqrt(alpha_corrected(i) + alpha_corrected(j));
                    double r = dist(i, j);  // packed lookup
                    std::cerr << fmt::format("  A[{},{}] = {:12.6f}  (gammij={:12.6f}, r={:12.6f}, erf={:12.6f})",
                        i, j, A(i, j), gammij, r, curcuma_erf(gammij * r)) << std::endl;
                }
            }

            // Print complete A-matrix
            std::cerr << "\nComplete A matrix (" << m << "x" << m << "):" << std::endl;
            for (int i = 0; i < m; ++i) {
                std::cerr << fmt::format("  Row {:2d}:", i);
                for (int j = 0; j < m; ++j) {
                    std::cerr << fmt::format(" {:12.6f}", A(i, j));
                }
                std::cerr << std::endl;
            }

            // Print RHS vector
            std::cerr << "\nRHS vector x:" << std::endl;
            for (int i = 0; i < m; ++i) {
                std::cerr << fmt::format("  x({:2d}) = {:12.6f}", i, x(i)) << std::endl;
            }
            std::cerr << "==================================================" << std::endl;
        }

        // 5. Matrix diagnostics (only for first iteration, small systems only)
        // O(N³) eigendecomposition — skip for natoms > 100 to avoid hour-long hangs on large systems
        if (m_verbosity >= 3 && iteration == 0 && natoms <= 100) {
            Eigen::SelfAdjointEigenSolver<Matrix> eigensolver(A);
            Vector eigenvalues = eigensolver.eigenvalues();
            double max_eigenvalue = eigenvalues.maxCoeff();
            double min_eigenvalue = eigenvalues.minCoeff();
            double condition_number = std::abs(max_eigenvalue / min_eigenvalue);

            if (condition_number > 1e12) {
                CurcumaLogger::warn(fmt::format("Phase 2 EEQ matrix ill-conditioned (cond={:.2e})", condition_number));
            }
        }

        // WP5 (June 2026): self-consistent implicit-solvation reaction field. Add the
        // Born interaction matrix B into the top-left atom block of the augmented EEQ
        // matrix so the solved charges feel the solvent — matches the gfnff reference
        // A(:n,:n) += gbsa%bornMat (gfnff_engrad.F90:1346-1350). B is geometry-only and
        // is added on top of the (cached) off-diagonal Coulomb block each solve, so the
        // off-diagonal cache stays clean. nullptr = gas phase (no change).
        if (m_reaction_field && m_reaction_field->rows() == natoms
            && m_reaction_field->cols() == natoms) {
            A.topLeftCorner(natoms, natoms) += *m_reaction_field;
        }

        // eeq_phase2_reg (Claude Generated, Dec 4, 2026; eeq_phase2_reg.h, docs/REV_GFNFF_EEQ_PHASE2_REG.md): smooth floor
        // on the charge-transfer curvature of short-contact pairs, +lambda on A_ii/A_jj, -lambda on A_ij. lambda is
        // built from gam, alp and r alone (no reaction field, no 1,4 scale), exactly as FFWorkspace::postProcess builds
        // the energy term, so the charges minimise the evaluated functional. Off = this block is skipped (reference).
        m_p2reg_npairs = 0;
        m_p2reg_pairs.clear();
        if (m_p2reg.enabled) {
            Vector Ad(natoms);
            for (int i = 0; i < natoms; ++i)
                Ad(i) = EEQPhase2Reg::diagonal(gam_corrected(i), alpha_corrected(i));
            // merge Dec 19, 2026: with inline distances (H4, srab == nullptr) r_ij is formed with the statement of the
            // inline build (FMA order, or the own buffer's rounding with m_inline_plain), so lambda sees the same r.
            const double* const gxyz_reg = geometry_bohr.data();
            for (int i = 1; i < natoms; ++i) {
                const double* row = srab ? srab + static_cast<size_t>(i) * (i + 1) / 2 : nullptr;
                for (int j = 0; j < i; ++j) {
                    double r_ij;
                    if (row) {
                        r_ij = row[j];
                    } else {
                        const double dx = gxyz_reg[3 * static_cast<size_t>(i)] - gxyz_reg[3 * static_cast<size_t>(j)];
                        const double dy = gxyz_reg[3 * static_cast<size_t>(i) + 1] - gxyz_reg[3 * static_cast<size_t>(j) + 1];
                        const double dz = gxyz_reg[3 * static_cast<size_t>(i) + 2] - gxyz_reg[3 * static_cast<size_t>(j) + 2];
                        r_ij = m_inline_plain ? std::sqrt(dx*dx + dy*dy + dz*dz) : std::sqrt(std::fma(dz, dz, std::fma(dy, dy, dx * dx)));
                    }
                    double lam, dlam;
                    if (!EEQPhase2Reg::pairLambda(m_p2reg, Ad(i), Ad(j), alpha_corrected(i), alpha_corrected(j), r_ij, lam, dlam))
                        continue;
                    if (thin_hooks) {   // Q48: recorded for the operator (and a dense fallback), A is not touched
                        m_p2reg_pairs.emplace_back(i, j, lam);
                        ++m_p2reg_npairs;
                        if (m_verbosity >= 3)
                            CurcumaLogger::info(fmt::format("EEQ Phase 2 regularisation: pair {}-{} r = {:.6f} Bohr lambda = {:.12e}", i + 1, j + 1, r_ij, lam));
                        continue;
                    }
                    A(i, i) += lam;
                    A(j, j) += lam;
                    A(i, j) -= lam;
                    A(j, i) -= lam;
                    ++m_p2reg_npairs;
                    if (m_verbosity >= 3)
                        CurcumaLogger::info(fmt::format("EEQ Phase 2 regularisation: pair {}-{} r = {:.6f} Bohr lambda = {:.12e}", i + 1, j + 1, r_ij, lam));
                }
            }
        }

        // 6. Solve system — unified dispatch (March 2026)
        // Claude Generated (WP2, May 2026): forward pool/num_threads to dispatchSolve so the
        // Stage-4 batched per-fragment LU loop (eeq_solver.cpp:1294-1387) runs in parallel.
        //
        // Threaded-LAPACK lever (Jun 2026): the SchurCholesky dpotrf/dpotrs (and any BLAS-backed
        // solve) scale ~4-5x with the BLAS thread count, but curcuma pins OMP/MKL to 1 globally
        // (CxxThreadPool, main.cpp). Give the BLAS the EnergyCalculator's intra-molecule budget
        // (num_threads) for the duration of the solve; restored on scope exit. The parallel
        // matrix build above has already joined, so there is no thread nesting. See
        // src/core/blas_threads.h.
        curcuma::ScopedBlasThreads _blas_threads(num_threads > 0 ? num_threads : 1);
        const auto t_p2_solve = std::chrono::high_resolution_clock::now();
        // Oct 2026: the local-inverse preconditioner of the projected PCG needs the geometry
        // (neighbourhoods) and may build in parallel; only this Phase-2 solve provides them.
        m_ppcg_geometry = &geometry_bohr;
        m_ppcg_atom_frag = &atom_frag;
        m_ppcg_pool = pool;
        m_ppcg_threads = num_threads > 0 ? num_threads : 1;
        // rev-gfnff stage 2 (Claude Generated, Sep 2026): the split-charge model replaces the
        // per-fragment constraint by a per-bond hardness. A and chi are exactly the ones the
        // constrained solve would use, so kappa = 0 on a connected graph reproduces EEQ by
        // construction (docs/REV_GFNFF_STAGE2.md, acceptance 1).
        Vector new_charges;
        bool free_now = false;   // C2-2: solved without any stored matrix (set on the dispatch branch below)
        bool hook_quad = false;  // Q48: the thin hook solve succeeded; the plausibility forms add q^T H_pair q
        if (m_sqe_ctx && m_sqe_ctx->q0 && m_sqe_ctx->q0->size() == natoms && (matrix_free || m_phase2_packed.active)) {
            // Q48 (Claude Generated, Dec 19, 2026): SQE on the thin path, A as an operator: the packed FP64 block or the
            // elements formed from the build inputs (matrix-free, and FP32 storage, which is not exact enough here).
            if (m_sqe_ctx->terms) {
                m_sqe_ctx->terms->alpha = alpha_corrected;
                m_sqe_ctx->terms->cnf.resize(natoms);
                for (int i = 0; i < natoms; ++i)
                    m_sqe_ctx->terms->cnf(i) = getParameters(atoms[i], cn(i)).cnf;
                m_sqe_ctx->terms->cutoff_sq = EEQ_CUTOFF_SQ;
                m_sqe_ctx->terms->reaction_field = (m_reaction_field && m_reaction_field->rows() == natoms);
            }
            const PackedUpperBlocks* PKs = (m_phase2_packed.active && !m_phase2_packed.fp32) ? &m_phase2_packed : nullptr;
            m_fp32_free_in = Phase2FreeInputs{ &geometry_bohr, alpha_corrected.data(), gam_corrected.data(), EEQ_CUTOFF_SQ, farfield };
            constexpr double kT2pi = 0.797884560802866;   // TSQRT2PI of this function
            std::vector<double> FX(natoms + 8, 0.0), FY(natoms + 8, 0.0), FZ(natoms + 8, 0.0);
            for (int i = 0; i < natoms; ++i) { FX[i] = geometry_bohr(i, 0); FY[i] = geometry_bohr(i, 1); FZ[i] = geometry_bohr(i, 2); }
            const double* al = alpha_corrected.data();
            auto elemA = [&](int i, int j) -> double {
                if (PKs) return PKs->at(i, j);
                return (i == j) ? gam_corrected(i) + kT2pi / std::sqrt(al[i]) : phase2OffdiagFree(i, j);
            };
            auto applyA = [&](const Vector& v, Vector& y) {   // y = A v, rows split over the pool, fixed order per row
                y.resize(natoms);
                auto rows = [&](int t, int T) {
                    alignas(64) double e8[8];
                    for (int i = t; i < natoms; i += T) {
                        double acc = 0.0;
                        if (PKs) {
                            for (int j = 0; j < natoms; ++j) acc += PKs->at(i, j) * v(j);
                        } else {
                            const double di = gam_corrected(i) + kT2pi / std::sqrt(al[i]);
                            double a8[8] = {};
                            int j = 0;
                            for (; j + 8 <= natoms; j += 8) {
                                phase2Elements8(i, j, FX.data(), FY.data(), FZ.data(), al, di, EEQ_CUTOFF_SQ, farfield, e8);
                                for (int l = 0; l < 8; ++l) a8[l] = std::fma(e8[l], v(j + l), a8[l]);
                            }
                            for (; j < natoms; ++j) a8[0] = std::fma(elemA(i, j), v(j), a8[0]);
                            acc = ((a8[0] + a8[1]) + (a8[2] + a8[3])) + ((a8[4] + a8[5]) + (a8[6] + a8[7]));
                        }
                        y(i) = acc;
                    }
                };
                const int T = (pool && num_threads > 1 && natoms > 64) ? std::min(num_threads, natoms) : 1;
                if (T > 1) {
                    std::vector<std::future<void>> fut;
                    for (int t = 1; t < T; ++t) fut.push_back(pool->enqueue(rows, t, T));
                    rows(0, T);
                    for (auto& f : fut) f.get();
                } else {
                    rows(0, 1);
                }
            };
            bool ok = true;
            new_charges = solveSplitChargeSystemOp(applyA, elemA, x.head(natoms), natoms, *m_sqe_ctx, ok);
            if (!ok) {
                CurcumaLogger::warn("EEQ/SQE: thin split-charge CG did not converge, dense matrix for this step");
                ++m_thin_hook_fallbacks;
                m_deferred_constraint_A = nullptr;
                m_phase2_free_active = matrix_free;
                expandPackedPhase2(natoms, nfrag);
                m_phase2_free_active = false;
                new_charges = solveSplitChargeSystem(MatrixCRef(A.topLeftCorner(natoms, natoms)), x.head(natoms), natoms, *m_sqe_ctx);
            }
            m_fp32_free_in = Phase2FreeInputs{};
        } else if (m_sqe_ctx && m_sqe_ctx->q0 && m_sqe_ctx->q0->size() == natoms) {
            const MatrixCRef A_nn = A.topLeftCorner(natoms, natoms);
            // soft mu q0 rule (Claude Generated, Sep 24, 2026; _log/MU_CUSP_STATUS.md): hand
            // out the geometry-dependent ingredients of A and x so the caller can differentiate
            // the probe mu analytically.
            if (m_sqe_ctx->terms) {
                m_sqe_ctx->terms->alpha = alpha_corrected;
                m_sqe_ctx->terms->cnf.resize(natoms);
                for (int i = 0; i < natoms; ++i)
                    m_sqe_ctx->terms->cnf(i) = getParameters(atoms[i], cn(i)).cnf;
                m_sqe_ctx->terms->cutoff_sq = EEQ_CUTOFF_SQ;
                m_sqe_ctx->terms->reaction_field = (m_reaction_field && m_reaction_field->rows() == natoms);
            }
            new_charges = solveSplitChargeSystem(A_nn, x.head(natoms), natoms, *m_sqe_ctx);
        } else {
        // rev_frag_soft_charge (Claude Generated, Nov 20, 2026): the fragment rows read C q - L lambda = Q,
        // so touching fragments exchange charge t = c (lambda_A - lambda_B); the total of every set of
        // contact-connected fragments stays exact (L 1 = 0 on it). Dense LU on the full KKT matrix.
        // Q48: L is built here from the contacts, in the order and with the sums of the former GFNFF build.
        auto dense_soft_solve = [&]() {
            m_deferred_constraint_A = defer_constraints ? &A : nullptr;
            fillDeferredConstraintBlock(natoms, nfrag);
            Matrix K = A.topLeftCorner(m, m);
            Matrix L = Matrix::Zero(nfrag, nfrag);
            for (const auto& e : *m_frag_soft_contacts) {
                L(e.a, e.a) += e.c; L(e.b, e.b) += e.c;
                L(e.a, e.b) -= e.c; L(e.b, e.a) -= e.c;
            }
            K.bottomRightCorner(nfrag, nfrag) = -L;
            const Vector sol = Eigen::PartialPivLU<Matrix>(K).solve(x.head(m));
            if (sol.allFinite()) {
                new_charges = sol.head(natoms);
                m_frag_soft_lambda = sol.tail(nfrag);
                m_frag_soft_solved = true;
            } else {
                CurcumaLogger::warn("EEQ Phase 2: soft fragment solve (rev_frag_soft_charge) not finite, integer constraint used");
                new_charges = dispatchSolve(A, x, natoms, nfrag, total_charge, pool, num_threads, "final charges");
            }
        };
        if (thin_hooks) {
            // Q48 (Claude Generated, Dec 19, 2026): revgfnff hooks on the thin path. The stored (packed / FP32 / dense)
            // or matrix-free plain EEQ block A runs the projected PCG with the correction operator H (scaled pairs,
            // regularised pairs, soft-fragment components, see Phase2HookOperator); the right-hand side gains
            // C^T L^+ Q and the constraint groups are the contact components. A failed solve takes the dense path
            // of before (full matrix with the hooks written in, KKT LU or dispatchSolve) for this step.
            Phase2HookOperator& H = m_p2hook;
            H.clear();
            H.active = true;
            auto add_pair = [&](int i, int j, double h) {
                if (H.nb.empty()) H.nb.resize(natoms);
                H.nb[i].emplace_back(j, h);
                H.nb[j].emplace_back(i, h);
            };
            if (!m_scaled_pairs.empty()) {
                // A_ij s^k - A_ij with k = how often the pair is listed (the dense path multiplies once per listing)
                std::map<std::pair<int, int>, int> times;
                for (const auto& [i, j] : m_scaled_pairs) {
                    if (i < 0 || j < 0 || i >= natoms || j >= natoms || i == j) continue;
                    ++times[{ std::max(i, j), std::min(i, j) }];
                }
                for (const auto& [ij, k] : times) {
                    const double a0 = phase2ElementFromR(dist(ij.first, ij.second), alpha_corrected(ij.first) + alpha_corrected(ij.second),
                                                         EEQ_CUTOFF_SQ, farfield);
                    add_pair(ij.first, ij.second, a0 * std::pow(m_scaled_pair_factor, k) - a0);
                }
            }
            for (const auto& [i, j, lam] : m_p2reg_pairs) {
                if (H.diag.empty()) H.diag.assign(natoms, 0.0);
                H.diag[i] += lam;
                H.diag[j] += lam;
                add_pair(i, j, -lam);
            }
            // constraint groups and right-hand side
            Vector rhs_atoms = x.head(natoms);
            std::vector<int> group = atom_frag;
            Vector rhs_groups = x.segment(natoms, nfrag);
            int ngroups = nfrag;
            std::vector<Vector> comp_LpQ;
            if (soft_now) {
                H.soft = true;
                H.atom_frag = atom_frag;
                // components of the contact graph (union-find over fragments, root = smallest fragment index)
                std::vector<int> root(nfrag);
                for (int f = 0; f < nfrag; ++f) root[f] = f;
                std::function<int(int)> find = [&](int f) { return root[f] == f ? f : (root[f] = find(root[f])); };
                for (const auto& e : *m_frag_soft_contacts) {
                    const int ra = find(e.a), rb = find(e.b);
                    if (ra != rb) root[std::max(ra, rb)] = std::min(ra, rb);
                }
                std::vector<char> touched(nfrag, 0);
                for (const auto& e : *m_frag_soft_contacts) touched[e.a] = touched[e.b] = 1;
                H.frag_comp.assign(nfrag, -1);
                H.frag_local.assign(nfrag, -1);
                std::vector<int> comp_of_root(nfrag, -1);
                for (int f = 0; f < nfrag; ++f) {
                    if (!touched[f]) continue;
                    const int r = find(f);
                    if (comp_of_root[r] < 0) { comp_of_root[r] = static_cast<int>(H.comp_frags.size()); H.comp_frags.emplace_back(); }
                    const int c = comp_of_root[r];
                    H.frag_comp[f] = c;
                    H.frag_local[f] = static_cast<int>(H.comp_frags[c].size());
                    H.comp_frags[c].push_back(f);
                }
                // L_c^+ = (L_c + J/k)^-1 - J/k for a connected Laplacian (J the all-ones matrix)
                const int nc = static_cast<int>(H.comp_frags.size());
                std::vector<Matrix> Lc(nc);
                for (int c = 0; c < nc; ++c) Lc[c] = Matrix::Zero(H.comp_frags[c].size(), H.comp_frags[c].size());
                for (const auto& e : *m_frag_soft_contacts) {
                    const int c = H.frag_comp[e.a], la = H.frag_local[e.a], lb = H.frag_local[e.b];
                    Lc[c](la, la) += e.c; Lc[c](lb, lb) += e.c;
                    Lc[c](la, lb) -= e.c; Lc[c](lb, la) -= e.c;
                }
                H.comp_Lp.resize(nc);
                comp_LpQ.resize(nc);
                for (int c = 0; c < nc; ++c) {
                    const int k = static_cast<int>(H.comp_frags[c].size());
                    const Matrix J = Matrix::Constant(k, k, 1.0 / k);
                    H.comp_Lp[c] = Eigen::FullPivLU<Matrix>(Lc[c] + J).inverse() - J;
                    Vector Qc(k);
                    for (int l = 0; l < k; ++l) Qc(l) = x(natoms + H.comp_frags[c][l]);
                    comp_LpQ[c] = H.comp_Lp[c] * Qc;
                }
                for (int i = 0; i < natoms; ++i) {
                    const int f = atom_frag[i];
                    if (f >= 0 && H.frag_comp[f] >= 0) rhs_atoms(i) += comp_LpQ[H.frag_comp[f]](H.frag_local[f]);
                }
                // groups: one per component, one per fragment without a contact; totals = sum of Q_f
                std::vector<int> fgroup(nfrag, -1);
                std::vector<double> gq;
                for (int f = 0; f < nfrag; ++f) {
                    const int c = H.frag_comp[f];
                    const int rep = (c >= 0) ? H.comp_frags[c][0] : f;
                    if (fgroup[rep] < 0) { fgroup[rep] = static_cast<int>(gq.size()); gq.push_back(0.0); }
                    fgroup[f] = fgroup[rep];
                    gq[fgroup[f]] += x(natoms + f);
                }
                ngroups = static_cast<int>(gq.size());
                rhs_groups = Eigen::Map<const Vector>(gq.data(), ngroups);
                for (int i = 0; i < natoms; ++i) group[i] = atom_frag[i] >= 0 ? fgroup[atom_frag[i]] : -1;
            }
            if (CurcumaLogger::get_verbosity() >= 1) {   // the line of dispatchSolve, the hooks named at verbosity 2
                const EEQSolveMethod mres = resolveMethod(m_solve_method, natoms, nfrag, m_ppcg_min_atoms, m_ppcg_min_nfrag);
                reportSolverLine(fmt::format("EEQ solver (final charges): {}{} [CPU{}], N={}, nfrag={}", methodName(mres),
                    m_solve_method == EEQSolveMethod::Auto ? " (auto)" : "", m_solver_line_suffix, natoms, nfrag));
            }
            CitationRegistry::cite("eeq_ppcg", "gfnff");
            if (m_verbosity >= 2)
                CurcumaLogger::info(fmt::format("EEQ Phase 2 thin hooks: {} pair entries, {} regularised pairs, {} contact components, {} constraint groups ({})",
                    m_scaled_pairs.size(), m_p2reg_pairs.size(), H.comp_frags.size(), ngroups,
                    matrix_free ? "matrix-free" : m_phase2_packed.active ? "packed" : "stored"));
            m_deferred_constraint_A = defer_constraints ? &A : nullptr;
            m_ppcg_packed = m_phase2_packed.active ? &m_phase2_packed : nullptr;
            m_phase2_free_active = matrix_free;
            if ((m_ppcg_packed && m_ppcg_packed->fp32) || matrix_free)
                m_fp32_free_in = Phase2FreeInputs{ &geometry_bohr, alpha_corrected.data(), gam_corrected.data(), EEQ_CUTOFF_SQ, farfield };
            static const Matrix kEmptyHook;
            const bool stored_dense = !m_ppcg_packed && !matrix_free;
            m_ppcg_atom_frag = &group;
            m_ppcg_hook = &H;
            Vector q_thin;
            try {
                q_thin = solveWithProjectedPCG(stored_dense ? MatrixCRef(A.topLeftCorner(natoms, natoms)) : MatrixCRef(kEmptyHook),
                                               rhs_atoms, MatrixCRef(kEmptyHook), rhs_groups, natoms, ngroups);
            } catch (...) {
                m_ppcg_hook = nullptr;
                m_ppcg_atom_frag = &atom_frag;
                throw;
            }
            m_ppcg_hook = nullptr;
            m_ppcg_atom_frag = &atom_frag;
            if (q_thin.size() == natoms && q_thin.allFinite()) {
                new_charges = q_thin;
                free_now = m_phase2_free_active;
                hook_quad = !H.diag.empty() || !H.nb.empty();
                if (soft_now) {
                    // lambda_f = (L^+ (C q - Q))_f inside a component; the per-component constant t of the KKT solution
                    // is not formed (only differences lambda_A - lambda_B are read: transfer energy and its gradient)
                    m_frag_soft_lambda = Vector::Zero(nfrag);
                    for (int c = 0; c < static_cast<int>(H.comp_frags.size()); ++c) {
                        const int k = static_cast<int>(H.comp_frags[c].size());
                        Vector Cq = Vector::Zero(k);
                        for (int i = 0; i < natoms; ++i)
                            if (atom_frag[i] >= 0 && H.frag_comp[atom_frag[i]] == c) Cq(H.frag_local[atom_frag[i]]) += q_thin(i);
                        const Vector lam = H.comp_Lp[c] * Cq - comp_LpQ[c];
                        for (int l = 0; l < k; ++l) m_frag_soft_lambda(H.comp_frags[c][l]) = lam(l);
                    }
                    m_frag_soft_solved = true;
                }
            } else {
                CurcumaLogger::warn("EEQ Phase 2: thin hook solve (projected PCG) failed, dense matrix with the hooks for this step");
                ++m_thin_hook_fallbacks;
                if (m_phase2_packed.active || m_phase2_free_active) expandPackedPhase2(natoms, nfrag);
                else fillDeferredConstraintBlock(natoms, nfrag);
                m_phase2_free_active = false;
                m_ppcg_packed = nullptr;
                free_now = false;
                // the dense path's order: scaled pairs into the built block, then the regularisation
                for (const auto& [i, j] : m_scaled_pairs) {
                    if (i < 0 || j < 0 || i >= natoms || j >= natoms || i == j) continue;
                    A(i, j) *= m_scaled_pair_factor;
                    A(j, i) *= m_scaled_pair_factor;
                }
                for (const auto& [i, j, lam] : m_p2reg_pairs) {
                    A(i, i) += lam; A(j, j) += lam; A(i, j) -= lam; A(j, i) -= lam;
                }
                if (soft_now) dense_soft_solve();
                else new_charges = dispatchSolve(A, x, natoms, nfrag, total_charge, pool, num_threads, "final charges");
            }
            m_phase2_free_active = false;
            m_fp32_free_in = Phase2FreeInputs{};
            m_ppcg_packed = nullptr;
            m_deferred_constraint_A = nullptr;
        } else if (soft_now) {
            dense_soft_solve();
        } else {
            // Oct 2026 (devel/methods): the projected PCG leaves the constraint block unwritten;
            // dispatchSolve fills it only before a direct-solver fallback. The split-charge
            // branch above reads only the natoms x natoms block and needs no constraint rows.
            // Merge Dec 19, 2026: the packed / FP32 / matrix-free Phase-2 storage of feature/gfnff-large-systems
            // on this branch; Q48: with a revgfnff hook the thin_hooks branch above takes it.
            m_deferred_constraint_A = defer_constraints ? &A : nullptr;
            m_ppcg_packed = m_phase2_packed.active ? &m_phase2_packed : nullptr;
            m_phase2_free_active = matrix_free;   // C2-2 (Dec 2026); reset by expandPackedPhase2 on a fallback
            if ((m_ppcg_packed && m_ppcg_packed->fp32) || matrix_free)   // C1/C2-2 (Dec 2026): inputs of the matrix-free FP64 product
                m_fp32_free_in = Phase2FreeInputs{ &geometry_bohr, alpha_corrected.data(), gam_corrected.data(), EEQ_CUTOFF_SQ, farfield };
            new_charges = dispatchSolve(A, x, natoms, nfrag, total_charge, pool, num_threads, "final charges");
            free_now = m_phase2_free_active;   // still true: solved without any stored matrix
            m_phase2_free_active = false;
            m_fp32_free_in = Phase2FreeInputs{};
            m_ppcg_packed = nullptr;
            m_deferred_constraint_A = nullptr;
        }
        }
        m_ppcg_geometry = nullptr;
        m_ppcg_atom_frag = nullptr;
        m_ppcg_pool = nullptr;
        const auto t_p2_plaus = p2now();
        if (eeqMemCheckpointOn()) eeqMemCheckpoint("p2_after_solve", memoryReport());   // P1 (Dec 2026)
        if (m_p2prof_on) m_p2prof.dispatch_ms += p2ms(t_p2_solve, t_p2_plaus);
        if (m_verbosity >= 2) {
            const auto t_p2_end = std::chrono::high_resolution_clock::now();
            const double ms_prep  = std::chrono::duration<double, std::milli>(t_p2_solve - t_p2_start).count();
            const double ms_solve = std::chrono::duration<double, std::milli>(t_p2_end - t_p2_solve).count();
            CurcumaLogger::info(fmt::format("[EEQ] Phase 2 timing: corrections+matrix {:.1f} ms, solve {:.1f} ms (N={}, nfrag={})",
                                            ms_prep, ms_solve, natoms, nfrag));
        }

        // Empty return from dispatchSolve signals all solvers failed.
        // Prefer the last successful Phase 2 charges (from a prior step) over Phase 1
        // topology_charges — Phase 2 charges are geometrically accurate and the energy
        // computed with them is physically reasonable. For small optimizer steps the
        // charges from the previous step are an excellent approximation.
        if (new_charges.size() != natoms) {
            if (isValidChargeCache(m_last_successful_charges, natoms, total_charge)) {
                CurcumaLogger::warn(fmt::format(
                    "EEQ Phase 2: all solvers failed for N={}, using last successful charges as fallback",
                    natoms));
                return m_last_successful_charges;
            }
            CurcumaLogger::warn(fmt::format(
                "EEQ Phase 2: all solvers failed for N={}, no valid prior charges - using Phase 1 topology charges",
                natoms));
            // Claude Generated (Apr 2026): Remember that Phase 2 is garbage for this system.
            m_phase2_historically_implausible = true;
            m_phase2_implausible_natoms = natoms;
            return topology_charges;
        }

        // Claude Generated (March 2026): Print Phase 2 solution charges
        if (m_verbosity >= 3 && iteration == 0 && natoms <= 10) {
            std::cerr << "\nPhase 2 solution charges:" << std::endl;
            for (int i = 0; i < natoms; ++i) {
                std::cerr << fmt::format("  q({:2d}) = {:12.6f}  (Z={:2d})", i, new_charges(i), atoms[i]) << std::endl;
            }
            std::cerr << fmt::format("  sum = {:12.6f}", new_charges.sum()) << std::endl;
        }

        // 7. Validate solution — NaN/Inf should already be caught by dispatchSolve,
        // but double-check here and fall back to topology_charges rather than uniform 0.
        bool solution_valid = true;
        for (int i = 0; i < natoms; ++i) {
            if (std::isnan(new_charges[i]) || std::isinf(new_charges[i])) {
                CurcumaLogger::error(fmt::format("Phase 2 EEQ: Invalid charge[{}] = {} (Z={})",
                                                 i, new_charges[i], atoms[i]));
                solution_valid = false;
                break;
            }
        }

        if (!solution_valid) {
            if (isValidChargeCache(m_last_successful_charges, natoms, total_charge)) {
                CurcumaLogger::warn("EEQ Phase 2: invalid solution, using last successful charges as fallback");
                return m_last_successful_charges;
            }
            CurcumaLogger::warn("EEQ Phase 2: invalid solution, no valid prior charges - using Phase 1 topology charges");
            // Claude Generated (Apr 2026): Remember that Phase 2 is garbage for this system.
            m_phase2_historically_implausible = true;
            m_phase2_implausible_natoms = natoms;
            return topology_charges;
        }

        // Claude Generated (April 2026): Phase 2 charge plausibility check + dump
        // dispatchSolve may return non-NaN charges that are still numerically garbage
        // (e.g., from a near-singular matrix). Fall back to Phase 1 topology charges
        // when the solution is clearly non-physical.
        //
        // Uses the cached A matrix directly — no O(N²) distance/erf recomputation.
        // E = 0.5 * q^T * A_nn * q - Σ q_i * chi_i   (chi_i = chi_corrected + cnf*sqrt(CN))
        // rev-gfnff stage 2: the SQE solution is bounded by construction (q -> q0 as the bonds
        // harden), and the Phase-1 comparison below assumes the fragment-constrained minimum,
        // so it would fire spuriously on a deliberately localised charge distribution. The
        // NaN/Inf check above and the caller's |q| < 50 guard stay in force.
        if (!m_sqe_ctx) {
            // Oct 2026: both quadratic forms q^T A_nn q (Phase-1 and Phase-2 charges) in ONE pass over
            // the full rows of A_nn (428 MB at N = 7320), rows split over the pool. Formerly two serial
            // MKL dgemv (24 ms). The summation order is fixed and independent of the thread count:
            // per row 4 interleaved partial sums (j mod 4) combined as (s0+s1)+(s2+s3), then rows
            // summed in order within blocks of 64 rows, then blocks in order. It is NOT the MKL order,
            // so e_coul_p1/p2 move in the last bits; they only feed the ratio test below (> 5) and
            // the dump_charges file, never the charges, energy or gradient.
            // Dec 2026 (H5): with packed storage A is empty; A_nn is then not read (tiled path below).
            const bool packed_now = m_phase2_packed.active;
            const MatrixCRef A_nn = (packed_now || free_now) ? MatrixCRef(A) : MatrixCRef(A.topLeftCorner(natoms, natoms));
            auto chi_term = [&](const Vector& q) -> double {
                double chi_sum = 0.0;
                for (int i = 0; i < natoms; ++i) {
                    EEQParameters params = getParameters(atoms[i], cn(i));
                    chi_sum += q(i) * (chi_corrected(i) + params.cnf * std::sqrt(std::abs(cn(i))));
                }
                return chi_sum;
            };
            double quad_p1 = 0.0, quad_p2 = 0.0;
            // Dec 2026 (H6): large gas-phase systems read only the upper triangle of tiles, bitwise the same
            // two numbers (quadFormsSymmetricTiled). The reaction field is added to A without a symmetry
            // guarantee in the last bit, so solvated runs keep the full-row pass.
            if (free_now) {
                // C2-2 (Dec 2026): no stored matrix; the same two numbers from elements formed on the fly (another
                // summation order than the stored passes: last bits; ratio test and dump file only).
                phase2FreeQuadForms(geometry_bohr, alpha_corrected.data(), gam_corrected.data(), EEQ_CUTOFF_SQ, farfield,
                                    topology_charges.data(), new_charges.data(), natoms, pool, num_threads, quad_p1, quad_p2);
            } else if (packed_now && m_phase2_packed.fp32) {
                // C1 (Dec 2026): FP32 storage. q^T A q from the stored upper side (diagonal tiles both triangles,
                // tiles J > I twice), FP64 products and sums, per block row in a fixed order, block rows in order.
                // Feeds only the ratio test and the dump file, as the FP64 passes.
                const PackedUpperBlocks& P = m_phase2_packed;
                const int nbq = (natoms + P.block - 1) / P.block;
                std::vector<double> part1(nbq, 0.0), part2(nbq, 0.0);
                const double* q1 = topology_charges.data();
                const double* q2 = new_charges.data();
                auto qf_worker = [&](int t_id, int T) {
                    for (int b = t_id; b < nbq; b += T) {
                        const int i0 = b * P.block, i1 = std::min(natoms, i0 + P.block);
                        double s1 = 0.0, s2 = 0.0;
                        for (int i = i0; i < i1; ++i) {
                            const float* row = P.rowf(i);
                            // 8 interleaved partial sums (j mod 8 from the row start), combined pairwise: fixed order
                            double d1[8] = {}, d2[8] = {}, o1[8] = {}, o2[8] = {};
                            int j = i0;
                            for (; j + 8 <= i1; j += 8)
                                for (int l = 0; l < 8; ++l) { const double a = row[j + l]; d1[l] = std::fma(a, q1[j + l], d1[l]); d2[l] = std::fma(a, q2[j + l], d2[l]); }
                            for (; j < i1; ++j) { const double a = row[j]; d1[0] = std::fma(a, q1[j], d1[0]); d2[0] = std::fma(a, q2[j], d2[0]); }
                            for (; j + 8 <= natoms; j += 8)
                                for (int l = 0; l < 8; ++l) { const double a = row[j + l]; o1[l] = std::fma(a, q1[j + l], o1[l]); o2[l] = std::fma(a, q2[j + l], o2[l]); }
                            for (; j < natoms; ++j) { const double a = row[j]; o1[0] = std::fma(a, q1[j], o1[0]); o2[0] = std::fma(a, q2[j], o2[0]); }
                            auto lsum = [](const double* v) { return ((v[0] + v[1]) + (v[2] + v[3])) + ((v[4] + v[5]) + (v[6] + v[7])); };
                            s1 += q1[i] * (lsum(d1) + 2.0 * lsum(o1));
                            s2 += q2[i] * (lsum(d2) + 2.0 * lsum(o2));
                        }
                        part1[b] = s1;
                        part2[b] = s2;
                    }
                };
                const int Tq = (pool && num_threads > 1 && nbq > 1) ? std::min(num_threads, nbq) : 1;
                if (Tq > 1) {
                    std::vector<std::future<void>> futures;
                    futures.reserve(Tq - 1);
                    for (int t = 1; t < Tq; ++t) futures.push_back(pool->enqueue(qf_worker, t, Tq));
                    qf_worker(0, Tq);
                    for (auto& f : futures) f.get();
                } else {
                    qf_worker(0, 1);
                }
                for (int b = 0; b < nbq; ++b) { quad_p1 += part1[b]; quad_p2 += part2[b]; }
            } else if (packed_now || (natoms >= kPackedPhase2MinAtoms && !m_reaction_field)) {
                std::vector<const double*> rows(natoms);
                for (int i = 0; i < natoms; ++i)
                    rows[i] = packed_now ? m_phase2_packed.row(i)
                                         : A_nn.data() + static_cast<size_t>(i) * static_cast<size_t>(A_nn.outerStride());
                quadFormsSymmetricTiled(rows.data(), natoms, packed_now ? m_phase2_packed.block : 128,
                                        topology_charges.data(), new_charges.data(), pool, num_threads,
                                        quad_p1, quad_p2);
            } else {
                constexpr int kRowBlock = 64;
                const int nblocks = (natoms + kRowBlock - 1) / kRowBlock;
                std::vector<double> part1(nblocks, 0.0), part2(nblocks, 0.0);
                const double* q1 = topology_charges.data();
                const double* q2 = new_charges.data();
                const double* a0 = A_nn.data();
                const Eigen::Index lda = A_nn.outerStride();
                auto quad_worker = [&](int t_id, int T) {
                    for (int b = t_id; b < nblocks; b += T) {
                        const int i_end = std::min(natoms, (b + 1) * kRowBlock);
                        double s1 = 0.0, s2 = 0.0;
                        for (int i = b * kRowBlock; i < i_end; ++i) {
                            const double* row = a0 + static_cast<size_t>(i) * lda;
                            double r1[4] = {0.0, 0.0, 0.0, 0.0}, r2[4] = {0.0, 0.0, 0.0, 0.0};
                            int j = 0;
                            for (; j + 4 <= natoms; j += 4) {
                                for (int k = 0; k < 4; ++k) {
                                    r1[k] += row[j + k] * q1[j + k];
                                    r2[k] += row[j + k] * q2[j + k];
                                }
                            }
                            for (int k = 0; j < natoms; ++j, ++k) {
                                r1[k] += row[j] * q1[j];
                                r2[k] += row[j] * q2[j];
                            }
                            s1 += q1[i] * ((r1[0] + r1[1]) + (r1[2] + r1[3]));
                            s2 += q2[i] * ((r2[0] + r2[1]) + (r2[2] + r2[3]));
                        }
                        part1[b] = s1;
                        part2[b] = s2;
                    }
                };
                const int Tq = (pool && num_threads > 1 && nblocks > 1) ? std::min(num_threads, nblocks) : 1;
                if (Tq > 1) {
                    std::vector<std::future<void>> futures;
                    futures.reserve(Tq - 1);
                    for (int t = 1; t < Tq; ++t) futures.push_back(pool->enqueue(quad_worker, t, Tq));
                    quad_worker(0, Tq);
                    for (auto& f : futures) f.get();
                } else {
                    quad_worker(0, 1);
                }
                for (int b = 0; b < nblocks; ++b) {
                    quad_p1 += part1[b];
                    quad_p2 += part2[b];
                }
            }
            if (hook_quad) {   // Q48: the dense path had the pair corrections inside A_nn
                quad_p1 += m_p2hook.pairQuad(topology_charges);
                quad_p2 += m_p2hook.pairQuad(new_charges);
            }
            double e_coul_p1 = 0.5 * quad_p1 - chi_term(topology_charges);
            double e_coul_p2 = 0.5 * quad_p2 - chi_term(new_charges);
            double max_q_p2 = new_charges.cwiseAbs().maxCoeff();
            double max_q_p1 = topology_charges.cwiseAbs().maxCoeff();

            // Dump to JSON if requested (for offline analysis of bad Phase 2 solves)
            if (m_config.get<bool>("dump_charges", false)) {
                json dump;
                dump["natoms"] = natoms;
                dump["nfrag"] = nfrag;
                dump["total_charge"] = total_charge;
                dump["e_coulomb_phase1"] = e_coul_p1;
                dump["e_coulomb_phase2"] = e_coul_p2;
                dump["max_q_phase1"] = max_q_p1;
                dump["max_q_phase2"] = max_q_p2;
                dump["solver_method"] = (m_solve_method == EEQSolveMethod::PCG) ? "PCG"
                    : (m_solve_method == EEQSolveMethod::SchurCholesky) ? "SchurCholesky"
                    : (m_solve_method == EEQSolveMethod::Auto) ? "Auto"
                    : (m_solve_method == EEQSolveMethod::Sytrf) ? "sytrf"
                    : "LU";
                for (int i = 0; i < natoms; ++i) {
                    json atom;
                    atom["Z"] = atoms[i];
                    atom["cn"] = cn(i);
                    atom["q_phase1"] = topology_charges(i);
                    atom["q_phase2"] = new_charges(i);
                    dump["atoms"].push_back(atom);
                }
                std::string fname = BMTUtils::processOutputPath(fmt::format("charges_dump_N{}.json", natoms));
                std::ofstream ofs(fname);
                ofs << dump.dump(2) << std::endl;
                CurcumaLogger::info(fmt::format("EEQ: Charge dump saved to {}", fname));
            }

            // Plausibility: max |q| should not be >> max |q| from Phase 1
            // For organic systems, charges are typically -1..+1. |q| > 10 is clearly garbage.
            double q_threshold = std::max(10.0, 5.0 * max_q_p1);
            if (max_q_p2 > q_threshold) {
                CurcumaLogger::warn(fmt::format(
                    "EEQ Phase 2: implausible charges (max |q| = {:.2f}, Phase 1 max = {:.2f}), using Phase 1",
                    max_q_p2, max_q_p1));
                s_phase2_implausible_count.fetch_add(1, std::memory_order_relaxed);  // Dec 4, 2026: counter only
                current_charges = topology_charges;
                // Do NOT overwrite m_last_successful_charges — the Phase 2 result was
                // garbage, but the cache still holds a good result from a previous step.
                // Phase 1 topology_charges are used for THIS step but must not poison
                // the cache for future steps. Transient hint only (reset on the next plausible
                // solve); no longer a permanent freeze (Claude Generated, Jun 2026).
                m_phase2_historically_implausible = true;
                m_phase2_implausible_natoms = natoms;
                break;
            }

            // Plausibility: Coulomb energy should not be wildly different
            double e_diff_ratio = std::abs(e_coul_p2 - e_coul_p1) / (std::abs(e_coul_p1) + 1.0);
            if (e_diff_ratio > 5.0) {
                CurcumaLogger::warn(fmt::format(
                    "EEQ Phase 2: Coulomb energy ratio {:.1f} (P2={:.2e}, P1={:.2e}), using Phase 1",
                    e_diff_ratio, e_coul_p2, e_coul_p1));
                s_phase2_ratio_reject_count.fetch_add(1, std::memory_order_relaxed);  // Dec 4, 2026: counter only
                current_charges = topology_charges;
                // Per-step fallback only; keep the cache intact. The flag is a transient hint
                // (drives the Auto many-fragment Batched route) and is reset on the next
                // plausible solve — it no longer permanently freezes Phase-2 (Jun 2026).
                m_phase2_historically_implausible = true;
                m_phase2_implausible_natoms = natoms;
                break;
            }

            // Plausible Phase-2 this step → clear the transient implausible flag so a single
            // bad geometry never permanently demotes the run (Claude Generated, Jun 2026).
            m_phase2_historically_implausible = false;
        }
        if (m_p2prof_on) m_p2prof.plausibility_ms += p2ms(t_p2_plaus, p2clk::now());

        // Check convergence for iterative case
        if (use_iterative && iteration > 0) {
            double max_change = (new_charges - current_charges).cwiseAbs().maxCoeff();

            if (m_verbosity >= 3) {
                CurcumaLogger::info(fmt::format("EEQ Phase 2: Iteration {} - Max charge change: {:.2e}",
                                               iteration, max_change));
            }

            if (max_change < convergence_threshold) {
                converged = true;
                if (m_verbosity >= 2) {
                    CurcumaLogger::success(fmt::format("EEQ Phase 2: Converged after {} iterations", iteration));
                }
            }

            current_charges = new_charges;
        } else {
            // Non-iterative case or first iteration - just store the result
            current_charges = new_charges;
            if (!use_iterative) {
                // If not using iterative refinement, break after first iteration
                break;
            }
        }

        iteration++;

    } while (use_iterative && iteration < max_iterations && !converged);

    // Warn if iterative refinement did not converge
    if (use_iterative && !converged) {
        if (m_allow_unconverged) {
            CurcumaLogger::warn(fmt::format("EEQ Phase 2: Did not converge after {} iterations (allow_unconverged_charges=true), using best estimate", iteration));
        } else if (m_verbosity >= 1) {
            CurcumaLogger::warn(fmt::format("EEQ Phase 2: Did not converge after {} iterations, using best estimate", iteration));
        }
    }

    // Store final result
    final_charges = current_charges;

    // Validate charge conservation
    double total = final_charges.sum();
    if (std::abs(total - total_charge) > 1e-6) {
        CurcumaLogger::warn(fmt::format("EEQ Phase 2: Charge sum = {:.6f} (expected {})",
                                        total, total_charge));
    }

    // Store dxi for later use in energy calculation
    m_dxi_stored = dxi;

    // Cache successful Phase 2 result for fallback on future solver failures.
    // On subsequent steps where the solver fails, these provide a physically accurate
    // starting point instead of the cruder Phase 1 topology charges.
    m_last_successful_charges = final_charges;

    // Print PCG convergence summary (one line, resets stats)
    printConvergenceSummary();

    if (m_p2prof_on) {
        m_p2prof.total_ms = p2ms(t_p2_start, p2clk::now());
        m_p2prof.valid = true;
    }
    return final_charges;
}

// ============================================================================================
// rev-gfnff stage 2 (Claude Generated, Sep 2026): split-charge (SQE) model on the bond graph
// docs/REV_GFNFF_STAGE2.md
//
//   q_i = q0_i + sum_j p_ij,   p_ij = -p_ji  (only over pairs that carry bond order)
//   E(p) = 1/2 q^T A q - chi^T q + 1/2 sum_k kappa_k p_k^2,   kappa_k = kappa0_k / b_k
//   dE/dp = 0   <=>   (B^T A B + K) p = -B^T (A q0 - chi)
//
// B is the pair incidence matrix (column k has +1 in row i_k and -1 in row j_k), so
// (A B)(:,k) = A(:,i_k) - A(:,j_k) and (B^T A B)(l,k) = (AB)(i_l,k) - (AB)(j_l,k):
// the whole system costs O(N n_pair + n_pair^2) to assemble instead of a dense triple product.
// ============================================================================================

Vector EEQSolver::solveSplitChargeSystem(const MatrixCRef& A_nn, const Vector& chi, int natoms, SqeContext& ctx) const
{
    const Vector& q0 = *ctx.q0;
    ctx.solved = false;

    // mu_i = chi_i - (A q0)_i: the per-atom EEQ chemical potential at the reference charges.
    // The corner q0 rule of the design ranks fragments by its mean (probe mode returns here).
    const Vector Aq0 = A_nn * q0;
    ctx.mu = chi - Aq0;
    if (!ctx.pairs)
        return q0;

    // --- pair selection: b < bmin means kappa > kappa0 / bmin, i.e. effectively rigid -------
    const std::vector<SqePair>& all = *ctx.pairs;
    ctx.p = Vector::Zero(static_cast<int>(all.size()));
    std::vector<int> keep;
    keep.reserve(all.size());
    for (int k = 0; k < static_cast<int>(all.size()); ++k) {
        const SqePair& pr = all[k];
        if (pr.i < 0 || pr.j < 0 || pr.i >= natoms || pr.j >= natoms || pr.i == pr.j)
            continue;
        if (!(pr.b > ctx.bmin))
            continue;
        keep.push_back(k);
    }
    const int np = static_cast<int>(keep.size());
    // The model energy at the returned q (soft mu q0 rule, Claude Generated Sep 24, 2026;
    // _log/MU_CUSP_STATUS.md): E = 1/2 q A q - chi q + 1/2 sum kappa p^2. It is exactly the
    // charge-dependent part of the workspace energy (Coulomb + SqeHardness), so the difference
    // between two q0 placements of the same corner is E_model(1) - E_model(2). frac pairs are
    // not included (the caller does not blend placements when a pair has frac_c > 0).
    auto fill_e_model = [&](const Vector& qv, const Vector& pv, const std::vector<int>& kept_idx) {
        ctx.e_model = 0.5 * qv.dot(A_nn * qv) - chi.dot(qv);
        for (int k = 0; k < static_cast<int>(kept_idx.size()); ++k) {
            const SqePair& pr = all[kept_idx[k]];
            const double kap = sqeKappa(pr.kappa0, pr.b, ctx.kappa_form, ctx.kappa_exponent) + pr.kappa_x;
            ctx.e_model += 0.5 * kap * pv(k) * pv(k);
        }
    };
    if (np == 0) {
        ctx.solved = true;
        fill_e_model(q0, Vector(), keep);
        return q0; // nothing can move: every fragment keeps its reference charge
    }

    // --- assemble M = B^T A B + K and rhs = -B^T (A q0 - chi) --------------------------------
    // A is symmetric, so column k of A B equals row k of ABt below — rows keep the
    // row-major Matrix contiguous.
    Matrix ABt(np, natoms);
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        ABt.row(k) = A_nn.row(pr.i) - A_nn.row(pr.j);
    }
    Matrix M(np, np);
    for (int l = 0; l < np; ++l) {
        const SqePair& pl = all[keep[l]];
        for (int k = 0; k <= l; ++k) {
            const double v = ABt(k, pl.i) - ABt(k, pl.j);
            M(l, k) = v;
            M(k, l) = v;
        }
    }
    Vector rhs(np);
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        rhs(k) = -(Aq0(pr.i) - chi(pr.i)) + (Aq0(pr.j) - chi(pr.j));
    }
    double kappa_max = 0.0;
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        // Same kappa(b) the workspace hardness kernel differentiates — see sqeKappa(). The P3
        // excess-electron hardness kappa_x is flat in b and simply added (0 unless perceived).
        const double kap = sqeKappa(pr.kappa0, pr.b, ctx.kappa_form, ctx.kappa_exponent) + pr.kappa_x;
        M(k, k) += kap;
        kappa_max = std::max(kappa_max, kap);
    }

    // rev-gfnff P3 alternative "frac" (Claude Generated, Sep 23, 2026,
    // _log/P2P3_ALTERNATIVES_STATUS.md): E_x = sum_m 1/2 lambda_m q_(i_m) q_(j_m), lambda_m =
    // c_m (A_ii + A_jj - 2 A_ij), i.e. A -> A + C with C_(i_m j_m) = C_(j_m i_m) = lambda_m / 2.
    // With q = q0 + B p: M += B^T C B, rhs -= B^T C q0. For one isolated pair this is
    // kappa -> kappa - lambda plus a q0-antisymmetric linear term, so the minimum is independent
    // of which atom q0 put the charge on. Inert (bit-identical) unless some pair has frac_c > 0.
    {
        std::vector<int> fm;
        for (int m = 0; m < static_cast<int>(all.size()); ++m) {
            const SqePair& pm = all[m];
            if (pm.frac_c > 0.0 && pm.i >= 0 && pm.j >= 0 && pm.i < natoms && pm.j < natoms && pm.i != pm.j)
                fm.push_back(m);
        }
        if (!fm.empty()) {
            auto bval = [&](int k, int a) {
                const SqePair& pr = all[keep[k]];
                return (a == pr.i ? 1.0 : 0.0) - (a == pr.j ? 1.0 : 0.0);
            };
            for (int m : fm) {
                const SqePair& pm = all[m];
                const double lam = pm.frac_c * (A_nn(pm.i, pm.i) + A_nn(pm.j, pm.j) - 2.0 * A_nn(pm.i, pm.j));
                const double h = 0.5 * lam;
                for (int l = 0; l < np; ++l) {
                    const double bli = bval(l, pm.i), blj = bval(l, pm.j);
                    if (bli == 0.0 && blj == 0.0)
                        continue;
                    // (C q0) restricted to this pair, projected on column l
                    rhs(l) -= h * (bli * q0(pm.j) + blj * q0(pm.i));
                    for (int k = 0; k < np; ++k)
                        M(l, k) += h * (bli * bval(k, pm.j) + blj * bval(k, pm.i));
                }
            }
        }
    }

    // --- solve ------------------------------------------------------------------------------
    // With kappa = 0 the null space of M is the CYCLE space of the bond graph (any circulation
    // p with B p = 0), so M is singular for every ring system. The right-hand side is in
    // range(B^T), which is orthogonal to that null space, so a tiny ridge picks the
    // minimum-norm p without touching q; two steps of iterative refinement on the UNRIDGED
    // system then remove the ridge's own error. q = q0 + B p is unique in either case.
    const double scale = std::max(1.0, M.diagonal().cwiseAbs().maxCoeff());
    const double ridge = 1e-12 * scale;
    Matrix Mr = M;
    Mr.diagonal().array() += ridge;
    Eigen::LDLT<Matrix> ldlt(Mr);
    Vector p = ldlt.solve(rhs);
    if (!p.allFinite()) {
        CurcumaLogger::warn("EEQ/SQE: split-charge system did not solve, keeping reference charges q0");
        return q0;
    }
    for (int it = 0; it < 2; ++it) {
        const Vector r = rhs - M * p;
        const Vector dp = ldlt.solve(r);
        if (!dp.allFinite())
            break;
        p += dp;
    }

    Vector q = q0;
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        ctx.p(keep[k]) = p(k);
        q(pr.i) += p(k);
        q(pr.j) -= p(k);
    }
    ctx.solved = true;
    fill_e_model(q, p, keep);
    if (m_verbosity >= 3) {
        fmt::print(stderr, "[EEQ/SQE] {} of {} pairs active, max kappa = {:.4f} Eh, max |p| = {:.4f} e\n",
                   np, static_cast<int>(all.size()), kappa_max, p.cwiseAbs().maxCoeff());
    }
    return q;
}

// Q48 (Claude Generated, Dec 19, 2026): split-charge solve with A only as an operator (thin Phase-2 path), see header.
// Same pair selection, kappa(b), frac terms and model energy as solveSplitChargeSystem; the dense LDL^T with ridge and
// two refinement steps is replaced by Jacobi-preconditioned CG on the pair system (memory O(N + n_pair)).
Vector EEQSolver::solveSplitChargeSystemOp(const std::function<void(const Vector&, Vector&)>& applyA,
                                           const std::function<double(int, int)>& elemA, const Vector& chi, int natoms,
                                           SqeContext& ctx, bool& ok) const
{
    ok = true;
    const Vector& q0 = *ctx.q0;
    ctx.solved = false;
    Vector Aq0(natoms);
    applyA(q0, Aq0);
    ctx.mu = chi - Aq0;
    if (!ctx.pairs)
        return q0;
    const std::vector<SqePair>& all = *ctx.pairs;
    ctx.p = Vector::Zero(static_cast<int>(all.size()));
    std::vector<int> keep;
    for (int k = 0; k < static_cast<int>(all.size()); ++k) {
        const SqePair& pr = all[k];
        if (pr.i < 0 || pr.j < 0 || pr.i >= natoms || pr.j >= natoms || pr.i == pr.j) continue;
        if (!(pr.b > ctx.bmin)) continue;
        keep.push_back(k);
    }
    const int np = static_cast<int>(keep.size());
    std::vector<double> kap(np);
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        kap[k] = sqeKappa(pr.kappa0, pr.b, ctx.kappa_form, ctx.kappa_exponent) + pr.kappa_x;
    }
    auto fill_e_model = [&](const Vector& qv, const Vector& pv) {
        Vector Aq(natoms);
        applyA(qv, Aq);
        ctx.e_model = 0.5 * qv.dot(Aq) - chi.dot(qv);
        for (int k = 0; k < np; ++k) ctx.e_model += 0.5 * kap[k] * pv(k) * pv(k);
    };
    if (np == 0) {
        ctx.solved = true;
        fill_e_model(q0, Vector());
        return q0;
    }
    // frac pairs (rev-gfnff P3 alternative): A -> A + C_f with C_f(i_m, j_m) = C_f(j_m, i_m) = lambda_m / 2
    std::vector<std::tuple<int, int, double>> frac;
    for (const SqePair& pm : all)
        if (pm.frac_c > 0.0 && pm.i >= 0 && pm.j >= 0 && pm.i < natoms && pm.j < natoms && pm.i != pm.j)
            frac.emplace_back(pm.i, pm.j, 0.5 * pm.frac_c * (elemA(pm.i, pm.i) + elemA(pm.j, pm.j) - 2.0 * elemA(pm.i, pm.j)));
    auto addCf = [&](const Vector& v, Vector& w) {   // w += C_f v
        for (const auto& [i, j, h] : frac) { w(i) += h * v(j); w(j) += h * v(i); }
    };
    // rhs = -B^T (A q0 - chi) - B^T C_f q0
    Vector g = Aq0 - chi;
    addCf(q0, g);
    Vector rhs(np), dM(np);
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        rhs(k) = -(g(pr.i) - g(pr.j));
        double fdiag = 0.0;
        for (const auto& [i, j, h] : frac)
            if ((i == pr.i && j == pr.j) || (i == pr.j && j == pr.i)) fdiag -= 2.0 * h;
        dM(k) = elemA(pr.i, pr.i) + elemA(pr.j, pr.j) - 2.0 * elemA(pr.i, pr.j) + kap[k] + fdiag;
    }
    Vector v(natoms), Av(natoms);
    auto Mop = [&](const Vector& pv, Vector& out) {
        v.setZero();
        for (int k = 0; k < np; ++k) { const SqePair& pr = all[keep[k]]; v(pr.i) += pv(k); v(pr.j) -= pv(k); }
        applyA(v, Av);
        addCf(v, Av);
        for (int k = 0; k < np; ++k) { const SqePair& pr = all[keep[k]]; out(k) = Av(pr.i) - Av(pr.j) + kap[k] * pv(k); }
    };
    Vector pvec = Vector::Zero(np), r = rhs, z(np), d(np), Md(np);
    auto prec = [&](const Vector& rr, Vector& zz) {
        for (int k = 0; k < np; ++k) zz(k) = (dM(k) > 0.0) ? rr(k) / dM(k) : rr(k);
    };
    prec(r, z);
    d = z;
    double rz = r.dot(z);
    const double tol = m_ppcg_tol * (rhs.norm() + 1.0);
    const int max_iter = std::max(m_ppcg_max_iter, 4 * np);
    int it = 0;
    bool conv = r.norm() <= tol;
    while (!conv && it < max_iter) {
        Mop(d, Md);
        const double dMd = d.dot(Md);
        if (!(dMd > 0.0)) break;
        const double al = rz / dMd;
        pvec += al * d;
        r -= al * Md;
        ++it;
        if (r.norm() <= tol) { conv = true; break; }
        prec(r, z);
        const double rz2 = r.dot(z);
        d = z + (rz2 / rz) * d;
        rz = rz2;
    }
    if (!conv || !pvec.allFinite()) {
        ok = false;
        return Vector();
    }
    Vector q = q0;
    for (int k = 0; k < np; ++k) {
        const SqePair& pr = all[keep[k]];
        ctx.p(keep[k]) = pvec(k);
        q(pr.i) += pvec(k);
        q(pr.j) -= pvec(k);
    }
    ctx.solved = true;
    fill_e_model(q, pvec);
    if (m_verbosity >= 3)
        fmt::print(stderr, "[EEQ/SQE thin] {} of {} pairs active, CG {} iterations, max |p| = {:.4f} e\n",
                   np, static_cast<int>(all.size()), it, pvec.cwiseAbs().maxCoeff());
    return q;
}

Vector EEQSolver::calculateSplitCharges(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& q0,
    const Vector& topology_charges,
    const Vector& cn,
    const std::vector<int>& hybridization,
    const std::optional<TopologyInput>& topology,
    const std::vector<SqePair>& pairs,
    double bmin,
    Vector* p_out,
    bool use_corrections,
    const std::optional<Vector>& alpeeq,
    CxxThreadPool* pool,
    int num_threads,
    int kappa_form,
    double kappa_exponent,
    double* e_model_out)
{
    const int natoms = static_cast<int>(atoms.size());
    if (q0.size() != natoms) {
        CurcumaLogger::error("EEQ/SQE: q0 has the wrong size, falling back to constrained EEQ");
        return calculateFinalCharges(atoms, geometry_bohr, total_charge, topology_charges, cn,
                                     hybridization, topology, use_corrections, alpeeq, pool, num_threads);
    }
    SqeContext ctx;
    ctx.pairs = &pairs;
    ctx.q0 = &q0;
    ctx.bmin = bmin;
    ctx.kappa_form = kappa_form;
    ctx.kappa_exponent = kappa_exponent;

    // Corner safety (Known Issue #21c class): both caches are keyed on geometry + CN, which
    // every topology corner of the same step shares, while dgam / alpeeq / the pair set are
    // per corner. Drop them on both sides of the solve.
    invalidateCholeskyCache();
    invalidateMatrixCache();
    m_sqe_ctx = &ctx;
    Vector q;
    try {
        q = calculateFinalCharges(atoms, geometry_bohr, total_charge, topology_charges, cn,
                                  hybridization, topology, use_corrections, alpeeq, pool, num_threads);
    } catch (...) {
        m_sqe_ctx = nullptr;
        invalidateCholeskyCache();
        invalidateMatrixCache();
        throw;
    }
    m_sqe_ctx = nullptr;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    if (p_out)
        *p_out = ctx.p;
    if (e_model_out)
        *e_model_out = ctx.solved ? ctx.e_model : std::numeric_limits<double>::quiet_NaN();
    return q;
}

Vector EEQSolver::calculateChemicalPotential(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& q,
    const Vector& topology_charges,
    const Vector& cn,
    const std::vector<int>& hybridization,
    const std::optional<TopologyInput>& topology,
    bool use_corrections,
    const std::optional<Vector>& alpeeq,
    ProbeGeometryTerms* terms_out)
{
    const int natoms = static_cast<int>(atoms.size());
    if (q.size() != natoms)
        return Vector();
    SqeContext ctx;      // probe mode: pairs == nullptr, only mu is filled
    ctx.q0 = &q;
    ctx.terms = terms_out;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    m_sqe_ctx = &ctx;
    try {
        calculateFinalCharges(atoms, geometry_bohr, total_charge, topology_charges, cn,
                              hybridization, topology, use_corrections, alpeeq, nullptr, 1);
    } catch (...) {
        m_sqe_ctx = nullptr;
        invalidateCholeskyCache();
        invalidateMatrixCache();
        throw;
    }
    m_sqe_ctx = nullptr;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    return ctx.mu;
}

// rev-gfnff P2 (Claude Generated, Sep 23, 2026): the SQE solve on the Phase-1 matrix.
Vector EEQSolver::calculateTopologySplitCharges(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& cn,
    const std::optional<TopologyInput>& topology,
    const Vector& q0,
    const std::vector<SqePair>& pairs,
    double bmin,
    int kappa_form,
    double kappa_exponent,
    CxxThreadPool* pool,
    int num_threads)
{
    const int natoms = static_cast<int>(atoms.size());
    if (q0.size() != natoms)
        return calculateTopologyCharges(atoms, geometry_bohr, total_charge, cn, topology, true, pool, num_threads);
    SqeContext ctx;
    ctx.pairs = &pairs;
    ctx.q0 = &q0;
    ctx.bmin = bmin;
    ctx.kappa_form = kappa_form;
    ctx.kappa_exponent = kappa_exponent;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    m_sqe_ctx = &ctx;
    Vector q;
    try {
        q = calculateTopologyCharges(atoms, geometry_bohr, total_charge, cn, topology, true, pool, num_threads);
    } catch (...) {
        m_sqe_ctx = nullptr;
        invalidateCholeskyCache();
        invalidateMatrixCache();
        throw;
    }
    m_sqe_ctx = nullptr;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    return q;
}

Vector EEQSolver::calculateTopologyChemicalPotential(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    int total_charge,
    const Vector& cn,
    const std::optional<TopologyInput>& topology,
    const Vector& q)
{
    const int natoms = static_cast<int>(atoms.size());
    if (q.size() != natoms)
        return Vector();
    SqeContext ctx; // probe mode
    ctx.q0 = &q;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    m_sqe_ctx = &ctx;
    try {
        calculateTopologyCharges(atoms, geometry_bohr, total_charge, cn, topology, true, nullptr, 1);
    } catch (...) {
        m_sqe_ctx = nullptr;
        invalidateCholeskyCache();
        invalidateMatrixCache();
        throw;
    }
    m_sqe_ctx = nullptr;
    invalidateCholeskyCache();
    invalidateMatrixCache();
    return ctx.mu;
}

// Claude Generated (Dec 2026, large-system profiling): allocation sizes of the solver's large buffers.
std::vector<std::pair<std::string, size_t>> EEQSolver::memoryReport() const
{
    std::vector<std::pair<std::string, size_t>> r;
    auto mat = [](const Matrix& m) { return static_cast<size_t>(m.size()) * sizeof(double); };
    r.emplace_back(fmt::format("EEQ m_phase2_A ({}x{} augmented)", m_phase2_A.rows(), m_phase2_A.cols()), mat(m_phase2_A));
    r.emplace_back(fmt::format("EEQ m_phase2_packed (upper block rows, N={})", m_phase2_packed.n),
                   static_cast<size_t>(m_phase2_packed.data.size()) * sizeof(double)
                       + static_cast<size_t>(m_phase2_packed.fdata.size()) * sizeof(float));   // Dec 2026 (H5; C1 FP32)
    r.emplace_back(std::string("EEQ m_phase2_distances (packed, own buffer") + (m_phase2_distances_written ? ", written)" : ", allocated, never written)"),
                   static_cast<size_t>(m_phase2_distances.size()) * sizeof(double));
    r.emplace_back("EEQ m_cached_A_offdiag (matrix cache)", mat(m_cached_A_offdiag));
    r.emplace_back("EEQ Cholesky cache (factor + Z2 + S)",
                   static_cast<size_t>(m_chol_cache.chol_factor.size()) * sizeof(double) + mat(m_chol_cache.Z2) + mat(m_chol_cache.S));
    r.emplace_back("EEQ m_pcg_last_Z2 (PCG warm start)", mat(m_pcg_last_Z2));
    if (m_localinv) {
        auto sp = [](const Eigen::SparseMatrix<double, Eigen::RowMajor>& s) {
            return static_cast<size_t>(s.nonZeros()) * (sizeof(double) + sizeof(int))
                 + static_cast<size_t>(s.outerSize() + 1) * sizeof(int);
        };
        r.emplace_back("EEQ localinv G + H (sparse) + S_inv", sp(m_localinv->G) + sp(m_localinv->H) + mat(m_localinv->S_inv)
                       + static_cast<size_t>(m_localinv->geometry.size()) * sizeof(double));
    }
    r.emplace_back("EEQ ppcg matvec scratch (transient per solve)", m_p2prof.matvec_scratch_bytes);
    r.emplace_back("EEQ revgfnff hook operator (Q48 thin path)", m_p2hook.bytes());
    return r;
}

// ===== Correction Terms =====

Vector EEQSolver::calculateDxi(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    const Vector& cn,
    const std::optional<TopologyInput>& topology)
{
    // Claude Generated (December 2025, Session 13): FULL dxi calculation
    // Reference: XTB gfnff_ini.f90:358-403
    // Phase 2.5-2.7: Added pi-system detection (the unused neighbor EN average and its table were removed Nov 2026)

    const int natoms = atoms.size();
    Vector dxi = Vector::Zero(natoms);

    // Estimate hybridization from CN (approximation)
    // Reference: CN-based heuristic (hyb: 1=sp, 2=sp2, 3=sp3)
    // Claude Update December 2025: Now uses geometry and topology for accurate detection
    std::vector<int> hyb = detectHybridization(atoms, geometry_bohr, cn, topology);

    // Pi-system detection (simplified from XTB gfnff_ini.f90:312-336)
    // Reference: XTB defines pi atoms as (sp or sp2) AND (C,N,O,F,S)
    std::vector<bool> is_pi_atom = detectPiSystem(atoms, hyb, topology);

    // NOTE (Feb 2026): amideH detection REMOVED from dxi
    // Fortran gfnff_ini.f90:358-403 does NOT include amideH in dxi
    // amideH is Phase 2 only (line 717: chieeq(i) = chieeq(i) - 0.02)

    // Debug output header (Claude Generated Dec 29, 2025 - Fixed debug visibility)
    if (m_verbosity >= 3) {
        CurcumaLogger::info("\n=== Dxi Calculation (FULL - Phase 2.7) ===");
        CurcumaLogger::info("Reference: XTB gfnff_ini.f90:358-403 + pi-system + neighbor EN");
        CurcumaLogger::info("Atom |  Z | CN  | Hyb | Pi | dxi_total | Components");
        CurcumaLogger::info("-----+----+-----+-----+----+--------+-----------+-----------");
    }

    for (int i = 0; i < natoms; ++i) {
        int ati = atoms[i];
        double dxi_total = 0.0;
        std::string components = "";

        // Get neighbor information if topology available
        int nh = 0;  // Number of H neighbors
        int nn = 0;  // Total number of neighbors
        int nm = 0;  // Number of metal neighbors
        std::string env_desc = "";

        if (topology.has_value()) {
            nn = topology->neighbor_lists[i].size();
            for (int j : topology->neighbor_lists[i]) {
                int Z_j = atoms[j];
                if (Z_j == 1) nh++;
                // Metal check. CORRECTED (Sep 2026): this was a hardcoded transition-metal
                // range (3d/4d/5d only), but the reference counts `imetal(j) /= 0`
                // (gfnff_ini.f90:372), and imetal is `param%metal(Z)` - which includes the
                // MAIN-GROUP metals - demoted to 0 only for a low-coordinate element of
                // group > 3 (gfnff_ini.f90:273-274, "Sn, Pb, Bi with small CN are better
                // described as non-metals"). Missing the main-group metals flipped the sign
                // of the polyvalent-halogen dxi rule below: the bridging chlorines of
                // GMTKN55 AL2X6/al2cl6 took -nn*0.021 instead of +nn*0.05, a 0.142 shift in
                // chieeq that inverted their topology charge (-0.261 vs the reference
                // +0.158) and, through fqq, cost 52 kcal/mol in the bond term.
                if (Z_j >= 1 && Z_j <= 86) {
                    int imetal_j = PeriodicTable::getMetalType(Z_j);
                    const int group_j = periodic_group[Z_j - 1];
                    const int nb_j = static_cast<int>(topology->neighbor_lists[j].size());
                    if (nb_j <= 4 && group_j > 3) imetal_j = 0;
                    if (imetal_j != 0) nm++;
                }
            }
        }

        // ===== Element-Specific Environment Corrections (from XTB) =====
        // Reference: Fortran gfnff_ini.f90:358-403
        // NOTE: amideH is NOT in dxi - it's Phase 2 only (line 717)

        // Boron (Z=5): +0.015 per H neighbor (line 377)
        if (ati == 5 && nh > 0) {
            double corr = nh * 0.015;
            dxi_total += corr;
            components += fmt::format("B-H:{:+.3f} ", corr);
        }

        // Carbon (Z=6): Special cases (lines 379-387)
        if (ati == 6) {
            // Carbene (CN=2, itag==1): make more negative (line 379)
            // CRITICAL FIX (March 2026): Fortran checks itag(i)==1, which is only set
            // when the bond angle < 150° (gfnff_ini2.f90:244-246).
            // For linear molecules like HCN (angle ~180°), itag=0, so dxi=0.
            // Previous code applied dxi=-0.15 to ALL C with nn==2, causing HCN charge error.
            if (nn == 2) {
                bool is_carbene = false;  // Equivalent of itag==1
                // CORRECTED (Sep 2026): prefer the REAL itag whenever the caller supplies it.
                // Re-deriving "carbene" from the angle reproduces only the first half of
                // gfnff_ini2.f90:244-253 and misses two later corrections the reference makes
                // to the same array: the qa < -0.4 override (:251-254) and the aryne rule
                // (:341-351, two bonded carbene carbons cancel each other's tag). On GMTKN55
                // DC13/c20bowl every rim carbon of the cage therefore kept a spurious
                // dxi = -0.15, which drove the EEQ charges ~18x too large and the Coulomb term
                // from -0.0003 to -0.1017 Eh (64 kcal/mol).
                const bool have_itag = topology.has_value()
                    && static_cast<int>(topology->itag.size()) == natoms;
                if (have_itag) {
                    is_carbene = (topology->itag[i] == 1);
                } else if (topology.has_value() && topology->neighbor_lists[i].size() == 2) {
                    int nb1 = topology->neighbor_lists[i][0];
                    int nb2 = topology->neighbor_lists[i][1];
                    // Calculate bond angle at atom i
                    double dx1 = geometry_bohr(nb1, 0) - geometry_bohr(i, 0);
                    double dy1 = geometry_bohr(nb1, 1) - geometry_bohr(i, 1);
                    double dz1 = geometry_bohr(nb1, 2) - geometry_bohr(i, 2);
                    double dx2 = geometry_bohr(nb2, 0) - geometry_bohr(i, 0);
                    double dy2 = geometry_bohr(nb2, 1) - geometry_bohr(i, 1);
                    double dz2 = geometry_bohr(nb2, 2) - geometry_bohr(i, 2);
                    double r1 = std::sqrt(dx1*dx1 + dy1*dy1 + dz1*dz1);
                    double r2 = std::sqrt(dx2*dx2 + dy2*dy2 + dz2*dz2);
                    if (r1 > 1e-10 && r2 > 1e-10) {
                        double cos_angle = (dx1*dx2 + dy1*dy2 + dz1*dz2) / (r1 * r2);
                        cos_angle = std::max(-1.0, std::min(1.0, cos_angle));
                        double angle_deg = curcuma_acos(cos_angle) * 180.0 / M_PI;
                        is_carbene = (angle_deg < 150.0);  // Fortran: phi*180/pi < 150
                    }
                }
                if (is_carbene) {
                    double corr = -0.15;
                    dxi_total += corr;
                    components += "carbene:-0.15 ";
                    env_desc = "carbene";
                }
            }
            // Free CO (C bonded to single O): make O less negative (line 387)
            if (topology.has_value() && nn == 1) {
                for (int j : topology->neighbor_lists[i]) {
                    int nn_j = topology->neighbor_lists[j].size();
                    if (atoms[j] == 8 && nn_j == 1) {
                        // Apply correction to oxygen (will be applied when we process that atom)
                        // Mark in env_desc for now
                        env_desc = "CO";
                    }
                }
            }
        }

        // Oxygen (Z=8): Multiple environment-dependent corrections (lines 391-394)
        if (ati == 8) {
            // Nitro oxygen: O-N=O pi-system (line 391)
            // Reference: ip .ne. 0.and.at(ji) .eq. 7.and.piadr2(ji) .ne. 0
            if (topology.has_value() && nn == 1 && is_pi_atom[i]) {
                for (int j : topology->neighbor_lists[i]) {
                    if (atoms[j] == 7 && is_pi_atom[j]) {
                        double corr = 0.05;
                        dxi_total += corr;
                        components += "nitro:+0.05 ";
                        env_desc = "NO2";
                    }
                }
            }
            // Free CO: oxygen bonded to single C (line 387)
            if (topology.has_value() && nn == 1) {
                for (int j : topology->neighbor_lists[i]) {
                    int nn_j = topology->neighbor_lists[j].size();
                    if (atoms[j] == 6 && nn_j == 1) {
                        double corr = 0.15;
                        dxi_total += corr;
                        components += "CO:+0.15 ";
                        env_desc = "CO";
                    }
                }
            }
            // H2O: lower electronegativity (line 392)
            if (nn == 2 && nh == 2) {
                double corr = -0.02;
                dxi_total += corr;
                components += "H2O:-0.02 ";
                env_desc = "H2O";
            }
            // General O/S: -0.005 per H (line 394)
            if (nh > 0) {
                double corr = -nh * 0.005;
                dxi_total += corr;
                components += fmt::format("O-H:{:+.3f} ", corr);
            }
            // Group 6 (O,S) with nn > 2: +0.005 per neighbor (line 393)
            if (nn > 2) {
                double corr = nn * 0.005;
                dxi_total += corr;
                components += fmt::format("O-nn:{:+.3f} ", corr);
            }
        }

        // Sulfur (Z=16): Same as oxygen for some corrections (line 394)
        if (ati == 16) {
            if (nh > 0) {
                double corr = -nh * 0.005;
                dxi_total += corr;
                components += fmt::format("S-H:{:+.3f} ", corr);
            }
            if (nn > 2) {
                double corr = nn * 0.005;
                dxi_total += corr;
                components += fmt::format("S-nn:{:+.3f} ", corr);
            }
        }

        // Halogens (Group 7: Cl=17, Br=35, I=53, At=85): Polyvalent corrections (lines 396-402)
        int group_i = GFNFFParameters::periodic_group[ati - 1];
        if (ati > 9 && group_i == 7 && nn > 1) {
            if (nm == 0) {
                // Not bonded to metal: -0.021 per neighbor
                double corr = -nn * 0.021;
                dxi_total += corr;
                components += fmt::format("X-poly:{:+.3f} ", corr);
                env_desc = "polyval";
            } else {
                // Bonded to metal: +0.05 per neighbor
                double corr = nn * 0.05;
                dxi_total += corr;
                components += fmt::format("X-TM:{:+.3f} ", corr);
                env_desc = "TM-ligand";
            }
        }

        dxi(i) = dxi_total;

        // Debug output per atom (Claude Generated Dec 29, 2025 - Fixed debug visibility)
        if (m_verbosity >= 3) {
            if (components.empty()) components = "none";
            std::string hyb_str = (hyb[i] == 1) ? "sp" : (hyb[i] == 2) ? "sp2" : "sp3";
            std::string pi_str = is_pi_atom[i] ? "Y" : "N";
            CurcumaLogger::info(fmt::format("  {:2d} | {:2d} | {:3.1f} | {:3s} | {:2s} | {:+9.5f} | {}",
                                    i, ati, cn(i), hyb_str, pi_str, dxi_total, components));
        }
    }

    if (m_verbosity >= 3) {
        CurcumaLogger::info("========================================");
    }

    return dxi;
}

Vector EEQSolver::calculateDgam(
    const std::vector<int>& atoms,
    const Vector& charges,
    const std::vector<int>& hybridization,
    const std::vector<bool>& is_pi_atom,
    const std::vector<bool>& is_amide,
    const std::optional<TopologyInput>& topology)
{
    const int natoms = atoms.size();
    Vector dgam = Vector::Zero(natoms);

    // Claude Generated (March 2026): Replicate Fortran piadr bug for N dgam
    // Fortran gfnff_ini.f90:708 uses piadr(i) instead of piadr2(i):
    //   piadr(k) = atom_index_of_kth_pi_atom (pi-index → atom)
    //   piadr2(i) = pi_index_of_atom_i (atom → pi-index)
    // piadr(i)!=0 is true for ALL i <= npiall (1-based), regardless of whether
    // atom i is actually a pi atom. GFN-FF parameters were fit with this behavior.
    // Line 709 passes piadr to amide() (same bug), but line 731 correctly uses piadr2 for amideH().
    int npiall = 0;
    for (int k = 0; k < natoms; ++k) {
        if (!is_pi_atom.empty() && k < static_cast<int>(is_pi_atom.size()) && is_pi_atom[k])
            npiall++;
    }

    for (int i = 0; i < natoms; ++i) {
        int Z = atoms[i];
        double qa = charges(i);

        // Claude Generated (December 2025/January 2026): EXACT XTB ff values
        // Reference: Fortran gfnff_ini.f90:665-690 + refined N factors
        double ff = 0.0;  // Default: do nothing

        if (Z == 1) {
            ff = -0.08;  // H
        } else if (Z == 5) {
            ff = -0.05;  // B
        } else if (Z == 6) {  // C
            ff = -0.27;  // sp3
            if (!hybridization.empty() && i < hybridization.size()) {
                if (hybridization[i] < 3) ff = -0.45;  // sp2 or lower
                if (hybridization[i] < 2) ff = -0.34;  // sp
            }
        } else if (Z == 7) {  // N
            ff = -0.13;  // Base N
            // Fortran piadr bug: piadr(i)!=0 iff i_fortran <= npiall
            // In 0-based C++: i < npiall. -gfnff.dgam_pi_membership true tests the atom's
            // own pi membership instead (piadr2), which makes dgam independent of the order.
            const bool n_is_pi = m_dgam_pi_membership
                ? (i < static_cast<int>(is_pi_atom.size()) && is_pi_atom[i])
                : (i < npiall);
            if (n_is_pi) {
                ff = -0.14;  // "pi-system" N (Fortran piadr compatibility)
            }
            if (!is_amide.empty() && i < is_amide.size() && is_amide[i]) {
                ff = -0.16;  // amide N
            }
        } else if (Z == 8) {  // O
            ff = -0.15;  // sp3
            if (!hybridization.empty() && i < hybridization.size()) {
                if (hybridization[i] < 3) ff = -0.08;  // unsaturated
            }
        } else if (Z == 9) {
            ff = 0.10;   // F
        } else if (Z > 10) {
            ff = -0.02;  // Heavy atoms default

            // Specific heavy atom overrides
            if (Z == 17) ff = -0.02;  // Cl
            if (Z == 35) ff = -0.11;  // Br
            if (Z == 53) ff = -0.07;  // I
        }

        // Claude Generated (Sep 2026): metal + noble-gas corrections are unconditional
        // in the Fortran reference (gfnff_ini.f90:658-660: independent `if`s, not
        // `else if`s, so they overwrite ff for ANY element, not just Z>10). They were
        // nested inside the `else if (Z > 10)` branch above, which made them
        // unreachable for the only two metals with Z<=10 (Li Z=3, Be Z=4 -
        // metal_type[]==1): isolated Li+/Be+/Be2+ silently got dgam=0 instead of
        // qa*(-0.08), a 25-200 kcal/mol self-energy error found via GMTKN55
        // (DIPCS10/G21IP/ALK8 single-ion structures; Na+/Mg2+, Z>10, were unaffected).
        if (Z >= 1 && Z <= 86) {
            int imetal_val = PeriodicTable::getMetalType(Z);
            // gfnff_ini.f90:234-235: Sn/Pb/Bi with CN <= 4 count as non-metals
            if (topology.has_value() && i < static_cast<int>(topology->neighbor_lists.size())
                && static_cast<int>(topology->neighbor_lists[i].size()) <= 4 && periodic_group[Z - 1] > 3)
                imetal_val = 0;
            if (imetal_val == 1) ff = -0.08;   // Main group metals
            if (imetal_val == 2) ff = -0.9;    // Transition metals (XTB comment: "too large")

            int group = periodic_group[Z - 1];
            if (group == 8) ff = 0.0;  // Noble gases
        }

        dgam(i) = qa * ff;
    }

    return dgam;
}

// Claude Generated (March 2026): Public interface for dgam with full N-specific corrections
// Ensures Coulomb energy parameters match EEQ solver parameters
Vector EEQSolver::calculateDgamFull(
    const std::vector<int>& atoms,
    const Vector& topology_charges,
    const std::vector<int>& hybridization,
    const Vector& cn,
    const std::optional<TopologyInput>& topology)
{
    auto is_pi = detectPiSystem(atoms, hybridization, topology);
    auto is_amide = detectAmideNitrogens(atoms, hybridization, is_pi, topology, cn, m_dgam_pi_membership);
    return calculateDgam(atoms, topology_charges, hybridization, is_pi, is_amide, topology);
}

// Claude Generated (March 2026): Public interface for dxi with full environment corrections
// Ensures Coulomb energy dxi matches EEQ solver dxi exactly
Vector EEQSolver::calculateDxiFull(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    const Vector& cn,
    const std::optional<TopologyInput>& topology)
{
    return calculateDxi(atoms, geometry_bohr, cn, topology);
}

// Claude Generated (March 2026): Public wrapper for amide hydrogen detection
std::vector<bool> EEQSolver::detectAmideHydrogensFull(
    const std::vector<int>& atoms,
    const std::vector<int>& hybridization,
    const Vector& cn,
    const std::optional<TopologyInput>& topology) const
{
    auto is_pi = detectPiSystem(atoms, hybridization, topology);
    // exact_pi_membership=true: matches amideH()'s own internal amide() call in Fortran
    // (piadr2, not piadr) - see detectAmideNitrogens()'s doc comment.
    auto is_amide = detectAmideNitrogens(atoms, hybridization, is_pi, topology, cn, /*exact_pi_membership=*/true);
    return detectAmideHydrogens(atoms, hybridization, is_amide, topology);
}

// ===== Parameter Lookup =====
// NOTE: calculateDalpha() removed - alpha now calculated with charge-dependent formula (alpha_base + ff*qa)²

EEQSolver::EEQParameters EEQSolver::getParameters(int Z, double cn) const
{
    EEQParameters params;

    if (Z >= 1 && Z <= 86) {
        int idx = Z - 1;
        params.chi = m_tables->chi_eeq[idx];   // runtime tables (Sep 2026, rev-gfnff)
        params.gam = m_tables->gam_eeq[idx];
        params.alp = m_tables->alpha_eeq[idx] * m_tables->alpha_eeq[idx];  // CRITICAL: Must be SQUARED!
        params.cnf = m_tables->cnf_eeq[idx];
    } else {
        CurcumaLogger::warn(fmt::format("EEQSolver: No parameters for Z={}, using defaults", Z));
        params.chi = 1.0;
        params.gam = 0.0;
        params.alp = 1.0;
        params.cnf = 0.0;
    }

    return params;
}

// ===== Helper Functions =====

Vector EEQSolver::calculateCoordinationNumbers(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr) const
{
    // Delegate to shared CNCalculator utility
    // Claude Generated - December 21, 2025 (consolidated duplicate CN calculation)
    std::vector<double> cn_double = CNCalculator::calculateGFNFFCN(atoms, geometry_bohr);

    // Convert std::vector<double> to Eigen::Vector for API compatibility
    Vector cn = Vector::Map(cn_double.data(), cn_double.size());

    return cn;
}

std::vector<int> EEQSolver::detectHybridization(
    const std::vector<int>& atoms,
    const Matrix& geometry_bohr,
    const Vector& cn,
    const std::optional<TopologyInput>& topology) const
{
    const int natoms = atoms.size();
    std::vector<int> hybridization(natoms, 3);  // Default: sp3

    for (int i = 0; i < natoms; ++i) {
        // Use element-specific XTB rules with geometry and optional topology
        hybridization[i] = detectElementSpecificHybridization(
            atoms[i], cn(i), atoms, topology, i, &geometry_bohr, nullptr
        );
    }

    return hybridization;
}

std::vector<bool> EEQSolver::detectPiSystem(
    const std::vector<int>& atoms,
    const std::vector<int>& hybridization,
    const std::optional<TopologyInput>& topology) const
{
    const int natoms = atoms.size();
    std::vector<bool> is_pi_atom(natoms, false);

    // Prefer the force field's own pi-candidate list when the caller supplies it. That
    // array is the verbatim port of gfnff_ini.f90:312-336; the inference below predates it
    // and differs in three ways that matter — it has no NR3-X and no SO3 veto, its pi
    // element set is missing B and Cl, and its picon branch covers only N/O/F and only for
    // hyb == 3. Claude Generated (Sep 2026, GMTKN55 BHROT27/methylamine): a nitrogen with
    // four neighbours is vetoed by the reference but counted here, which pushes npiall from
    // 1 to 2 and flips the dgam nitrogen branch from ff = -0.13 to -0.14 through the
    // replicated piadr index-cutoff bug — 0.15 kcal/mol in the Coulomb term of a 7-atom
    // molecule, and the same wherever an amine sits next to an sp/sp2 centre.
    if (topology.has_value() && static_cast<int>(topology->is_pi.size()) == natoms) {
        for (int i = 0; i < natoms; ++i) is_pi_atom[i] = (topology->is_pi[i] != 0);
        return is_pi_atom;
    }

    auto is_pi_element = [](int Z) {
        return (Z == 6 || Z == 7 || Z == 8 || Z == 9 || Z == 16);  // C, N, O, F, S
    };

    for (int i = 0; i < natoms; ++i) {
        if (i >= static_cast<int>(hybridization.size())) continue;

        if ((hybridization[i] == 1 || hybridization[i] == 2) && is_pi_element(atoms[i])) {
            is_pi_atom[i] = true;
        }
        // Special case: N,O,F (sp3) bonded to sp2/sp1 atom (picon in XTB)
        if (hybridization[i] == 3 && (atoms[i] == 7 || atoms[i] == 8 || atoms[i] == 9)) {
            if (topology.has_value()) {
                for (int j : topology->neighbor_lists[i]) {
                    if (j < static_cast<int>(hybridization.size())) {
                        if (hybridization[j] == 1 || hybridization[j] == 2) {
                            is_pi_atom[i] = true;
                            break;
                        }
                    }
                }
            }
        }
    }
    return is_pi_atom;
}

std::vector<bool> EEQSolver::detectAmideNitrogens(
    const std::vector<int>& atoms,
    const std::vector<int>& hybridization,
    const std::vector<bool>& is_pi_atom,
    const std::optional<TopologyInput>& topology,
    const Vector& cn,
    bool exact_pi_membership) const
{
    const int natoms = atoms.size();
    std::vector<bool> is_amide(natoms, false);

    if (!topology.has_value()) return is_amide;

    // Claude Generated (March 2026): Replicate Fortran piadr bug in amide() detection
    // Fortran amide() (gfnff_ini2.f90:1553) receives piadr (NOT piadr2) as the pi array.
    // piadr(i)!=0 is equivalent to i_fortran <= npiall, i.e. i_cpp < npiall.
    // This means the "pi check" in amide() tests atom INDEX, not actual pi membership.
    //
    // Claude Generated (Sep 2026, S30L-CI system 17): Fortran actually calls amide() with
    // TWO different pi arrays depending on the caller, and they disagree whenever a
    // molecule's pi atoms are not exactly atoms 1..npiall by original numbering (true for
    // any molecule where a non-pi atom - e.g. an sp3 CH2 - is interleaved with pi atoms,
    // as in a simple cyclic bis-amide):
    //   - gfnff_ini.f90:651 (the ff=-0.16 dgam branch) passes `piadr`  -> the buggy
    //     index-cutoff behaviour above. GFN-FF's parameters were fit against this
    //     quirk, so it must be preserved exactly for that caller.
    //   - gfnff_ini2.f90:1499's amideH(), called from gfnff_ini.f90:673 for the
    //     "chieeq(H) -= 0.02" Phase-2 chi correction, passes `piadr2` instead - the
    //     CORRECT atom-indexed pi-membership array (piadr2(i)!=0 iff atom i truly is a
    //     pi atom). That call must use real pi membership, not the index cutoff.
    // Both call this same nc/no counting logic, so `exact_pi_membership` switches between
    // them: false (default) reproduces the piadr bug for the dgam ff branch; true gives
    // the piadr2-correct answer for the amideH()-derived hydrogen chi correction.
    int npiall = 0;
    for (int k = 0; k < natoms; ++k) {
        if (is_pi_atom[k]) npiall++;
    }

    auto is_pi = [&](int idx) {
        return exact_pi_membership ? is_pi_atom[idx] : (idx < npiall);
    };

    for (int i = 0; i < natoms; ++i) {
        // FIX (Mar 7, 2026): Match Fortran amide() from gfnff_ini2.f90:1553-1580
        // Updated (Mar 19, 2026): Use Fortran-compatible piadr index check
        // Fortran: if (pi(a) .eq. 0 ...) → piadr(a)==0 → a > npiall → 0-based: i >= npiall
        if (atoms[i] != 7 || !is_pi(i)) continue;
        if (i < static_cast<int>(hybridization.size()) && hybridization[i] != 3) continue;

        // Count pi-C neighbors (Fortran: nc)
        // Fortran: at(j)==6 .and. pi(j).ne.0 → piadr(j)!=0 → j < npiall
        int nc = 0;
        int ic = -1;  // The single pi-C neighbor (if nc==1)
        for (int neighbor : topology->neighbor_lists[i]) {
            if (atoms[neighbor] == 6 && is_pi(neighbor)) {
                nc++;
                ic = neighbor;
            }
        }
        if (nc != 1) continue;  // Must have EXACTLY one pi-C neighbor

        // Check if that pi-C has exactly one terminal pi-O neighbor (Fortran: no==1)
        // Fortran: at(j)==8 .and. pi(j).ne.0 .and. nb(20,j)==1 → piadr(j)!=0 → j < npiall
        int no = 0;
        for (int n2 : topology->neighbor_lists[ic]) {
            if (atoms[n2] == 8 && is_pi(n2) &&
                static_cast<int>(topology->neighbor_lists[n2].size()) == 1) {
                no++;
            }
        }
        if (no == 1) is_amide[i] = true;
    }
    return is_amide;
}

std::vector<bool> EEQSolver::detectAmideHydrogens(
    const std::vector<int>& atoms,
    const std::vector<int>& hybridization,
    const std::vector<bool>& is_amide,
    const std::optional<TopologyInput>& topology) const
{
    const int natoms = atoms.size();
    std::vector<bool> is_amide_h(natoms, false);

    if (!topology.has_value()) return is_amide_h;

    for (int i = 0; i < natoms; ++i) {
        if (atoms[i] == 1) { // Hydrogen
            for (int neighbor : topology->neighbor_lists[i]) {
                if (atoms[neighbor] == 7 && is_amide[neighbor]) { // Amide Nitrogen
                    // Requirement: Amide Nitrogen must have exactly ONE sp3 Carbon neighbor
                    int sp3_c_count = 0;
                    for (int n2 : topology->neighbor_lists[neighbor]) {
                        if (atoms[n2] == 6 && hybridization[n2] == 3) {
                            sp3_c_count++;
                        }
                    }
                    if (sp3_c_count == 1) {
                        is_amide_h[i] = true;
                    }
                    break;
                }
            }
        }
    }
    return is_amide_h;
}


// =====================================================================================================
// Periodic EEQ with the Ewald matrix (WP-PERIODIC-NONBONDED B3, Claude Generated Nov 2026)
// =====================================================================================================
//
// Energy minimised by the Phase-2 charges (gfnff_engrad.F90 goed_gfnff, with the pair sum over all images):
//
//   E(q) = sum_i [ -chi_i(CN) q_i + 1/2 (gam_i + sqrt(2/pi)/sqrt(alp_i)) q_i^2 ] + E_pair(q),
//   E_pair(q) = 1/2 sum'_{(i,j,n)} q_i q_j erf(g_ij |r_ij + n|)/|r_ij + n| = 1/2 q^T A_ew q      (ewald.h, B2)
//
// so the EEQ system is (A_ew + D) q + C^T lambda = chi, C q = q_frag, with D the local diagonal above and A_ew the
// Gaussian-charge Ewald matrix (real space erfc(a r)/r - erfc(g_ij r)/r, reciprocal sum, -2a/sqrt(pi) delta_ij,
// -pi/(a^2 V), (pi/V)(alp_i + alp_j)). The background terms of a charged cell are part of A_ew as a quadratic
// form, 1/2 q^T [(pi/V)(alp_i + alp_j)] q = (pi Q/V) sum_i q_i alp_i: with Q fixed by the constraints the
// linear form "chi_i -> chi_i - pi Q alp_i/V" gives the same charges (the two differ by (pi/V)(sum_j q_j alp_j)
// times the all-ones vector, which the Lagrange multipliers absorb), and the symmetric form is what
// EwaldSum::matrix() / potentials() already compute. Because q minimises the same E(q) the workspace evaluates
// (FFWorkspace::calcCoulombEwald with the same EwaldSum parameters), dE/dr = dE/dr|_q (Hellmann-Feynman):
// the fixed-charge Ewald gradient of B2 plus the chi(CN) chain rule (TERM 1b) is the full gradient, no dq/dr.
//
// Matrix-free product: A x = EwaldSum potentials of the "charges" x (real-space pairs and k vectors split
// linearly over the pool, reduced in order, so the result is reproducible at a fixed thread count) plus D x.
namespace {

std::pair<int, int> periodicRange(int total, int t, int T)
{
    return { static_cast<int>(static_cast<long long>(total) * t / T), static_cast<int>(static_cast<long long>(total) * (t + 1) / T) };
}

/// A2/S3b (Nov 2026, Claude Generated): a device operator call failed; the periodic pcg restarts on the CPU path.
struct EwaldDeviceFailure : std::runtime_error {
    explicit EwaldDeviceFailure(const std::string& m) : std::runtime_error(m) {}
};

struct PeriodicEEQOperator {
    // P1 (Nov 2026): the geometry data (pair list, kernel K_ij per pair, phase table) live in an
    // EwaldGeometryCache built once per geometry and shared with the workspace Coulomb; apply() is a gather over
    // the stored kernel plus the reciprocal pass, no transcendental function per iteration.
    const curcuma::ewald::EwaldSum& ew;
    const curcuma::ewald::EwaldGeometryCache& cache;
    const Vector& alp;                            ///< alpeeq_i (Bohr^2)
    Vector diag_local;                            ///< gam_i + sqrt(2/pi)/sqrt(alp_i)
    CxxThreadPool* pool;
    int T;
    int N;
    mutable std::vector<double> t_real, t_recip;  // P1 profile, per worker CPU time
    mutable double apply_wall = 0.0;
    mutable int applies = 0;

    /// A2/S3b (Nov 2026): when set, the real-space and reciprocal potentials come from the device (prepared by the
    /// caller for this geometry); self, background and diag_local stay here. nullptr = the CPU gathers below.
    curcuma::ewald::EwaldDeviceOps* dev = nullptr;

    PeriodicEEQOperator(const curcuma::ewald::EwaldSum& e, const curcuma::ewald::EwaldGeometryCache& c, const Vector& alp_in,
        const Vector& diag_in, CxxThreadPool* p, int threads, curcuma::ewald::EwaldDeviceOps* device = nullptr)
        : ew(e), cache(c), alp(alp_in), diag_local(diag_in), pool(p), N(static_cast<int>(alp_in.size())), dev(device)
    {
        T = (p && threads > 1) ? threads : 1;
        t_real.assign(T, 0.0);
        t_recip.assign(T, 0.0);
    }

    /// A x, with A = Ewald matrix of the Gaussian charges + diag_local
    Vector apply(const Vector& x) const
    {
        if (dev) {
            const auto tw = std::chrono::steady_clock::now();
            Eigen::VectorXd y(N);
            if (!dev->potentials(x, y))
                throw EwaldDeviceFailure(dev->lastError());
            curcuma::ewald::EwaldResult tail;
            tail.potentials = Vector::Zero(N);
            ew.selfAndBackground(x, &alp, true, tail);
            Vector out = y;
            out += tail.potentials;
            out += diag_local.cwiseProduct(x);
            apply_wall += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tw).count();
            ++applies;
            return out;
        }
        std::vector<curcuma::ewald::EwaldResult> acc(T);
        const auto tw = std::chrono::steady_clock::now();
        auto worker = [&](int t) {
            acc[t].potentials = Vector::Zero(N);
            const auto t0 = std::chrono::steady_clock::now();
            const auto [b, e] = periodicRange(static_cast<int>(cache.pairs.size()), t, T);
            ew.realSpaceRangeCached(cache, x, b, e, false, true, acc[t]);
            const auto t1 = std::chrono::steady_clock::now();
            const auto [kb, ke] = periodicRange(ew.numberOfKVectors(), t, T);
            ew.reciprocalRange(cache.table, x, kb, ke, false, true, acc[t]);
            const auto t2 = std::chrono::steady_clock::now();
            t_real[t] += std::chrono::duration<double, std::milli>(t1 - t0).count();
            t_recip[t] += std::chrono::duration<double, std::milli>(t2 - t1).count();
        };
        if (T > 1) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t)
                futures.push_back(pool->enqueue(worker, t));
            worker(0);
            for (auto& f : futures)
                f.get();
        } else {
            worker(0);
        }
        Vector y = acc[0].potentials;
        for (int t = 1; t < T; ++t)
            y += acc[t].potentials;
        curcuma::ewald::EwaldResult tail;
        tail.potentials = Vector::Zero(N);
        ew.selfAndBackground(x, &alp, true, tail);
        y += tail.potentials;
        y += diag_local.cwiseProduct(x);
        apply_wall += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tw).count();
        ++applies;
        return y;
    }

    Vector diagonal() const { return ew.diagonal(N, &alp) + diag_local; }
};

/*! \brief Block preconditioner of the periodic EEQ (P1, Claude Generated Nov 2026)
 *
 * M = block diagonal, one block per fragment (fragments above `max_block` atoms are cut into consecutive chunks of
 * their atom list). Block entries are the non-periodic Gaussian EEQ matrix of the block's atoms at minimum-image
 * distance, M_ij = erf(r/sqrt(alp_i + alp_j))/r, M_ii = gam_i + sqrt(2/pi)/sqrt(alp_i). Why this approximates the
 * Ewald matrix: A_ew,ij = sum_n erf(g|r_ij+n|)/|r_ij+n| (regularised) = erf(g r)/r + Phi(r_ij) with Phi the smooth
 * potential of the images and of the background, Phi(r) = Phi(0) + O(r^2/L^2) for r << L, and the diagonal carries
 * the same constant Phi(0). A constant c 1 1^T inside a fragment block vanishes on the constraint space
 * (sum_{i in f} v_i = 0), so for whole-fragment blocks M differs from the corresponding block of A only by
 * O(r^2/L^2) terms. Blocks that are not positive definite (LLT fails) fall back to Jacobi with the exact diagonal.
 * The constraint preconditioner of the CG, z = M^-1 r - M^-1 C^T (C M^-1 C^T)^-1 C M^-1 r, needs u = M^-1 1_f per
 * fragment; since every block lies inside one fragment, C M^-1 C^T is diagonal (s_f = sum_{i in f} u_i).
 * mode "jacobi" gives the B3 preconditioner (exact diagonal of A), bitwise.
 */
struct PeriodicBlockPreconditioner {
    std::vector<int> block_start;   ///< offsets into atoms_of_block, size nblocks + 1
    std::vector<int> atoms_of_block;
    std::vector<int> inv_offset;    ///< offset of each block's inverse in inv
    std::vector<double> inv;        ///< row-major b x b inverses
    Vector u;                       ///< M^-1 1 restricted to each fragment
    std::vector<double> sM;         ///< s_f = sum_{i in f} u_i
    int jacobi_blocks = 0;          ///< blocks that fell back to the diagonal

    PeriodicBlockPreconditioner(const std::string& mode, int max_block, const Matrix& geometry_bohr, const PBCUtils::CellGeometry& cell,
        const Vector& alp, const Vector& diag_local, const Vector& diag_exact, const std::vector<int>& atom_frag, int nfrag)
    {
        const int N = static_cast<int>(alp.size());
        // atoms grouped by fragment in index order, then cut into chunks
        std::vector<std::vector<int>> frag_atoms(nfrag);
        std::vector<int> lone;  // atoms without a fragment: own 1x1 block
        for (int i = 0; i < N; ++i) {
            if (atom_frag[i] >= 0)
                frag_atoms[atom_frag[i]].push_back(i);
            else
                lone.push_back(i);
        }
        const int B = (mode == "jacobi") ? 1 : std::max(1, max_block);
        block_start.push_back(0);
        auto addBlock = [&](const std::vector<int>& list, size_t b, size_t e) {
            for (size_t k = b; k < e; ++k)
                atoms_of_block.push_back(list[k]);
            block_start.push_back(static_cast<int>(atoms_of_block.size()));
        };
        for (const auto& list : frag_atoms) {
            // equal chunks of at most B atoms
            const size_t n = list.size();
            if (n == 0)
                continue;
            const size_t nchunks = (n + B - 1) / B;
            for (size_t c = 0; c < nchunks; ++c)
                addBlock(list, n * c / nchunks, n * (c + 1) / nchunks);
        }
        for (int i : lone)
            addBlock(std::vector<int>{ i }, 0, 1);

        const int nb = static_cast<int>(block_start.size()) - 1;
        inv_offset.resize(nb);
        size_t total = 0;
        for (int b = 0; b < nb; ++b) {
            inv_offset[b] = static_cast<int>(total);
            const size_t m = block_start[b + 1] - block_start[b];
            total += m * m;
        }
        inv.assign(total, 0.0);
        // Dec 2026 (triclinic stage 2): generic lambda = template on the cell shape; the false instantiation is the
        // Nov 2026 loop (a run-time branch inside such loops moved last bits in stage 1)
        auto fillBlocks = [&](auto skew_tag) {
        constexpr bool SKEW = decltype(skew_tag)::value;
        for (int b = 0; b < nb; ++b) {
            const int m = block_start[b + 1] - block_start[b];
            const int* at = &atoms_of_block[block_start[b]];
            double* Binv = &inv[inv_offset[b]];
            if (m == 1) {
                Binv[0] = 1.0 / diag_exact(at[0]);
                continue;
            }
            Eigen::MatrixXd Mb(m, m);
            for (int a = 0; a < m; ++a) {
                Mb(a, a) = diag_local(at[a]);
                for (int c = 0; c < a; ++c) {
                    const int i = at[a], j = at[c];
                    double dx = geometry_bohr(j, 0) - geometry_bohr(i, 0), dy = geometry_bohr(j, 1) - geometry_bohr(i, 1),
                           dz = geometry_bohr(j, 2) - geometry_bohr(i, 2);
                    if constexpr (SKEW)
                        PBCUtils::minimumImageGeneral(cell, dx, dy, dz);
                    else
                        PBCUtils::applyMinimumImageOrtho(cell.oc, dx, dy, dz);
                    const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                    Mb(a, c) = Mb(c, a) = std::erf(r / std::sqrt(alp(i) + alp(j))) / r;
                }
            }
            Eigen::LLT<Eigen::MatrixXd> llt(Mb);
            if (llt.info() != Eigen::Success) {
                ++jacobi_blocks;
                for (int a = 0; a < m; ++a)
                    for (int c = 0; c < m; ++c)
                        Binv[a * m + c] = (a == c) ? 1.0 / diag_exact(at[a]) : 0.0;
                continue;
            }
            const Eigen::MatrixXd Mi = llt.solve(Eigen::MatrixXd::Identity(m, m));
            for (int a = 0; a < m; ++a)
                for (int c = 0; c < m; ++c)
                    Binv[a * m + c] = 0.5 * (Mi(a, c) + Mi(c, a));
        }
        };
        if (cell.ortho)
            fillBlocks(std::false_type{});
        else
            fillBlocks(std::true_type{});
        u = applyInverse(Vector::Ones(N));
        sM.assign(nfrag, 0.0);
        for (int i = 0; i < N; ++i)
            if (atom_frag[i] >= 0)
                sM[atom_frag[i]] += u(i);
    }

    /// M^-1 r (block by block)
    Vector applyInverse(const Vector& r) const
    {
        Vector z(r.size());
        const int nb = static_cast<int>(block_start.size()) - 1;
        for (int b = 0; b < nb; ++b) {
            const int m = block_start[b + 1] - block_start[b];
            const int* at = &atoms_of_block[block_start[b]];
            const double* Binv = &inv[inv_offset[b]];
            for (int a = 0; a < m; ++a) {
                double v = 0.0;
                for (int c = 0; c < m; ++c)
                    v += Binv[a * m + c] * r(at[c]);
                z(at[a]) = v;
            }
        }
        return z;
    }
};

} // namespace

void EEQSolver::setPeriodicEwald(const PBCUtils::CellGeometry& cell, const curcuma::ewald::EwaldParameters& p, int dense_max_atoms)
{
    m_ewald = std::make_unique<curcuma::ewald::EwaldSum>(cell, p);  // throws for r_cut > L_min/2 (w_min/2)
    m_ewald_cell = cell;
    m_ewald_dense_max = dense_max_atoms;
    m_periodic_last_q.resize(0);
    m_periodic_q_hist.clear();
    if (m_ewald_cache)
        m_ewald_cache->valid = false;  // P1: new parameters, new kernel values
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2)
void EEQSolver::updatePeriodicCell(const PBCUtils::CellGeometry& cell)
{
    if (!m_ewald)
        throw std::runtime_error("EEQSolver::updatePeriodicCell: no periodic Ewald matrix set (setPeriodicEwald)");
    m_ewald = std::make_unique<curcuma::ewald::EwaldSum>(cell, m_ewald->parameters());  // throws for r_cut > L_min/2
    m_ewald_cell = cell;
    if (m_ewald_cache)
        m_ewald_cache->valid = false;  // P1: the pair list, kernel and phase table belong to the old lattice
}

Vector EEQSolver::calculateFinalChargesPeriodic(const std::vector<int>& atoms, const Matrix& geometry_bohr, int total_charge,
    const Vector& topology_charges, const Vector& cn, const std::optional<TopologyInput>& topology,
    const Vector& chi_corrected, const Vector& gam_corrected, const Vector& alpha_corrected,
    const std::vector<bool>& is_amide_h, CxxThreadPool* pool, int num_threads)
{
    const int natoms = static_cast<int>(atoms.size());
    const double TSQRT2PI = 0.797884560802866;  // sqrt(2/pi)
    const int nfrag = topology.has_value() ? topology->nfrag : 1;
    const auto t_start = std::chrono::high_resolution_clock::now();

    // Right-hand side (as the non-periodic path): x_i = chieeq_i + cnf_i sqrt(CN_i), amide H shift -0.02
    Vector rhs(natoms);
    for (int i = 0; i < natoms; ++i) {
        const EEQParameters params_i = getParameters(atoms[i], cn(i));
        double chi = chi_corrected(i);
        if (atoms[i] == 1 && is_amide_h[i])
            chi -= 0.02;
        rhs(i) = chi + params_i.cnf * std::sqrt(cn(i));
    }
    // Fragment membership and target charges (as the non-periodic path)
    std::vector<int> atom_frag(natoms, -1);
    std::vector<double> nfrag_atoms(nfrag, 0.0), qfrag(nfrag, 0.0);
    for (int j = 0; j < natoms; ++j) {
        int f = -1;
        if (topology.has_value() && j < static_cast<int>(topology->fraglist.size()))
            f = topology->fraglist[j] - 1;
        else if (nfrag > 0)
            f = 0;
        if (f < 0 || f >= nfrag) f = -1;
        atom_frag[j] = f;
        if (f >= 0) nfrag_atoms[f] += 1.0;
    }
    for (int f = 0; f < nfrag; ++f)
        qfrag[f] = (topology.has_value() && f < static_cast<int>(topology->qfrag.size())) ? topology->qfrag[f]
                                                                                         : (f == 0 ? static_cast<double>(total_charge) : 0.0);
    Vector diag_local(natoms);
    for (int i = 0; i < natoms; ++i)
        diag_local(i) = gam_corrected(i) + TSQRT2PI / std::sqrt(alpha_corrected(i));

    // Which path: dense direct solve (cholesky, lu, ldlt; auto below dense_max) or matrix-free CG (pcg; auto above).
    EEQSolveMethod method = m_solve_method;
    if (method == EEQSolveMethod::Auto)
        method = (natoms <= m_ewald_dense_max) ? EEQSolveMethod::SchurCholesky : EEQSolveMethod::PCG;
    if (method == EEQSolveMethod::ProjectedPCG) {
        if (!m_periodic_ppcg_warned && CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::warn("EEQ solver ppcg (local-inverse preconditioner) has no periodic Ewald matrix; using the matrix-free pcg instead");
        m_periodic_ppcg_warned = true;
        method = EEQSolveMethod::PCG;
    }
    if (method == EEQSolveMethod::Batched)
        throw std::runtime_error("EEQ solver 'batched' drops the inter-fragment Coulomb and is not available with a periodic cell; use auto, cholesky, lu, ldlt or pcg");
    for (int f = 0; f < nfrag; ++f)
        if (nfrag_atoms[f] == 0.0 && method == EEQSolveMethod::PCG)
            throw std::runtime_error(fmt::format("EEQ periodic pcg: fragment {} has no atoms", f + 1));

    const int T = (pool && num_threads > 1) ? num_threads : 1;
    Vector new_charges;
    m_periodic_iters = 0;

    if (method == EEQSolveMethod::PCG) {
        // ---- matrix-free projected conjugate gradient on the constraint null space ----
        m_periodic_path = "matrix-free pcg";
        // A2/S3b (Nov 2026): with a device back end (CUDA hybrid) the pair list, kernel and phase table live on the
        // device and every operator call runs there; the CG itself (start vector, preconditioner, projection, scalars,
        // stopping rule) is this code in both cases. A device failure restarts the solve on the CPU path, counted.
        // Dec 2026 (lgfnff, experimental): without a device back end, CURCUMA_GFNFF_PME=1 puts the mesh sum behind the same interface
        curcuma::ewald::EwaldDeviceOps* const ewald_ops = m_ewald_device ? m_ewald_device
            : static_cast<curcuma::ewald::EwaldDeviceOps*>(pmeHost(T));
        bool use_device = ewald_ops != nullptr;
        double setup_ms = 0.0;
        const auto t_setup = std::chrono::steady_clock::now();
        if (use_device && !ewald_ops->prepare(*m_ewald, geometry_bohr, alpha_corrected)) {
            curcuma::reportGpuFallback("gfnff_periodic_ewald_device", "EEQ operator set-up: " + ewald_ops->lastError());
            use_device = false;
        }
        auto buildHostCache = [&]() {
            // P1 (Nov 2026): geometry data once per geometry, shared with the workspace Coulomb of the same step
            if (!m_ewald_cache)
                m_ewald_cache = std::make_shared<curcuma::ewald::EwaldGeometryCache>();
            auto run = [pool](int nt, const std::function<void(int)>& f) {
                std::vector<std::future<void>> futures;
                futures.reserve(nt - 1);
                for (int t = 1; t < nt; ++t)
                    futures.push_back(pool->enqueue([&f, t]() { f(t); }));
                f(0);
                for (auto& fu : futures)
                    fu.get();
            };
            const Eigen::MatrixXd pos = geometry_bohr;
            m_ewald->buildGeometryCache(pos, &alpha_corrected, *m_ewald_cache, m_ewald_kernel_cap, T,
                T > 1 ? curcuma::ewald::EwaldParallelFor(run) : curcuma::ewald::EwaldParallelFor());
        };
        if (!use_device)
            buildHostCache();
        setup_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_setup).count();
        static const curcuma::ewald::EwaldGeometryCache empty_cache;
        const auto t_pc = std::chrono::steady_clock::now();
        const Vector diag_exact = m_ewald->diagonal(natoms, &alpha_corrected) + diag_local;
        const PeriodicBlockPreconditioner pc(m_ewald_precond, m_ewald_precond_block, geometry_bohr, m_ewald_cell,
            alpha_corrected, diag_local, diag_exact, atom_frag, nfrag);
        double precond_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_pc).count();
        // P v = v - sum_f (1_f . v / n_f) 1_f: orthogonal projection onto {C v = 0}
        auto project = [&](Vector& v) {
            std::vector<double> s(nfrag, 0.0);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) s[atom_frag[i]] += v(i);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) v(i) -= s[atom_frag[i]] / nfrag_atoms[atom_frag[i]];
        };
        // Constraint preconditioner z = M^-1 r - M^-1 C^T (C M^-1 C^T)^-1 C M^-1 r (C z = 0 exactly);
        // M block diagonal inside fragments (PeriodicBlockPreconditioner), u = M^-1 1
        auto precondition = [&](const Vector& r) {
            const auto tp = std::chrono::steady_clock::now();
            Vector z = pc.applyInverse(r);
            std::vector<double> s(nfrag, 0.0);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) s[atom_frag[i]] += z(i);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) z(i) -= pc.u(i) * s[atom_frag[i]] / pc.sM[atom_frag[i]];
            precond_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tp).count();
            return z;
        };
        // Start vector: the previous charges when they belong to this system (P1: or their extrapolation over the
        // last steps, eeq_extrapolation aspc | gauss, weights summing to 1), else uniform per fragment; in every
        // case the constraints are enforced exactly before the iteration starts.
        Vector q0 = (m_periodic_last_q.size() == natoms) ? m_periodic_last_q : Vector::Zero(natoms);
        if (m_ewald_extrapolation != "none" && static_cast<int>(m_periodic_q_hist.size()) >= 2) {
            const Eigen::VectorXd w = curcuma::extrapolation::weights(m_ewald_extrapolation, m_ewald_extrap_order,
                static_cast<int>(m_periodic_q_hist.size()));
            if (w.size() >= 2) {
                Vector qe = Vector::Zero(natoms);
                for (int j = 0; j < w.size(); ++j)
                    qe += w(j) * m_periodic_q_hist[j];
                if (qe.allFinite())
                    q0 = qe;
            }
        }
        {
            std::vector<double> s(nfrag, 0.0);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) s[atom_frag[i]] += q0(i);
            for (int i = 0; i < natoms; ++i)
                if (atom_frag[i] >= 0) q0(i) += (qfrag[atom_frag[i]] - s[atom_frag[i]]) / nfrag_atoms[atom_frag[i]];
        }
        const double tol = m_ewald_tol * (rhs.norm() + 1.0);  // P1: own tolerance (eeq_ewald_tol)
        bool converged = false, breakdown = false;
        int it = 0;
        Vector q, r;
        std::unique_ptr<PeriodicEEQOperator> op_ptr;
        for (int attempt = 0; attempt < 2; ++attempt) {
            op_ptr = std::make_unique<PeriodicEEQOperator>(*m_ewald, use_device ? empty_cache : *m_ewald_cache,
                alpha_corrected, diag_local, pool, T, use_device ? ewald_ops : nullptr);
            const PeriodicEEQOperator& op = *op_ptr;
            try {
                q = q0;
                r = rhs - op.apply(q);
                project(r);
                Vector z = precondition(r);
                Vector p = z;
                double rz = r.dot(z);
                converged = breakdown = false;
                it = 0;
                for (; it < m_ppcg_max_iter; ++it) {
                    if (r.norm() <= tol) { converged = true; break; }
                    Vector Ap = op.apply(p);
                    const double pAp = p.dot(Ap);
                    if (!(pAp > 0.0)) { breakdown = true; break; }
                    const double a = rz / pAp;
                    q += a * p;
                    r -= a * Ap;
                    project(r);
                    z = precondition(r);
                    const double rz_new = r.dot(z);
                    if (!(rz_new > 0.0) && r.norm() > tol) { breakdown = true; break; }
                    p = z + (rz_new / rz) * p;
                    rz = rz_new;
                }
                break;
            } catch (const EwaldDeviceFailure& e) {
                if (!use_device)
                    throw;
                curcuma::reportGpuFallback("gfnff_periodic_ewald_device", std::string("EEQ operator call: ") + e.what());
                use_device = false;
                const auto t_re = std::chrono::steady_clock::now();
                buildHostCache();
                setup_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_re).count();
            }
        }
        m_periodic_last_on_device = use_device;
        const PeriodicEEQOperator& op = *op_ptr;
        if (r.norm() <= tol) converged = true;
        m_periodic_iters = it;
        m_periodic_profile = PeriodicSolveProfile();
        m_periodic_profile.setup_ms = setup_ms;
        m_periodic_profile.precond_ms = precond_ms;
        for (double v : op.t_real) m_periodic_profile.real_cpu_ms += v;
        for (double v : op.t_recip) m_periodic_profile.recip_cpu_ms += v;
        m_periodic_profile.apply_wall_ms = op.apply_wall;
        m_periodic_profile.applies = op.applies;
        if (!converged) {
            const std::string why = breakdown ? "breakdown (A not positive definite on the constraint space)" : "no convergence";
            if (natoms <= 4 * m_ewald_dense_max) {
                CurcumaLogger::warn(fmt::format("EEQ periodic pcg: {} after {} iterations (|r| {:.2e}, tol {:.2e}); using the dense cholesky solve for this step",
                    why, it, r.norm(), tol));
                method = EEQSolveMethod::SchurCholesky;
            } else {
                throw std::runtime_error(fmt::format("EEQ periodic pcg: {} after {} iterations (|r| {:.2e}, tol {:.2e})", why, it, r.norm(), tol));
            }
        } else {
            new_charges = q;
            if (CurcumaLogger::get_verbosity() >= 1)
                reportSolverLine(fmt::format("EEQ solver (final charges): pcg{} [{}, periodic Ewald matrix-free, {} iterations], N={}, nfrag={}",
                    m_solve_method == EEQSolveMethod::Auto ? " (auto)" : "", use_device ? "CPU CG, device operator" : "CPU", it, natoms, nfrag));
        }
    }

    if (method != EEQSolveMethod::PCG) {
        // ---- dense Ewald matrix, direct solve through dispatchSolve (cholesky / lu / ldlt) ----
        m_periodic_path = std::string("dense ") + methodName(method);
        ensurePhase2Buffers(natoms, nfrag);
        Matrix& A = m_phase2_A;
        Vector& x = m_phase2_rhs;
        {
            curcuma::ScopedBlasThreads _blas_threads(T);
            A.topLeftCorner(natoms, natoms) = m_ewald->matrix(geometry_bohr, &alpha_corrected);
        }
        A.diagonal().head(natoms) += diag_local;
        if (nfrag > 0) {
            A.bottomRows(nfrag).setZero();
            A.rightCols(nfrag).setZero();
        }
        for (int j = 0; j < natoms; ++j)
            if (atom_frag[j] >= 0) {
                A(natoms + atom_frag[j], j) = 1.0;
                A(j, natoms + atom_frag[j]) = 1.0;
            }
        x.head(natoms) = rhs;
        for (int f = 0; f < nfrag; ++f)
            x(natoms + f) = qfrag[f];
        curcuma::ScopedBlasThreads _blas_threads(T);
        m_method_override = method;
        m_solver_line_suffix = ", periodic Ewald dense";
        m_ppcg_geometry = &geometry_bohr;
        m_ppcg_atom_frag = &atom_frag;
        m_ppcg_pool = pool;
        m_ppcg_threads = T;
        try {
            new_charges = dispatchSolve(A, x, natoms, nfrag, total_charge, pool, num_threads, "final charges");
        } catch (...) {
            m_method_override.reset();
            m_solver_line_suffix.clear();
            m_ppcg_geometry = nullptr;
            m_ppcg_atom_frag = nullptr;
            m_ppcg_pool = nullptr;
            throw;
        }
        m_method_override.reset();
        m_solver_line_suffix.clear();
        m_ppcg_geometry = nullptr;
        m_ppcg_atom_frag = nullptr;
        m_ppcg_pool = nullptr;
    }
    m_periodic_solve_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_start).count();

    if (new_charges.size() != natoms || !new_charges.allFinite()) {
        if (isValidChargeCache(m_last_successful_charges, natoms, total_charge)) {
            CurcumaLogger::warn(fmt::format("EEQ Phase 2 (periodic): solve failed for N={}, using last successful charges as fallback", natoms));
            return m_last_successful_charges;
        }
        CurcumaLogger::warn(fmt::format("EEQ Phase 2 (periodic): solve failed for N={}, no valid prior charges - using Phase 1 topology charges", natoms));
        m_phase2_historically_implausible = true;
        m_phase2_implausible_natoms = natoms;
        return topology_charges;
    }

    // Plausibility (as the non-periodic path): max |q| against Phase 1. The Coulomb-energy ratio test of
    // the non-periodic path needs q^T A q of both charge sets; with the periodic operator that is two more
    // products, done only at verbosity >= 2 where the value is printed.
    const double max_q_p2 = new_charges.cwiseAbs().maxCoeff();
    const double max_q_p1 = topology_charges.cwiseAbs().maxCoeff();
    if (max_q_p2 > std::max(10.0, 5.0 * max_q_p1)) {
        CurcumaLogger::warn(fmt::format("EEQ Phase 2 (periodic): implausible charges (max |q| = {:.2f}, Phase 1 max = {:.2f}), using Phase 1",
            max_q_p2, max_q_p1));
        m_phase2_historically_implausible = true;
        m_phase2_implausible_natoms = natoms;
        return topology_charges;
    }
    if (CurcumaLogger::get_verbosity() >= 2) {
        Vector Aq;
        if (method == EEQSolveMethod::PCG) {
            static const curcuma::ewald::EwaldGeometryCache empty_cache;
            const PeriodicEEQOperator op(*m_ewald, m_periodic_last_on_device ? empty_cache : *m_ewald_cache, alpha_corrected,
                diag_local, pool, T, m_periodic_last_on_device ? (m_ewald_device ? m_ewald_device
                    : static_cast<curcuma::ewald::EwaldDeviceOps*>(pmeHost(T))) : nullptr);
            try {
                Aq = op.apply(new_charges);
            } catch (const EwaldDeviceFailure&) {
                Aq = Vector::Zero(natoms);  // diagnostic print only; the charges are already accepted
            }
        } else {
            Aq = m_phase2_A.topLeftCorner(natoms, natoms) * new_charges;
        }
        CurcumaLogger::info(fmt::format("[EEQ] Phase 2 (periodic, {}): E_EEQ = {:+.10f} Eh, {} ms, max |q| {:.4f}",
            m_periodic_path, 0.5 * new_charges.dot(Aq) - new_charges.dot(rhs), m_periodic_solve_ms, max_q_p2));
    }
    m_phase2_historically_implausible = false;
    m_last_successful_charges = new_charges;
    m_periodic_last_q = new_charges;
    if (m_ewald_extrapolation != "none") {  // P1: history of the warm-start extrapolation
        if (!m_periodic_q_hist.empty() && m_periodic_q_hist.front().size() != natoms)
            m_periodic_q_hist.clear();
        m_periodic_q_hist.push_front(new_charges);
        const int maxlen = (m_ewald_extrapolation == "aspc") ? std::max(m_ewald_extrap_order + 2, 2)
                                                              : std::min(2 * m_ewald_extrap_order + 2, 10);
        while (static_cast<int>(m_periodic_q_hist.size()) > maxlen)
            m_periodic_q_hist.pop_back();
    }
    return new_charges;
}
