/*
 * <Matrix products with AVX-512: FP64, FP32 and bf16>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). C = op(A) op(B) on column-major matrices, optionally the upper triangle of C only.
 *
 * Reason: MKL uses AVX2 on AMD processors. On Zen 5 a core reaches twice the rate with AVX-512, and four times with bf16.
 * bf16 = both factors rounded to 8 significant bits (relative error up to 2^-8 per element), sums in FP32; vdpbf16ps adds two products
 * per lane. Only for quantities that need two digits, such as the rotation angles of xtb_orbital_carry.cpp (solved to 1 %).
 *
 * Layout as in BLIS/GotoBLAS: A in panels of 3 vectors of rows, B in panels of 8 columns, blocks of KC columns of A; a block of
 * MC rows of A stays in the L2 cache. The inner kernel holds 3 vectors x 8 columns of C in 24 registers. bf16: columns k and
 * k + 1 of A next to each other, the same for the rows of B.
 */
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <type_traits>

#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#define CURCUMA_AVX512_KERNEL 1
#define CURCUMA_AVX512 __attribute__((target("avx512f,avx512bw,avx512vl,avx512dq")))
#define CURCUMA_AVX512_BF16 __attribute__((target("avx512f,avx512bw,avx512vl,avx512dq,avx512bf16")))
#endif

namespace curcuma::avx512 {

struct BF16 { std::uint16_t bits; };   ///< element type of the packed factors, input and result are FP32

/// Faster than MKL for this element type on this processor?
template <class K> bool available()
{
#ifdef CURCUMA_AVX512_KERNEL
    static const bool ok = [] {
        const char* e = std::getenv("CURCUMA_AVX512_PRODUCT");   // 0 = always the BLAS
        if (e && *e == '0') return false;
        const bool base = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512dq");
        if constexpr (std::is_same_v<K, BF16>) return base && __builtin_cpu_supports("avx512bf16");
        else return base && __builtin_cpu_is("amd");
    }();
    return ok;
#else
    return false;
#endif
}

#ifdef CURCUMA_AVX512_KERNEL
template <class K> struct Traits { using Real = K; static constexpr int step = 1; };
template <> struct Traits<BF16> { using Real = float; static constexpr int step = 2; };

/// 64-byte aligned, not initialised: a page belongs to the thread that writes it first.
struct Buffer {
    std::unique_ptr<void, void (*)(void*)> p { nullptr, std::free };
    std::size_t size = 0;
    void* get(std::size_t bytes)
    {
        if (bytes > size) { p.reset(std::aligned_alloc(64, (bytes + 63) / 64 * 64)); size = p ? bytes : 0; }
        return p.get();
    }
};

CURCUMA_AVX512_BF16 inline void toBF16(const float* x, BF16* y, int n)
{
    for (int i = 0; i < n; i += 16) {
        const __mmask16 m = static_cast<__mmask16>((1u << std::min(16, n - i)) - 1u);
        _mm256_mask_storeu_epi16(y + i, m, (__m256i)_mm512_cvtneps_pbh(_mm512_maskz_loadu_ps(m, x + i)));
    }
}

/// Packs W rows (fewer at the end: zeros) and kc columns of op(X): element (r, k) to out[W k + r], bf16: out[W k + 2 r + (0|1)] for the pair k, k + 1.
template <class K, int W> CURCUMA_AVX512_BF16 void pack(const typename Traits<K>::Real* X, std::int64_t ld, bool trans, int rows, int kc, K* out)
{
    using Real = typename Traits<K>::Real;
    constexpr int step = Traits<K>::step;
    rows = std::min(rows, W);
    alignas(64) Real t[W * 16];
    for (int k0 = 0; k0 < kc; k0 += 16) {
        const int nk = std::min(16, kc - k0), full = (nk + step - 1) / step * step;
        if (rows < W || nk < full) std::memset(t, 0, sizeof(t));
        if (trans)
            for (int r = 0; r < rows; ++r) { const Real* x = X + k0 + r * ld; for (int k = 0; k < nk; ++k) t[k * W + r] = x[k]; }
        else
            for (int k = 0; k < nk; ++k) std::memcpy(t + k * W, X + (k0 + k) * ld, sizeof(Real) * rows);
        if constexpr (step == 1) std::memcpy(out + static_cast<std::size_t>(k0) * W, t, sizeof(Real) * W * nk);
        else {
            alignas(64) BF16 b[W * 16];
            toBF16(t, b, W * full);
            for (int k = 0; k < full; k += 2) {
                BF16* o = out + static_cast<std::size_t>(k0 + k) * W;
                const BF16 *u = b + k * W, *v = u + W;
                for (int r = 0; r < W; ++r) { o[2 * r] = u[r]; o[2 * r + 1] = v[r]; }
            }
        }
    }
}

/// C += alpha (A panel) (B panel), 3 vectors x 8 columns, kc columns of A (bf16: rounded up to pairs); only rows x cols of it are written.
#define CURCUMA_KERNEL(NAME, TARGET, ELEM, REAL, VEC, LANES, MASK, ZERO, LOOP, LOAD, STORE, FMADD, SET1, MADD) \
    TARGET inline void NAME(int kc, const ELEM* a, const ELEM* b, REAL* c, std::int64_t ldc, int rows, int cols, REAL alpha) \
    { \
        VEC s[8][3]; \
        for (auto& r : s) for (auto& v : r) v = ZERO(); \
        LOOP { \
            _Pragma("GCC unroll 8") for (int j = 0; j < 8; ++j) { MADD } \
        } \
        for (int j = 0; j < cols; ++j) \
            for (int i = 0; i < 3; ++i) { \
                const int left = std::clamp(rows - LANES * i, 0, LANES); \
                const MASK m = static_cast<MASK>((1u << left) - 1u); \
                REAL* p = c + j * ldc + LANES * i; \
                if (m) STORE(p, m, FMADD(s[j][i], SET1(alpha), LOAD(m, p))); \
            } \
    }
CURCUMA_KERNEL(kernel, CURCUMA_AVX512, double, double, __m512d, 8, __mmask8, _mm512_setzero_pd, for (int k = 0; k < kc; ++k, a += 24, b += 8),
    _mm512_maskz_loadu_pd, _mm512_mask_storeu_pd, _mm512_fmadd_pd, _mm512_set1_pd,
    const __m512d x = _mm512_set1_pd(b[j]);
    for (int i = 0; i < 3; ++i) s[j][i] = _mm512_fmadd_pd(_mm512_load_pd(a + 8 * i), x, s[j][i]);)
CURCUMA_KERNEL(kernel, CURCUMA_AVX512, float, float, __m512, 16, __mmask16, _mm512_setzero_ps, for (int k = 0; k < kc; ++k, a += 48, b += 8),
    _mm512_maskz_loadu_ps, _mm512_mask_storeu_ps, _mm512_fmadd_ps, _mm512_set1_ps,
    const __m512 x = _mm512_set1_ps(b[j]);
    for (int i = 0; i < 3; ++i) s[j][i] = _mm512_fmadd_ps(_mm512_load_ps(a + 16 * i), x, s[j][i]);)
CURCUMA_KERNEL(kernel, CURCUMA_AVX512_BF16, BF16, float, __m512, 16, __mmask16, _mm512_setzero_ps, for (int k = 0; k < kc; k += 2, a += 96, b += 16),
    _mm512_maskz_loadu_ps, _mm512_mask_storeu_ps, _mm512_fmadd_ps, _mm512_set1_ps,
    const __m512bh x = (__m512bh)_mm512_set1_epi32(reinterpret_cast<const int*>(b)[j]);
    for (int i = 0; i < 3; ++i) s[j][i] = _mm512_dpbf16_ps(s[j][i], (__m512bh)_mm512_load_si512(a + 32 * i), x);)
#undef CURCUMA_KERNEL
#endif

/// Nonzero part of a factor, multiply() skips the rest: Upper = right of and on the diagonal, Lower = left of and on it.
enum class Shape { Full, Upper, Lower };

/// op(A), m x k, packed once for several products. run(f) calls f(tid, nth) on every thread.
template <class K> class Packed {
public:
#ifdef CURCUMA_AVX512_KERNEL
    using Real = typename Traits<K>::Real;
    static constexpr int NR = 8, MR = 3 * 64 / static_cast<int>(sizeof(Real)), KC = 2048 / static_cast<int>(sizeof(K)) / 2 * (sizeof(K) == 2 ? 1 : 2);
    static constexpr int MC = MR * std::max(1, 384 * 1024 / static_cast<int>(sizeof(K)) / KC / MR);

    template <class Run> bool set(const Real* A, std::int64_t lda, bool trans, int m, int k, Run&& run)
    {
        m_rows = m; m_cols = k;
        const int panels = (m + MR - 1) / MR;
        if (!m_buf.get(sizeof(K) * static_cast<std::size_t>(panels) * MR * width())) return false;
        run([&](int tid, int nth) {
            for (int p = share(panels, tid, nth); p < share(panels, tid + 1, nth); ++p)
                pack<K, MR>(A + (trans ? static_cast<std::int64_t>(p) * MR * lda : static_cast<std::int64_t>(p) * MR), lda, trans, m - p * MR, k, panel(p));
        });
        return true;
    }

    /// C = alpha op(A) op(B), op(B): k x n; add: C += ..; upper: only the elements r <= c (some below as well) are computed, the others are
    /// zero (add: unchanged). shape: op(A) is square and triangular; shapeB: the same for op(B), its other elements must be zero.
    /// tiles (with upper, without add): only the MR x NR tiles with tiles[row / MR + column / NR * rowTiles()] != 0 are computed, the others keep
    /// what was there.
    template <class Run> bool multiply(const Real* B, std::int64_t ldb, bool transB, int n, Real* C, std::int64_t ldc, Run&& run, bool upper = false, Real alpha = Real(1), bool add = false, Shape shape = Shape::Full, Shape shapeB = Shape::Full, const unsigned char* tiles = nullptr)
    {
        const int m = m_rows, k = m_cols, groups = (n + NR - 1) / NR;
        // the columns of a full product cost the same: one part per thread; else small parts, the next one to the thread that is free
        const bool equal = !upper && shapeB == Shape::Full;
        std::atomic<bool> ok { true };
        std::atomic<int> next { 0 };
        run([&](int tid, int nth) {
            static thread_local Buffer mine;
            const int parts = equal || nth == 1 ? nth : std::min(std::max(1, groups), PARTS * nth);
            for (int part = equal ? tid : next++; part < parts; part = equal ? parts : next++) {
                const int g0 = share(groups, part, parts), g1 = share(groups, part + 1, parts);
                if (g0 == g1) continue;
                K* pb = static_cast<K*>(mine.get(sizeof(K) * static_cast<std::size_t>(g1 - g0) * NR * KC));
                if (!pb) { ok = false; return; }
                columns(B, ldb, transB, n, C, ldc, g0, g1, pb, upper, alpha, add, shape, shapeB, tiles);
            }
        });
        return ok;
    }
    int rowTiles() const { return (m_rows + MR - 1) / MR; }

private:
    static constexpr int PARTS = 6;

    /// Columns NR g0 .. NR g1 of the product, pb: space for their part of op(B).
    void columns(const Real* B, std::int64_t ldb, bool transB, int n, Real* C, std::int64_t ldc, int g0, int g1, K* pb, bool upper, Real alpha, bool add, Shape shape, Shape shapeB, const unsigned char* tiles)
    {
        const int m = m_rows, k = m_cols;
        const auto wanted = [&](int i, int g) { return !tiles || tiles[i / MR + static_cast<std::size_t>(g) * rowTiles()] != 0; };
        for (int j = g0 * NR; !add && j < std::min(n, g1 * NR); ++j) {
            if (!tiles) std::memset(C + j * ldc, 0, sizeof(Real) * m);
            else for (int i = 0; i < std::min(m, (j / NR + 1) * NR); i += MR) if (wanted(i, j / NR)) std::memset(C + j * ldc + i, 0, sizeof(Real) * std::min(MR, m - i));
        }
        for (int k0 = 0; k0 < k; k0 += KC) {
            const int kc = std::min(KC, k - k0);
            const int ga = shapeB == Shape::Upper ? std::max(g0, k0 / NR) : g0, gb = shapeB == Shape::Lower ? std::min(g1, (k0 + kc + NR - 1) / NR) : g1;
            if (ga >= gb) continue;
            const auto part = [&](int g) { return pb + static_cast<std::size_t>(g - g0) * NR * KC; };
            for (int g = ga; g < gb; ++g) {   // rows of op(B)^T
                const std::int64_t c0 = static_cast<std::int64_t>(g) * NR;
                pack<K, NR>(transB ? B + c0 + k0 * ldb : B + k0 + c0 * ldb, ldb, !transB, n - g * NR, kc, part(g));
            }
            const int top = std::min(upper ? std::min(m, g1 * NR) : m, shape == Shape::Upper ? k0 + kc : m);
            for (int i0 = shape == Shape::Lower ? k0 / MR * MR : 0; i0 < top; i0 += MC)
                for (int g = ga; g < gb; ++g) {
                    const int end = std::min({ i0 + MC, top, upper ? (g + 1) * NR : m });
                    for (int i = i0; i < end; i += MR)
                        if (wanted(i, g)) kernel(kc, panel(i / MR) + static_cast<std::size_t>(k0) * MR, part(g), C + i + static_cast<std::int64_t>(g) * NR * ldc, ldc,
                               std::min(MR, m - i), std::min(NR, n - g * NR), alpha);
                }
        }
    }

    int m_rows = 0, m_cols = 0;
    Buffer m_buf;
    std::size_t width() const { return (static_cast<std::size_t>(m_cols) + 1) / 2 * 2; }
    K* panel(int p) { return static_cast<K*>(m_buf.p.get()) + static_cast<std::size_t>(p) * MR * width(); }
    static int share(int n, int t, int nth) { return static_cast<int>(static_cast<std::int64_t>(n) * t / nth); }
#else
    using Real = std::conditional_t<std::is_same_v<K, BF16>, float, K>;
    template <class Run> bool set(const Real*, std::int64_t, bool, int, int, Run&&) { return false; }
    template <class Run> bool multiply(const Real*, std::int64_t, bool, int, Real*, std::int64_t, Run&&, bool = false, Real = Real(1), bool = false, Shape = Shape::Full, Shape = Shape::Full, const unsigned char* = nullptr) { return false; }
#endif
};
} // namespace curcuma::avx512
