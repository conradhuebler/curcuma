/*
 * < gfn1/gfn2, localised orbitals: ESIMD kernel of the block products on an Intel GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). C += f A B for the tiles of a block sparse matrix, one launch per product: a hardware
 * thread owns a piece of one result tile and sums all of its terms in registers before it writes the tile once.
 * A is m x k (transposed products: the caller transposes A once), B k x n, C m x n, column-major, C with m rows. Global sizes are
 * rounded by hand (rounded()).
 */
#include "xtb_local_kernel_sycl.h"

#include <sycl/ext/intel/esimd.hpp>

#include <cstdint>
#include <utility>

namespace curcuma::xtb::local_sycl {
namespace {

constexpr int kLanes = 16;

/// A multiple of 32 work items, so that the runtime does not wrap the kernel in its range-rounding variant: that
/// wrapper is SYCL code, and the module of an ESIMD kernel inside it fails to build ("Internal linker error").
inline sycl::range<1> rounded(std::size_t n) { return sycl::range<1>((n + 31) / 32 * 32); }

/// row vectors of a plain kernel: best measured rate of the three blockings (B70: 7.5, 6.6, 10.3 TF/s) times the
/// share of its registers that hold rows of the block
int rowVectors(int m)
{
    const int need = (m + kLanes - 1) / kLanes;
    int best = 2;
    double top = 0.0;
    for (const auto& [vec, rate] : { std::pair<int, double> { 2, 7.5 }, { 4, 6.6 }, { 7, 10.3 } }) {
        const double r = rate * need / (((need + vec - 1) / vec) * vec);
        if (r > top) { top = r; best = vec; }
    }
    return best;
}

using V = sycl::ext::intel::esimd::simd<float, kLanes>;

int lo(int a, int b) { return a < b ? a : b; }   // sycl::min is not allowed in ESIMD kernels
int hi(int a, int b) { return a > b ? a : b; }

/// p[0 .. kLanes - 1]; count < kLanes: only the first count floats exist (blocks smaller than one vector)
SYCL_ESIMD_FUNCTION V load(const float* p, int count)
{
    namespace esimd = sycl::ext::intel::esimd;
    if (count <= 0) return V(0.0f);   // a row vector entirely behind the block: no access
    if (count >= kLanes) return esimd::block_load<float, kLanes>(p, esimd::properties { esimd::alignment<4> });
    esimd::simd<std::uint32_t, kLanes> at(0u, 4u);
    const esimd::simd_mask<kLanes> in = esimd::simd<std::uint32_t, kLanes>(0u, 1u) < static_cast<std::uint32_t>(count);
    const V zero(0.0f);
    return esimd::gather<float, kLanes>(p, at, in, zero);
}

/// C += v on the lanes [from, to)
SYCL_ESIMD_FUNCTION void add(float* p, const V& v, int from, int to)
{
    namespace esimd = sycl::ext::intel::esimd;
    if (from <= 0 && to >= kLanes) {
        V old = esimd::block_load<float, kLanes>(p, esimd::properties { esimd::alignment<4> });
        old += v;
        esimd::block_store<float, kLanes>(p, old, esimd::properties { esimd::alignment<4> });
        return;
    }
    if (to <= from) return;
    esimd::simd<std::uint32_t, kLanes> at(0u, 4u), lane(0u, 1u);
    const esimd::simd_mask<kLanes> in = (lane >= static_cast<std::uint32_t>(hi(from, 0))) & (lane < static_cast<std::uint32_t>(lo(to, kLanes)));
    V old = esimd::gather<float, kLanes>(p, at, in, V(0.0f));
    old += v;
    esimd::scatter<float, kLanes>(p, at, old, in);
}

/// kVec row vectors x kCols result columns per thread. Lanes run over the rows of C: A is block-loaded along its columns, B 16 k at a time, one element per FMA taken
/// from the register. The last row piece overlaps the one before it (nothing behind a tile is touched).
template <int kVec, int kCols, int kGrf>
void plain(sycl::queue& q, const float* const* pa, const float* const* pb, float* const* pc, const int* ps,
    int tiles, int m, int n, int k, int lda, int ldb, float f)
{
    constexpr int R = kVec * kLanes;
    const int rows = (m + R - 1) / R, cols = (n + kCols - 1) / kCols;
    const std::size_t threads = static_cast<std::size_t>(tiles) * rows * cols;
    q.parallel_for(rounded(threads), sycl::ext::oneapi::experimental::properties { sycl::ext::intel::experimental::grf_size<kGrf> },
        [=](sycl::id<1> id) SYCL_ESIMD_KERNEL {
        namespace esimd = sycl::ext::intel::esimd;
        const std::size_t g = id[0];
        if (g >= threads) return;
        const int t = static_cast<int>(g / (static_cast<std::size_t>(rows) * cols));
        const int piece = static_cast<int>(g % (static_cast<std::size_t>(rows) * cols));
        const int own = (piece % rows) * R, col = (piece / rows) * kCols;
        const int row0 = m >= R ? lo(own, m - R) : 0;
        esimd::simd<float, kVec * kCols * kLanes> s(0.0f);
        const int first = ps[t], last = ps[t + 1];
        for (int i = first; i < last; ++i) {
            const float* A = pa[i];
            const float* B = pb[i] + static_cast<std::size_t>(col) * ldb;
            for (int own_l = 0; own_l < k; own_l += kLanes) {
                const int l0 = k >= kLanes ? lo(own_l, k - kLanes) : 0;
                esimd::simd<float, kCols * kLanes> b;
#pragma unroll
                for (int j = 0; j < kCols; ++j)
                    b.template select<kLanes, 1>(j * kLanes) = load(B + static_cast<std::size_t>(lo(j, n - 1 - col)) * ldb + l0, k - l0);
                const int end = lo(k - l0, kLanes);
                for (int l = own_l - l0; l < end; ++l) {
                    const float* column = A + static_cast<std::size_t>(l0 + l) * lda;
                    V x[kVec];
#pragma unroll
                    for (int r = 0; r < kVec; ++r) x[r] = load(column + row0 + r * kLanes, m - row0 - r * kLanes);
#pragma unroll
                    for (int j = 0; j < kCols; ++j) {
                        const float bj = b[j * kLanes + l];
#pragma unroll
                        for (int r = 0; r < kVec; ++r) {
                            auto acc = s.template select<kLanes, 1>((j * kVec + r) * kLanes);
                            acc += x[r] * bj;
                        }
                    }
                }
            }
        }
#pragma unroll
        for (int j = 0; j < kCols; ++j) {
            if (col + j >= n) continue;
#pragma unroll
            for (int r = 0; r < kVec; ++r) {
                const int at = row0 + r * kLanes;
                if (at >= m) continue;
                const V v = V(s.template select<kLanes, 1>((j * kVec + r) * kLanes)) * f;
                add(pc[t] + static_cast<std::size_t>(col + j) * m + at, v, own - at, lo(own + R, m) - at);
            }
        }
    });
}

} // namespace

void product(sycl::queue& q, const float* const* a, const float* const* b, float* const* c,
    const int* start, int tiles, int m, int n, int k, int lda, int ldb, float f)
{
    // <row vectors, result columns, registers per thread>
    switch (rowVectors(m)) {
    case 7: plain<7, 12, 256>(q, a, b, c, start, tiles, m, n, k, lda, ldb, f); break;
    case 4: plain<4, 12, 256>(q, a, b, c, start, tiles, m, n, k, lda, ldb, f); break;
    default:
        if (n > 12) plain<2, 24, 256>(q, a, b, c, start, tiles, m, n, k, lda, ldb, f);
        else plain<2, 12, 128>(q, a, b, c, start, tiles, m, n, k, lda, ldb, f);
    }
}

} // namespace curcuma::xtb::local_sycl
