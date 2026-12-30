/*
 * <Comparison and selection for GCC vector types>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). GCC 16 takes a comparison of 64-byte vectors (a < b) inside a function with target_clones apart into one
 * comparison per number, also in the AVX-512 clone; the three-body kernel of D4 spent three quarters of its time there. The sign bit of
 * a - b says the same and stays one instruction. Not for NaN. I is the integer vector type that goes with V.
 */
#pragma once

#include <cstdint>
#include <cstring>

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic ignored "-Wpsabi"   // vectors returned by functions that are always inlined
#endif

namespace curcuma::vec {

/// all bits set where a < b
template <class I, class V>
inline __attribute__((always_inline)) I below(const V& a, const V& b) { return (I)(a - b) >> (8 * sizeof(a[0]) - 1); }

/// m ? a : b
template <class I, class V>
inline __attribute__((always_inline)) V pick(const I& m, const V& a, const V& b) { return (V)(((I)a & m) | ((I)b & ~m)); }

/// true if any bit of the 64 bytes is set
template <class I>
inline __attribute__((always_inline)) bool any(const I& m)
{
    typedef std::int64_t H __attribute__((vector_size(32)));
    typedef std::int64_t Q __attribute__((vector_size(16)));
    static_assert(sizeof(I) == 64, "64-byte vectors");
    H h[2];
    std::memcpy(h, &m, 64);
    h[0] |= h[1];
    Q q[2];
    std::memcpy(q, h, 32);
    q[0] |= q[1];
    return (q[0][0] | q[0][1]) != 0;
}
} // namespace curcuma::vec
