/*
 * < FP32 pair arithmetic for the CUDA kernels >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): moved out of gfnff_kernels_tuned.cuh, shared with the EEQ kernels.
 */
#pragma once

// ---- FP32 pairs (SYCL XePair) -----------------------------------------------------------------------------------
// value = h + l, about 46 bits. The error-free steps must not be contracted into a fused multiply-add by nvcc, so every
// operation is written with the _rn intrinsics (never contracted); fast-math is not used.
struct TwPair { float h, l; };
__device__ __forceinline__ TwPair tw_split(double x) { const float h = __double2float_rn(x); return { h, __double2float_rn(x - static_cast<double>(h)) }; }
__device__ __forceinline__ TwPair tw_diff(TwPair a, TwPair b)
{
    const float s = __fsub_rn(a.h, b.h), t = __fsub_rn(s, a.h);
    return { s, __fadd_rn(__fsub_rn(__fsub_rn(a.h, __fsub_rn(s, t)), __fadd_rn(b.h, t)), __fsub_rn(a.l, b.l)) };
}
__device__ __forceinline__ TwPair tw_norm2(TwPair x, TwPair y, TwPair z)
{
    const float a = __fmul_rn(x.h, x.h), b = __fmul_rn(y.h, y.h), c = __fmul_rn(z.h, z.h);
    const float ea = __fmaf_rn(x.h, x.h, -a), eb = __fmaf_rn(y.h, y.h, -b), ec = __fmaf_rn(z.h, z.h, -c);
    const float s = __fadd_rn(a, b), t = __fsub_rn(s, a), es = __fadd_rn(__fsub_rn(a, __fsub_rn(s, t)), __fsub_rn(b, t));
    const float r = __fadd_rn(s, c), u = __fsub_rn(r, s), er = __fadd_rn(__fsub_rn(s, __fsub_rn(r, u)), __fsub_rn(c, u));
    const float cross = __fmaf_rn(x.h, x.l, __fmaf_rn(y.h, y.l, __fmul_rn(z.h, z.l)));
    return { r, __fadd_rn(__fadd_rn(__fadd_rn(__fadd_rn(ea, eb), ec), __fadd_rn(es, er)), __fmul_rn(2.f, cross)) };
}
__device__ __forceinline__ TwPair tw_rsqrt_pair2(TwPair r)
{
    const float y = rsqrtf(r.h);
    const float q = __fmul_rn(y, y), qe = __fmaf_rn(y, y, -q);
    const float p = __fmul_rn(r.h, q), pe = __fmaf_rn(r.h, q, -p);
    const float e = __fsub_rn(__fsub_rn(__fsub_rn(__fsub_rn(1.f, p), pe), __fmul_rn(r.h, qe)), __fmul_rn(r.l, q));
    return { y, __fmul_rn(__fmul_rn(y, e), __fmaf_rn(0.375f, e, 0.5f)) };
}
__device__ __forceinline__ TwPair tw_mul(TwPair a, TwPair b)
{
    const float p = __fmul_rn(a.h, b.h);
    return { p, __fmaf_rn(a.h, b.l, __fmaf_rn(a.l, b.h, __fmaf_rn(a.h, b.h, -p))) };
}
__device__ __forceinline__ void tw_add(TwPair& a, TwPair b)
{
    const float s = __fadd_rn(a.h, b.h), t = __fsub_rn(s, a.h);
    a.l = __fadd_rn(a.l, __fadd_rn(__fadd_rn(__fsub_rn(a.h, __fsub_rn(s, t)), __fsub_rn(b.h, t)), b.l));
    a.h = s;
}
__device__ __forceinline__ double tw_value(TwPair a) { return static_cast<double>(a.h) + static_cast<double>(a.l); }
/// a times a power of two or a small integer; the rounding error of h goes to l.
__device__ __forceinline__ TwPair tw_scale(TwPair a, float f)
{
    const float p = __fmul_rn(a.h, f);
    return { p, __fadd_rn(__fmaf_rn(a.h, f, -p), __fmul_rn(a.l, f)) };
}
/// 1/a for a in the FP32 range.
__device__ __forceinline__ TwPair tw_rcp_pair(TwPair a)
{
    const float y = __frcp_rn(a.h), e = __fsub_rn(__fmaf_rn(-a.h, y, 1.f), __fmul_rn(a.l, y));
    return { y, __fmul_rn(y, __fmaf_rn(e, e, e)) };
}
