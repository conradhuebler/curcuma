/*
 * <FP32 pair arithmetic for the ROCm GFN-FF kernels>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): port of XePair of the SYCL plugin (sycl/gfnff_kernels_sycl.cu, docs/GFNFF_SYCL.md): a value
 * is h + l with two floats, about 46 bits. FP64 runs at 1/32 of the FP32 rate on gfx1200, so far pairs of the Coulomb-like sums
 * (erf = 1) are formed in pairs. The order of the operations is the algorithm: every function switches the contraction of
 * multiply-adds off (`#pragma clang fp contract(off)`), only the explicit fmaf calls are fused.
 * A pair holds about 48 bits of the coordinate itself, so coordinates are taken relative to an atom of the tile (subtracted in
 * FP64) before xe_split; a molecule far from the origin loses digits otherwise.
 */
#pragma once

#include <hip/hip_runtime.h>

struct XePair { float h, l; };

__device__ __forceinline__ XePair xe_split(double x)
{
#pragma clang fp contract(off)
    const float h = static_cast<float>(x);
    return { h, static_cast<float>(x - static_cast<double>(h)) };
}
__device__ __forceinline__ XePair xe_diff(float ah, float al, float bh, float bl)
{
#pragma clang fp contract(off)
    const float s = ah - bh, t = s - ah;
    return { s, ((ah - (s - t)) - (bh + t)) + (al - bl) };
}
/// Sum of squares; the error terms of the products and of both additions go to l.
__device__ __forceinline__ XePair xe_norm2(XePair x, XePair y, XePair z)
{
#pragma clang fp contract(off)
    const float a = x.h * x.h, b = y.h * y.h, c = z.h * z.h;
    const float ea = fmaf(x.h, x.h, -a), eb = fmaf(y.h, y.h, -b), ec = fmaf(z.h, z.h, -c);
    const float s = a + b, t = s - a, es = (a - (s - t)) + (b - t);
    const float r = s + c, u = r - s, er = (s - (r - u)) + (c - u);
    const float cross = fmaf(x.h, x.l, fmaf(y.h, y.l, z.h * z.l));
    return { r, (((ea + eb) + ec) + (es + er)) + 2.f * cross };
}
/// 1/sqrt(r) as a pair: estimate y, residual 1 - r y^2 with the exact products, one correction kept apart.
__device__ __forceinline__ XePair xe_rsqrt_pair2(XePair r)
{
#pragma clang fp contract(off)
    const float y = __builtin_amdgcn_rsqf(r.h);
    const float q = y * y, qe = fmaf(y, y, -q);
    const float p = r.h * q, pe = fmaf(r.h, q, -p);
    const float e = (((1.f - p) - pe) - r.h * qe) - r.l * q;
    return { y, y * e * fmaf(0.375f, e, 0.5f) };
}
__device__ __forceinline__ XePair xe_mul(XePair a, XePair b)
{
#pragma clang fp contract(off)
    const float p = a.h * b.h;
    return { p, fmaf(a.h, b.l, fmaf(a.l, b.h, fmaf(a.h, b.h, -p))) };
}
/// a += b; the rounding error of the high parts is added to the low part.
__device__ __forceinline__ void xe_add(XePair& a, XePair b)
{
#pragma clang fp contract(off)
    const float s = a.h + b.h, t = s - a.h;
    a.l += ((a.h - (s - t)) + (b.h - t)) + b.l;
    a.h = s;
}
__device__ __forceinline__ double xe_value(XePair a) { return static_cast<double>(a.h) + static_cast<double>(a.l); }

/// 1/a for a in the FP32 range.
__device__ __forceinline__ XePair xe_rcp_pair(XePair a)
{
#pragma clang fp contract(off)
    const float y = __builtin_amdgcn_rcpf(a.h), e = fmaf(-a.h, y, 1.f) - a.l * y;
    return { y, y * fmaf(e, e, e) };
}
/// a times a power of two or a small integer; exact up to the last bit of h, whose rounding error goes to l.
__device__ __forceinline__ XePair xe_scale(XePair a, float f)
{
#pragma clang fp contract(off)
    const float p = a.h * f;
    return { p, fmaf(a.h, f, -p) + a.l * f };
}
