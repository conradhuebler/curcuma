/*
 * <Which vector instructions the own kernels use>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Chosen once at run time from the processor. CURCUMA_SIMD=avx2|plain: diagnostic, a lower level than the
 * processor has; avx512: also the products and the eigensolver on Intel (productLevel). Reg2: the few AVX2 operations the kernels need, for FP64 and FP32.
 */
#pragma once

#include <cstdlib>
#include <string>

#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#define CURCUMA_SIMD_X86 1
#define CURCUMA_AVX512_TARGET __attribute__((target("avx512f,avx512bw,avx512vl,avx512dq")))
#define CURCUMA_AVX2 __attribute__((target("avx2,fma")))
#endif

namespace curcuma::simd {

enum class Level { Plain, Avx2, Avx512 };
inline Level level()
{
    static const Level l = [] {
#ifdef CURCUMA_SIMD_X86
        const char* e = std::getenv("CURCUMA_SIMD");
        const std::string want = e ? e : "";
        const bool v4 = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512dq");
        if (v4 && want != "avx2" && want != "plain") return Level::Avx512;
        if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && want != "plain") return Level::Avx2;
#endif
        return Level::Plain;
    }();
    return l;
}

/// Level of the matrix products and the eigensolver (avx512_product.h, avx512_tridiagonal.h). Intel processors with AVX-512 take the
/// AVX2 kernels: on an i9-10980XE gfn1/gfn2 need 28 to 34 % less time than with MKL; the AVX-512 kernels are not measured there.
inline Level productLevel()
{
    static const Level l = [] {
#ifdef CURCUMA_SIMD_X86
        const char* e = std::getenv("CURCUMA_SIMD");
        if (level() == Level::Avx512 && !__builtin_cpu_is("amd") && !(e && std::string(e) == "avx512")) return Level::Avx2;
#endif
        return level();
    }();
    return l;
}

#ifdef CURCUMA_SIMD_X86
template <typename T> struct Reg2;
template <> struct Reg2<double> {
    using V = __m256d;
    static constexpr int W = 4;
    CURCUMA_AVX2 static inline V zero() { return _mm256_setzero_pd(); }
    CURCUMA_AVX2 static inline V load(const double* p) { return _mm256_loadu_pd(p); }
    CURCUMA_AVX2 static inline V all(double v) { return _mm256_set1_pd(v); }
    CURCUMA_AVX2 static inline V fma(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }
    CURCUMA_AVX2 static inline V fnma(V a, V b, V c) { return _mm256_fnmadd_pd(a, b, c); }   ///< c - a b
    CURCUMA_AVX2 static inline void store(double* p, V v) { _mm256_storeu_pd(p, v); }
};
template <> struct Reg2<float> {
    using V = __m256;
    static constexpr int W = 8;
    CURCUMA_AVX2 static inline V zero() { return _mm256_setzero_ps(); }
    CURCUMA_AVX2 static inline V load(const float* p) { return _mm256_loadu_ps(p); }
    CURCUMA_AVX2 static inline V all(float v) { return _mm256_set1_ps(v); }
    CURCUMA_AVX2 static inline V fma(V a, V b, V c) { return _mm256_fmadd_ps(a, b, c); }
    CURCUMA_AVX2 static inline V fnma(V a, V b, V c) { return _mm256_fnmadd_ps(a, b, c); }
    CURCUMA_AVX2 static inline void store(float* p, V v) { _mm256_storeu_ps(p, v); }
};
#endif

} // namespace curcuma::simd
