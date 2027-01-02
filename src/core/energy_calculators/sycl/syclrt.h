/*
 * < CUDA runtime API on SYCL - Intel GPU backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the Intel backend compiles the CUDA sources of GFN-FF (ff_methods/cuda, *.cu) instead of
 * keeping a third copy of the kernels. scripts/cuda2sycl.py rewrites the syntax a C++ compiler cannot parse
 * (<<<grid, block>>>, __shared__, __constant__), this header supplies the names those sources use. Only what GFN-FF
 * needs is implemented. Differences to CUDA that matter for correctness:
 *  - a stream is an in-order sycl::queue; an operation on the default stream (nullptr) first waits for all blocking
 *    streams of the device and is itself synchronous (stricter than CUDA),
 *  - copies from or to pageable host memory return after completion,
 *  - warps are sub-groups of the required size 32; every work-item of a block must reach each barrier,
 *  - graph capture is not available (cudaStreamBeginCapture reports an error, callers then run without it).
 */
#pragma once

#include <sycl/sycl.hpp>
#ifdef SYCLRT_PROFILE
#include <chrono>
#include <cstdio>
#include <map>
#endif

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>

// ---- qualifiers -----------------------------------------------------------------------------------------------------
#define __global__ static inline
#define __device__ inline
#define __host__
#define __forceinline__ __attribute__((always_inline))
#define __launch_bounds__(...)
#ifndef __restrict__
#define __restrict__ __restrict
#endif

// ---- runtime types --------------------------------------------------------------------------------------------------
enum cudaError_t {
    cudaSuccess = 0,
    cudaErrorInvalidValue = 1,
    cudaErrorMemoryAllocation = 2,
    cudaErrorInvalidDevice = 101,
    cudaErrorLaunchFailure = 719,
    cudaErrorNotReady = 600,
    cudaErrorInvalidAddressSpace = 717,
    cudaErrorNotSupported = 801,
    cudaErrorStreamCaptureIsolation = 905,
    cudaErrorUnknown = 999
};
enum cudaMemcpyKind { cudaMemcpyHostToHost, cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost, cudaMemcpyDeviceToDevice, cudaMemcpyDefault };
enum cudaDeviceAttr { cudaDevAttrSingleToDoublePrecisionPerfRatio, cudaDevAttrComputeCapabilityMajor, cudaDevAttrComputeCapabilityMinor, cudaDevAttrMultiProcessorCount, cudaDevAttrMaxThreadsPerMultiProcessor, cudaDevAttrMaxSharedMemoryPerBlockOptin };
enum cudaFuncAttribute { cudaFuncAttributeMaxDynamicSharedMemorySize };
enum cudaStreamCaptureMode { cudaStreamCaptureModeThreadLocal };

struct SyclrtStream;
struct SyclrtEvent;
using cudaStream_t = SyclrtStream*;
using cudaEvent_t = SyclrtEvent*;
using cudaGraph_t = void*;
using cudaGraphExec_t = void*;
#define cudaStreamLegacy (reinterpret_cast<cudaStream_t>(std::intptr_t(1)))

constexpr unsigned cudaStreamDefault = 0, cudaStreamNonBlocking = 1, cudaEventDefault = 0, cudaEventDisableTiming = 2, cudaHostAllocDefault = 0;

struct cudaDeviceProp {
    char name[256];
    std::size_t totalGlobalMem;
    int major, minor, pciBusID, pciDeviceID;
    int multiProcessorCount;   ///< Xe cores (sub-slices)
};
struct cudaFuncAttributes { int maxThreadsPerBlock = 1024; };   ///< group size limit of the kernels, not of a single one


// ---- runtime functions (syclrt.cpp) ---------------------------------------------------------------------------------
cudaError_t cudaGetLastError();
const char* cudaGetErrorString(cudaError_t);
cudaError_t cudaGetDeviceCount(int*);
cudaError_t cudaGetDevice(int*);
cudaError_t cudaSetDevice(int);
cudaError_t cudaGetDeviceProperties(cudaDeviceProp*, int);
cudaError_t cudaDeviceGetAttribute(int*, cudaDeviceAttr, int);
cudaError_t cudaDeviceSynchronize();
cudaError_t cudaMemGetInfo(std::size_t* free, std::size_t* total);
cudaError_t cudaDeviceCanAccessPeer(int*, int, int);
cudaError_t cudaDeviceEnablePeerAccess(int, unsigned);
cudaError_t cudaDeviceGetStreamPriorityRange(int*, int*);

cudaError_t cudaMalloc(void**, std::size_t);
cudaError_t cudaFree(void*);
cudaError_t cudaMallocHost(void**, std::size_t);
cudaError_t cudaFreeHost(void*);
template <class T> cudaError_t cudaMalloc(T** p, std::size_t b) { return cudaMalloc(reinterpret_cast<void**>(p), b); }
template <class T> cudaError_t cudaMallocHost(T** p, std::size_t b) { return cudaMallocHost(reinterpret_cast<void**>(p), b); }
template <class T> cudaError_t cudaHostAlloc(T** p, std::size_t b, unsigned) { return cudaMallocHost(reinterpret_cast<void**>(p), b); }

cudaError_t cudaMemcpy(void*, const void*, std::size_t, cudaMemcpyKind);
cudaError_t cudaMemcpyAsync(void*, const void*, std::size_t, cudaMemcpyKind, cudaStream_t = nullptr);
cudaError_t cudaMemcpyPeer(void*, int, const void*, int, std::size_t);
/// Copy between two GPUs in pieces through one pinned buffer, both directions of the bus at work at the same time (Claude Generated, Dec 2026).
/// Starts after the work queued on `from` and on `to`; later work on `to` waits for it, `from` runs on: the source has to stay as it is,
/// unless hold = true (then later work on `from` waits until the source has been read).
cudaError_t syclrtPeerCopy(void* dst, cudaStream_t to, const void* src, cudaStream_t from, std::size_t bytes, bool hold);
cudaError_t cudaMemcpyPeerAsync(void*, int, const void*, int, std::size_t, cudaStream_t = nullptr);
cudaError_t cudaMemsetAsync(void*, int, std::size_t, cudaStream_t = nullptr);
inline cudaError_t cudaMemset(void* p, int v, std::size_t b) { return cudaMemsetAsync(p, v, b, nullptr); }
cudaError_t cudaMemcpy2DAsync(void* dst, std::size_t dpitch, const void* src, std::size_t spitch, std::size_t width, std::size_t height, cudaMemcpyKind, cudaStream_t = nullptr);
inline cudaError_t cudaMemcpy2D(void* d, std::size_t dp, const void* s, std::size_t sp, std::size_t w, std::size_t h, cudaMemcpyKind k) { return cudaMemcpy2DAsync(d, dp, s, sp, w, h, k, nullptr); }
constexpr unsigned cudaHostRegisterDefault = 0, cudaHostRegisterReadOnly = 8;
cudaError_t cudaHostRegister(void*, std::size_t, unsigned);
cudaError_t cudaHostUnregister(void*);

cudaError_t cudaStreamCreate(cudaStream_t*);
cudaError_t cudaStreamCreateWithFlags(cudaStream_t*, unsigned);
cudaError_t cudaStreamCreateWithPriority(cudaStream_t*, unsigned, int);
cudaError_t cudaStreamDestroy(cudaStream_t);
cudaError_t cudaStreamSynchronize(cudaStream_t);
cudaError_t cudaStreamQuery(cudaStream_t);
cudaError_t cudaStreamWaitEvent(cudaStream_t, cudaEvent_t, unsigned = 0);
cudaError_t cudaEventCreate(cudaEvent_t*);
cudaError_t cudaEventCreateWithFlags(cudaEvent_t*, unsigned);
cudaError_t cudaEventDestroy(cudaEvent_t);
cudaError_t cudaEventRecord(cudaEvent_t, cudaStream_t = nullptr);
cudaError_t cudaEventSynchronize(cudaEvent_t);
cudaError_t cudaEventElapsedTime(float*, cudaEvent_t, cudaEvent_t);

inline cudaError_t cudaStreamBeginCapture(cudaStream_t, cudaStreamCaptureMode) { return cudaErrorNotSupported; }
inline cudaError_t cudaStreamEndCapture(cudaStream_t, cudaGraph_t*) { return cudaErrorNotSupported; }
inline cudaError_t cudaGraphInstantiate(cudaGraphExec_t*, cudaGraph_t, void*, void*, unsigned long long) { return cudaErrorNotSupported; }
inline cudaError_t cudaGraphLaunch(cudaGraphExec_t, cudaStream_t) { return cudaErrorNotSupported; }
inline cudaError_t cudaGraphDestroy(cudaGraph_t) { return cudaSuccess; }
inline cudaError_t cudaGraphExecDestroy(cudaGraphExec_t) { return cudaSuccess; }
template <class F> cudaError_t cudaFuncSetAttribute(F, cudaFuncAttribute, int) { return cudaSuccess; }
template <class F> cudaError_t cudaFuncGetAttributes(cudaFuncAttributes*, F) { return cudaSuccess; }

// ---- vector types ---------------------------------------------------------------------------------------------------
struct int3 { int x, y, z; };
struct int4 { int x, y, z, w; };
struct float4 { float x, y, z, w; };
inline int3 make_int3(int x, int y, int z) { return { x, y, z }; }
inline int4 make_int4(int x, int y, int z, int w) { return { x, y, z, w }; }
inline float4 make_float4(float x, float y, float z, float w) { return { x, y, z, w }; }

/// Grid or block extent; implicit from an integer as in <<<n, b>>>.
struct dim3 {
    std::size_t x = 1, y = 1, z = 1;
    dim3(std::size_t a = 1, std::size_t b = 1, std::size_t c = 1) : x(a), y(b), z(c) {}
};

// ---- device side ----------------------------------------------------------------------------------------------------
namespace syclrt {

/// FP32:FP64 rate of a device: 16 on Battlemage (Arc B series), 0 = unknown elsewhere. Used by the QM kernels only; the
/// CUDA attribute stays 0 because the GFN1/GFN2 solver choice reads it too.
int fp32_ratio(int device);


namespace sx = sycl::ext::oneapi::experimental;
namespace tw = sycl::ext::oneapi::this_work_item;

// CUDA x is the fastest index: dimension 2 of an nd_range<3>.
inline int tid_x() { return static_cast<int>(tw::get_nd_item<3>().get_local_id(2)); }
inline int tid_y() { return static_cast<int>(tw::get_nd_item<3>().get_local_id(1)); }
inline int bdim_y() { return static_cast<int>(tw::get_nd_item<3>().get_local_range(1)); }
inline int bid_x() { return static_cast<int>(tw::get_nd_item<3>().get_group(2)); }
inline int bid_y() { return static_cast<int>(tw::get_nd_item<3>().get_group(1)); }
inline int bdim_x() { return static_cast<int>(tw::get_nd_item<3>().get_local_range(2)); }
inline int gdim_x() { return static_cast<int>(tw::get_nd_item<3>().get_group_range(2)); }
inline int gdim_y() { return static_cast<int>(tw::get_nd_item<3>().get_group_range(1)); }
inline int lane() { return static_cast<int>(tw::get_sub_group().get_local_linear_id()); }
inline void sync_threads() { sycl::group_barrier(tw::get_work_group<3>()); }
inline void sync_warp() { sycl::group_barrier(tw::get_sub_group()); }

/// Lanes beyond the end of the warp are unspecified here (CUDA: own value); the callers use lane 0 of a reduction only.
template <class T> inline T shfl_down(unsigned, T v, int off) { return sycl::shift_group_left(tw::get_sub_group(), v, off); }
/// __shfl_sync: the value of sub-group lane `lane` (Claude Generated, Jan 2027; qm_gpu_pbc.cu).
template <class T> inline T shfl(unsigned, T v, int lane) { return sycl::group_broadcast(tw::get_sub_group(), v, static_cast<std::size_t>(lane)); }
inline unsigned ballot(unsigned, bool p)
{
    unsigned m = 0;
    sycl::ext::oneapi::group_ballot(tw::get_sub_group(), p).extract_bits(m);
    return m;
}

/// Lanes that reach this point. The ballot runs in diverged code; the Intel compiler counts the running lanes only.
inline unsigned activemask() { return ballot(0xffffffffu, true); }
inline int m_ffs(unsigned m) { return m ? static_cast<int>(sycl::ctz(m)) + 1 : 0; }
template <class T> inline T m_ldg(const T* p) { return *p; }

template <class T> using dev_atomic = sycl::atomic_ref<T, sycl::memory_order::relaxed, sycl::memory_scope::device>;
template <class T> inline T atomic_add(T* p, std::common_type_t<T> v) { return dev_atomic<T>(*p).fetch_add(v); }
template <class T> inline T atomic_or(T* p, std::common_type_t<T> v) { return dev_atomic<T>(*p).fetch_or(v); }
template <class T> inline T atomic_max(T* p, std::common_type_t<T> v) { return dev_atomic<T>(*p).fetch_max(v); }
template <class T> inline T atomic_exch(T* p, std::common_type_t<T> v) { return dev_atomic<T>(*p).exchange(v); }

// Math not covered by the device <cmath>, correctly rounded where CUDA is.
/// Round to the nearest integer, ties to even, for |x| < 2^63 (Claude Generated, Dec 2026). The FP64 -> int64 conversion is
/// slow on Xe2 (48 against 105 Gop/s on an Arc Pro B70); here the high and low 32 bits are read from the mantissa after
/// adding 1.5 * 2^52. x - hi * 2^32 is exact (fma) and hi * 2^32 is even, so the result equals llrint(x).
inline long long m_llrint(double x)
{
    constexpr double magic = 6755399441055744.0;   // 1.5 * 2^52
    const double h = x * 0x1p-32 + magic;
    const double lo = sycl::fma(-(h - magic), 0x1p32, x) + magic;
    const long long bias = sycl::bit_cast<long long>(magic);
    const unsigned long long hi = static_cast<unsigned long long>(sycl::bit_cast<long long>(h) - bias);
    return static_cast<long long>((hi << 32) + static_cast<unsigned long long>(sycl::bit_cast<long long>(lo) - bias));
}
inline double m_rint(double x) { return sycl::rint(x); }
inline float m_rintf(float x) { return sycl::rint(x); }
inline double m_trunc(double x) { return sycl::trunc(x); }
inline double m_copysign(double a, double b) { return sycl::copysign(a, b); }
/// 1/sqrt(x), relative error 1.4e-16 measured (Claude Generated, Dec 2026): FP32 estimate and one third-order step, 3x the
/// rate of 1.0 / sqrt(x). Outside the FP32 range (also 0, inf, NaN) the plain expression is used.
inline double m_rsqrt(double x)
{
    if (!(x > 1e-30 && x < 1e30)) return 1.0 / sycl::sqrt(x);
    const double y = static_cast<double>(sycl::native::rsqrt(static_cast<float>(x)));
    const double e = sycl::fma(-x * y, y, 1.0);
    return sycl::fma(y * e, sycl::fma(0.375, e, 0.5), y);
}
inline float m_rsqrtf(float x) { return sycl::rsqrt(x); }
inline float m_expf(float x) { return sycl::exp(x); }
inline double m_fma(double a, double b, double c) { return sycl::fma(a, b, c); }
inline float m_fma(float a, float b, float c) { return sycl::fma(a, b, c); }
inline float m_fmaf(float a, float b, float c) { return sycl::fma(a, b, c); }
inline double m_dmul_rn(double a, double b) { return a * b; }
#pragma clang fp contract(off)
inline double m_dadd_rn(double a, double b) { return a + b; }
inline double m_dsub_rn(double a, double b) { return a - b; }
#pragma clang fp contract(on)
inline double m_dsqrt_rn(double a) { return sycl::sqrt(a); }
inline long long m_float2ll_rn(float x) { return static_cast<long long>(sycl::rint(x)); }
inline long long m_double2ll_rn(double x) { return static_cast<long long>(sycl::rint(x)); }
inline void m_sincospi(double x, double* s, double* c)
{
    *s = sycl::sinpi(x);
    *c = sycl::cospi(x);
}
inline void m_sincos(double x, double* s, double* c) { *s = sycl::sincos(x, sycl::private_ptr<double>(c)); }
inline long m_lround(double x) { return static_cast<long>(sycl::round(x)); }
inline double m_nan(const char*) { return __builtin_nan(""); }
inline int m_popc(unsigned m) { return static_cast<int>(sycl::popcount(m)); }
template <class To, class From> inline To m_bits(From v) { return sycl::bit_cast<To>(v); }

// ---- launch ---------------------------------------------------------------------------------------------------------
/// Queue for an operation on `s`; the default stream waits for the blocking streams of the current device first.
sycl::queue& queue_for(cudaStream_t s);
/// Waits when the operation went to the default stream.
void finish(cudaStream_t s);
void set_error(cudaError_t e, const char* what);
int current_device();

template <class T> struct Same { using type = T; };   // std::type_identity (C++17 build)

/// Id: number of the launch site from cuda2sycl.py. It only enters the kernel name: without it, lambdas of different
/// internal functions got the same name and the program did not compile.
#ifdef SYCLRT_PROFILE
inline void profile_add(int id, double ms)
{
    struct Table {
        std::map<int, std::pair<long, double>> t;
        ~Table() { for (auto& [i, v] : t) std::fprintf(stderr, "SYCLPROF %d %ld %.3f\n", i, v.first, v.second); }
    };
    static Table t;
    auto& e = t.t[id];
    ++e.first;
    e.second += ms;
}
#endif
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wignored-attributes"   // attribute next to a run-time property, both apply
/// Sg, LargeGrf: sub-group width and 256 instead of 128 registers per thread, for kernels with many FP64 values per lane.
template <int Id, int Sg = 32, bool LargeGrf = false, class... P, class F>
void launch(dim3 grid, dim3 block, std::size_t smem, cudaStream_t stream, void (*)(P...), F body, typename Same<P>::type... args)
{
    if (grid.x == 0 || grid.y == 0 || grid.z == 0) {   // CUDA: invalid configuration, nothing runs
        set_error(cudaErrorInvalidValue, "launch with an empty grid");
        return;
    }
    try {
        const sycl::nd_range<3> r({ grid.z * block.z, grid.y * block.y, grid.x * block.x }, { block.z, block.y, block.x });
        // two lambdas: one functor type must not be submitted as two kernels
        sycl::queue& q = queue_for(stream);
#ifdef SYCLRT_PROFILE
        q.wait();
#endif
        if constexpr (LargeGrf) {
            const sx::properties large { sycl::ext::intel::experimental::grf_size<256> };
            if (smem > 0) sx::nd_launch(q, sx::launch_config(r, sx::properties { sx::work_group_scratch_size(smem), sycl::ext::intel::experimental::grf_size<256> }), [=](sycl::nd_item<3>) [[sycl::reqd_sub_group_size(Sg)]] { body(args...); });
            else sx::nd_launch(q, sx::launch_config(r, large), [=](sycl::nd_item<3>) [[sycl::reqd_sub_group_size(Sg)]] { body(args...); });
        } else if (smem > 0)
            sx::nd_launch(q, sx::launch_config(r, sx::properties { sx::work_group_scratch_size(smem) }), [=](sycl::nd_item<3>) [[sycl::reqd_sub_group_size(Sg)]] { body(args...); });
        else
            sx::nd_launch(q, r, [=](sycl::nd_item<3>) [[sycl::reqd_sub_group_size(Sg)]] { body(args...); });
        finish(stream);
#ifdef SYCLRT_PROFILE   // measurement build: every launch waits, calls and wall time per launch site at exit
        const auto t1 = std::chrono::steady_clock::now();
        q.wait();
        profile_add(Id, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count());
#endif
    } catch (const sycl::exception& e) {
        set_error(cudaErrorUnknown, e.what());
    }
}
#pragma clang diagnostic pop

// ---- device symbols -------------------------------------------------------------------------------------------------
/// Start value of a __constant__ symbol: SYCL device globals are zero-initialised, so it is copied when a device is used
/// for the first time.
struct GlobalInit {
    using Fn = void (*)(sycl::queue&, const void*);
    GlobalInit(Fn fn, const void* value);
};
template <auto& G, class T> void init_global(sycl::queue& q, const void* v) { q.memcpy(G, v, sizeof(T)).wait(); }

template <class G> cudaError_t to_symbol(G& g, const void* src, std::size_t bytes)
{
    try {
        queue_for(nullptr).memcpy(g, src, bytes).wait();
        return cudaSuccess;
    } catch (const sycl::exception& e) {
        set_error(cudaErrorUnknown, e.what());
        return cudaErrorUnknown;
    }
}
template <class G> cudaError_t from_symbol(void* dst, G& g, std::size_t bytes, std::size_t offset = 0,
    cudaMemcpyKind = cudaMemcpyDeviceToHost, cudaStream_t s = nullptr, bool async = false)
{
    try {
        auto e = queue_for(s).memcpy(dst, g, bytes, offset);
        if (!async) e.wait();
        return cudaSuccess;
    } catch (const sycl::exception& e) {
        set_error(cudaErrorUnknown, e.what());
        return cudaErrorUnknown;
    }
}
} // namespace syclrt

#define cudaMemcpyToSymbol(sym, ...) syclrt::to_symbol(sym, __VA_ARGS__)
