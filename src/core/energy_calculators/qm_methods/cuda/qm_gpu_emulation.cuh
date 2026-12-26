/*
 * < cuBLAS FP64 fixed-point emulation for the native-QM RI kernels >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

#pragma once

// Claude Generated (Nov 2026, -qm.gpu_ri_emulation; docs/QM_RI_GPU_2026-11.md). AI-generated, machine-tested on one
// RTX 5090 only. One place for the switch of qm_gpu_ri.cu (J/K builds) and qm_gpu_ri_fit.cu (setup solve); the pattern
// of XtbGpuContext::refineEigenFP64 / selectEigenStrategy.

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <cstddef>
#include <cstdio>
#include <string>

namespace qmgpu_emu {

/// FP64 GEMMs of this handle by fixed-point emulation on the integer tensor cores: dynamic mantissa control (cuBLAS
/// picks the slices for FP64 accuracy), eager strategy (emulate whenever supported). Deterministic. Reset with
/// cublasSetMathMode(h, CUBLAS_DEFAULT_MATH). cuBLAS 13 emulates GEMM, not SYRK or TRSM.
inline bool setEmulation(cublasHandle_t h)
{
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
    return cublasSetMathMode(h, CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH) == CUBLAS_STATUS_SUCCESS
        && cublasSetEmulationStrategy(h, CUBLAS_EMULATION_STRATEGY_EAGER) == CUBLAS_STATUS_SUCCESS;
#else
    (void)h;
    return false;
#endif
}

/// Native FP64 for the calls in this scope on a handle that otherwise runs emulated (no-op when emu is false). Claude
/// Generated (Dec 2026): in the periodic code some calls are slower emulated (GEMV; GEMMs with one small dimension),
/// and with much free device memory far slower (docs/QM_PERIODIC_2026-11.md, "Which calls stay native").
class NativeScope {
public:
    NativeScope(cublasHandle_t h, bool emu) : m_h(h), m_emu(emu)
    {
        if (m_emu) cublasSetMathMode(m_h, CUBLAS_DEFAULT_MATH);
    }
    ~NativeScope()
    {
        if (m_emu) setEmulation(m_h);
    }
    NativeScope(const NativeScope&) = delete;
    NativeScope& operator=(const NativeScope&) = delete;

private:
    cublasHandle_t m_h;
    bool m_emu;
};

/// -qm.gpu_ri_emulation auto, exchange GEMM Y = A^T V (inner dimension k, cols columns): emulate only large shapes.
/// Claude Generated (Dec 2026), RTX 5090 only; table in docs/QM_RI_GPU_2026-11.md, "Per-call selection". A fallback of
/// cuBLAS for lack of workspace is the native GEMM, so this needs no memory test.
inline bool selectExchangeGemm(int cols, int k) { return cols >= 200 && k >= 512; }

/// auto, rank update K += X X^T (X n x K): without free device memory for its workspace cuBLAS silently runs a native
/// GEMM, twice the flops of the SYRK it replaced. Emulate only if min(10 operand + 64 MiB, 7.5 GiB) is free (bound
/// of the thresholds measured on an RTX 5090, cuBLAS 13).
/// To be called before the first emulated GEMM of the handle. Claude Generated (Dec 2026).
inline bool selectRankUpdate(int n, int K)
{
    size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) return false;
    const size_t operand = sizeof(double) * (size_t)n * (size_t)K;
    const size_t need = 10 * operand + ((size_t)64 << 20), cap = (size_t)7680 << 20;
    return free_b >= (need < cap ? need : cap);
}

/// request 0 off / 1 on / 2 auto -> used or not, with the reason. auto = FP32:FP64 rate above 4 and compute capability
/// >= 12 (the device class it was measured on).
inline bool decideEmulation(int request, int device, cublasHandle_t h, std::string& note)
{
    int ratio = 0, cc_major = 0;
    cudaDeviceGetAttribute(&ratio, cudaDevAttrSingleToDoublePrecisionPerfRatio, device < 0 ? 0 : device);
    cudaDeviceGetAttribute(&cc_major, cudaDevAttrComputeCapabilityMajor, device < 0 ? 0 : device);
    const bool supported = setEmulation(h);
    cublasSetMathMode(h, CUBLAS_DEFAULT_MATH);
    char b[160];
    if (request == 0) {
        note = "native FP64";
        return false;
    }
    if (!supported) {
        note = "native FP64 (cuBLAS FP64 emulation not available)";
        return false;
    }
    if (request == 2 && !(ratio > 4 && cc_major >= 12)) {
        std::snprintf(b, sizeof b, "native FP64 (auto: FP32:FP64 %d:1, cc %d)", ratio, cc_major);
        note = b;
        return false;
    }
    std::snprintf(b, sizeof b, "FP64 emulation (fixed point, FP32:FP64 %d:1)", ratio);
    note = b;
    return true;
}

} // namespace qmgpu_emu
