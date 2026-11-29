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
