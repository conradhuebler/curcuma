/*
 * < GFN-FF on Intel GPUs (-gpu sycl) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): backend traits for the shared wrapper GFNFFGpuMethodImpl.
 */
#pragma once
#include "gfnff_sycl_names.h"

#include "src/core/energy_calculators/qm_methods/gfnff_gpu_method.h"

/// The traits of the CUDA backend (same device code) with the differences of the SYCL build.
struct GFNFFSyclBackend : GFNFFCudaBackend {
    static constexpr const char* name = "SYCL";
    static constexpr const char* workspace_name = "FFWorkspaceSycl";
    /// Split of one molecule over several GPUs, as on CUDA: the EEQ matrix is stored in column blocks, one per GPU.
    static constexpr bool has_multi_gpu_split = true;
    /// Two Arc Pro B70 were slower than one at 7k and 21k atoms (no peer access, copies through the host).
    static constexpr bool multi_gpu_split_on_request = true;
    static constexpr bool has_fp32_tile_split = true;
    /// 423 instead of 827 microseconds per FP64 product at 7320 atoms (oneMKL symv reads the full matrix), half the memory.
    static constexpr bool eeq_packed_matrix = true;
    /// FP32 matrix unless -gfnff.cuda_eeq_fp32 false: 16.7 instead of 18.6 ms per step at 7320 atoms, half the matrix memory;
    /// the residual is checked with an FP64 product (operator decision, Dec 23, 2026).
    static constexpr bool eeq_fp32_default = true;
    /// M7 merge into revgfnff (Dec 25, 2026, Claude Generated): the revgfnff host/device hybrid was never built or run on
    /// SYCL; the trait inherited from GFNFFCudaBackend (true) is overridden, so -method revgfnff -gpu sycl takes the
    /// counted CPU fallback as on ROCm. Opening it needs a SYCL build and the CPU = GPU parity check of REV_GFNFF_GPU.md.
    static constexpr bool has_rev_hybrid = false;

    static std::unique_ptr<curcuma::ewald::EwaldDeviceOps> createEwaldDevice();
    static void downloadDoubles(double* host, const double* device, int n);
    static int deviceCount();
    static bool setDevice(int device);
};

extern template class GFNFFGpuMethodImpl<GFNFFSyclBackend>;

class GFNFFSyclComputationalMethod : public GFNFFGpuMethodImpl<GFNFFSyclBackend> {
public:
    using GFNFFGpuMethodImpl<GFNFFSyclBackend>::GFNFFGpuMethodImpl;
};
