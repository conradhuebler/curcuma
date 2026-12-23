/*
 * < GFN-FF on Intel GPUs (-gpu sycl) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see gfnff_sycl_method.h.
 */
#include "gfnff_sycl_method.h"

#include "src/core/energy_calculators/ff_methods/cuda/ewald_gpu.h"

#include <cuda_runtime.h>   // compat/, SYCL implementation

void GFNFFSyclBackend::downloadDoubles(double* host, const double* device, int n)
{
    cudaMemcpy(host, device, n * sizeof(double), cudaMemcpyDeviceToHost);
}

int GFNFFSyclBackend::deviceCount()
{
    int n = 0;
    return cudaGetDeviceCount(&n) == cudaSuccess ? n : 0;
}

bool GFNFFSyclBackend::setDevice(int device) { return cudaSetDevice(device) == cudaSuccess; }

std::unique_ptr<curcuma::ewald::EwaldDeviceOps> GFNFFSyclBackend::createEwaldDevice() { return std::make_unique<GfnffEwaldGPU>(); }

template class GFNFFGpuMethodImpl<GFNFFSyclBackend>;

// Host helpers of the CUDA backend, compiled under the names of gfnff_sycl_names.h
#include "src/core/energy_calculators/ff_methods/cuda/gpu_utils.cpp"
#include "src/core/energy_calculators/ff_methods/cuda/eeq_matvec_host.cpp"
