/*
 * < gfn1/gfn2, localised orbitals: conjugate-gradient steps on an Intel GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the solver of cuda/xtb_gpu_local.cu, translated by scripts/cuda2sycl.py. The block
 * products are an own ESIMD kernel (xtb_local_kernel_sycl.cpp). Here only what that
 * file needs beyond the shared compatibility headers.
 */
#include "syclrt.h"
#include "syclrt_mkl.h"

#include "xtb_local_kernel_sycl.h"

#include <cstdint>
#include <exception>
#include <utility>

namespace {

inline cudaError_t cudaPeekAtLastError()
{
    const cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) syclrt::set_error(e, cudaGetErrorString(e));
    return e;
}

} // namespace

// own names: the plugins are loaded with RTLD_GLOBAL
#define curcuma_cuda_create_xtb_local_cg curcuma_sycl_create_xtb_local_cg
#define LocalCgCuda LocalCgSycl
#include "xtb_gpu_local.cu.h"
