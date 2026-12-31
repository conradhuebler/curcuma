/*
 * < gfn1/gfn2, localised orbitals: conjugate-gradient steps on an Intel GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the solver of cuda/xtb_gpu_local.cu, translated by scripts/cuda2sycl.py. Here only what
 * that file needs beyond the shared compatibility headers: the batched FP32 product with pointer lists on oneMKL.
 */
#include "syclrt.h"
#include "syclrt_mkl.h"

#include <oneapi/mkl/blas.hpp>

#include <cstdint>
#include <exception>

namespace {

/// C[i] = alpha op(A[i]) B[i] + beta C[i] for i < count, one size for all; the pointer lists lie in device memory.
cublasStatus_t cublasSgemmBatched(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k, const float* alpha,
    const float* const* A, int lda, const float* const* B, int ldb, const float* beta, float* const* C, int ldc, int count)
{
    namespace mkl = oneapi::mkl;
    try {
        auto op = [](cublasOperation_t o) { return o == CUBLAS_OP_N ? mkl::transpose::nontrans : mkl::transpose::trans; };
        const mkl::transpose opa = op(ta), opb = op(tb);
        const std::int64_t M = m, N = n, K = k, LDA = lda, LDB = ldb, LDC = ldc, size = count;
        sycl::queue& q = syclrt::queue_for(h->stream);
        // waits: oneMKL may read the size arrays of this frame until the batch has run
        mkl::blas::column_major::gemm_batch(q, &opa, &opb, &M, &N, &K, alpha, const_cast<const float**>(A), &LDA,
            const_cast<const float**>(B), &LDB, beta, const_cast<float**>(C), &LDC, 1, &size)
            .wait_and_throw();
        return CUBLAS_STATUS_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUBLAS_STATUS_EXECUTION_FAILED;
    }
}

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
