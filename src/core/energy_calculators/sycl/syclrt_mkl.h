/*
 * < cuBLAS / cuSOLVER / cuFFT subset on oneMKL - Intel GPU backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see syclrt.h. Factorisations are synchronous: oneMKL reports a non-positive pivot as an
 * exception, which is turned into the cuSOLVER `info` value here. Bunch-Kaufman (sytrf/sytrs) returns
 * CUSOLVER_STATUS_NOT_SUPPORTED, oneMKL has no sytrs on the device.
 */
#pragma once
#include "syclrt.h"
#include <memory>

enum cublasStatus_t { CUBLAS_STATUS_SUCCESS = 0, CUBLAS_STATUS_EXECUTION_FAILED = 9 };
enum cusolverStatus_t { CUSOLVER_STATUS_SUCCESS = 0, CUSOLVER_STATUS_EXECUTION_FAILED = 6, CUSOLVER_STATUS_NOT_SUPPORTED = 9 };
enum cublasFillMode_t { CUBLAS_FILL_MODE_LOWER, CUBLAS_FILL_MODE_UPPER };
enum cublasOperation_t { CUBLAS_OP_N, CUBLAS_OP_T };
enum cublasSideMode_t { CUBLAS_SIDE_LEFT, CUBLAS_SIDE_RIGHT };
enum cublasPointerMode_t { CUBLAS_POINTER_MODE_HOST, CUBLAS_POINTER_MODE_DEVICE };
enum cudaDataType { CUDA_R_32F, CUDA_R_64F };

struct SyclrtLib {
    cudaStream_t stream = nullptr;
    bool device_ptr = false;
    std::shared_ptr<void> reduce;   ///< partial sums of dot and nrm2 (host USM), see syclrt_mkl.cpp
    bool host_potrf = false;   // small Cholesky factorisations by the host LAPACK (gfn1/gfn2 only)
};
using cublasHandle_t = SyclrtLib*;
using cusolverDnHandle_t = SyclrtLib*;
using cusolverDnParams_t = void*;

inline cublasStatus_t cublasCreate(cublasHandle_t* h) { *h = new SyclrtLib; return CUBLAS_STATUS_SUCCESS; }
inline cublasStatus_t cublasDestroy(cublasHandle_t h) { delete h; return CUBLAS_STATUS_SUCCESS; }
inline cublasStatus_t cublasSetStream(cublasHandle_t h, cudaStream_t s) { h->stream = s; return CUBLAS_STATUS_SUCCESS; }
inline cublasStatus_t cublasSetPointerMode(cublasHandle_t h, cublasPointerMode_t m) { h->device_ptr = m == CUBLAS_POINTER_MODE_DEVICE; return CUBLAS_STATUS_SUCCESS; }
inline cusolverStatus_t cusolverDnCreate(cusolverDnHandle_t* h) { *h = new SyclrtLib; return CUSOLVER_STATUS_SUCCESS; }
inline cusolverStatus_t cusolverDnDestroy(cusolverDnHandle_t h) { delete h; return CUSOLVER_STATUS_SUCCESS; }
inline cusolverStatus_t cusolverDnSetStream(cusolverDnHandle_t h, cudaStream_t s) { h->stream = s; return CUSOLVER_STATUS_SUCCESS; }

cublasStatus_t cublasDaxpy(cublasHandle_t, int, const double*, const double*, int, double*, int);
cublasStatus_t cublasDcopy(cublasHandle_t, int, const double*, int, double*, int);
cublasStatus_t cublasDdot(cublasHandle_t, int, const double*, int, const double*, int, double*);
cublasStatus_t cublasDsymv_64(cublasHandle_t, cublasFillMode_t, std::int64_t, const double*, const double*, std::int64_t, const double*, std::int64_t, const double*, double*, std::int64_t);
cublasStatus_t cublasSsymv_64(cublasHandle_t, cublasFillMode_t, std::int64_t, const float*, const float*, std::int64_t, const float*, std::int64_t, const float*, float*, std::int64_t);
inline cublasStatus_t cublasDsymv(cublasHandle_t h, cublasFillMode_t u, int n, const double* a, const double* A, int lda, const double* x, int ix, const double* b, double* y, int iy) { return cublasDsymv_64(h, u, n, a, A, lda, x, ix, b, y, iy); }
inline cublasStatus_t cublasSsymv(cublasHandle_t h, cublasFillMode_t u, int n, const float* a, const float* A, int lda, const float* x, int ix, const float* b, float* y, int iy) { return cublasSsymv_64(h, u, n, a, A, lda, x, ix, b, y, iy); }
cublasStatus_t cublasDsymm(cublasHandle_t, cublasSideMode_t, cublasFillMode_t, int, int, const double*, const double*, int, const double*, int, const double*, double*, int);

cusolverStatus_t cusolverDnDpotrf_bufferSize(cusolverDnHandle_t, cublasFillMode_t, int, double*, int, int*);
cusolverStatus_t cusolverDnSpotrf_bufferSize(cusolverDnHandle_t, cublasFillMode_t, int, float*, int, int*);
cusolverStatus_t cusolverDnDpotrf(cusolverDnHandle_t, cublasFillMode_t, int, double*, int, double*, int, int*);
cusolverStatus_t cusolverDnSpotrf(cusolverDnHandle_t, cublasFillMode_t, int, float*, int, float*, int, int*);
cusolverStatus_t cusolverDnDpotrs(cusolverDnHandle_t, cublasFillMode_t, int, int, const double*, int, double*, int, int*);
cusolverStatus_t cusolverDnSpotrs(cusolverDnHandle_t, cublasFillMode_t, int, int, const float*, int, float*, int, int*);
cusolverStatus_t cusolverDnDpotri_bufferSize(cusolverDnHandle_t, cublasFillMode_t, int, double*, int, int*);
cusolverStatus_t cusolverDnDpotri(cusolverDnHandle_t, cublasFillMode_t, int, double*, int, double*, int, int*);
cusolverStatus_t cusolverDnDgetrf_bufferSize(cusolverDnHandle_t, int, int, double*, int, int*);
cusolverStatus_t cusolverDnDgetrf(cusolverDnHandle_t, int, int, double*, int, double*, int*, int*);
cusolverStatus_t cusolverDnDgetrs(cusolverDnHandle_t, cublasOperation_t, int, int, const double*, int, const int*, double*, int, int*);

inline cusolverStatus_t cusolverDnDsytrf_bufferSize(cusolverDnHandle_t, int, double*, int, int*) { return CUSOLVER_STATUS_NOT_SUPPORTED; }
inline cusolverStatus_t cusolverDnDsytrf(cusolverDnHandle_t, cublasFillMode_t, int, double*, int, int*, double*, int, int*) { return CUSOLVER_STATUS_NOT_SUPPORTED; }
inline cusolverStatus_t cusolverDnXsytrs_bufferSize(cusolverDnHandle_t, cublasFillMode_t, std::int64_t, std::int64_t, cudaDataType, const void*, std::int64_t, const std::int64_t*, cudaDataType, void*, std::int64_t, std::size_t*, std::size_t*) { return CUSOLVER_STATUS_NOT_SUPPORTED; }
inline cusolverStatus_t cusolverDnXsytrs(cusolverDnHandle_t, cublasFillMode_t, std::int64_t, std::int64_t, cudaDataType, const void*, std::int64_t, const std::int64_t*, cudaDataType, void*, std::int64_t, void*, std::size_t, void*, std::size_t, int*) { return CUSOLVER_STATUS_NOT_SUPPORTED; }

// ---- gfn1/gfn2 (Dec 2026) -------------------------------------------------------------------------------------------
enum cublasDiagType_t { CUBLAS_DIAG_NON_UNIT, CUBLAS_DIAG_UNIT };
enum cusolverEigMode_t { CUSOLVER_EIG_MODE_NOVECTOR, CUSOLVER_EIG_MODE_VECTOR };
enum cusolverEigRange_t { CUSOLVER_EIG_RANGE_ALL, CUSOLVER_EIG_RANGE_I, CUSOLVER_EIG_RANGE_V };
#define SYCLRT_XTB_DECL(P, T) \
    cublasStatus_t cublas##P##nrm2(cublasHandle_t, int, const T*, int, T*); \
    cublasStatus_t cublas##P##scal(cublasHandle_t, int, const T*, T*, int); \
    cublasStatus_t cublas##P##gemv(cublasHandle_t, cublasOperation_t, int, int, const T*, const T*, int, const T*, int, const T*, T*, int); \
    cublasStatus_t cublas##P##trmv(cublasHandle_t, cublasFillMode_t, cublasOperation_t, cublasDiagType_t, int, const T*, int, T*, int); \
    cublasStatus_t cublas##P##gemm(cublasHandle_t, cublasOperation_t, cublasOperation_t, int, int, int, const T*, const T*, int, const T*, int, const T*, T*, int); \
    cublasStatus_t cublas##P##syrk(cublasHandle_t, cublasFillMode_t, cublasOperation_t, int, int, const T*, const T*, int, const T*, T*, int); \
    cublasStatus_t cublas##P##trsm(cublasHandle_t, cublasSideMode_t, cublasFillMode_t, cublasOperation_t, cublasDiagType_t, int, int, const T*, const T*, int, T*, int); \
    cublasStatus_t cublas##P##trmm(cublasHandle_t, cublasSideMode_t, cublasFillMode_t, cublasOperation_t, cublasDiagType_t, int, int, const T*, const T*, int, const T*, int, T*, int); \
    cusolverStatus_t cusolverDn##P##syevd_bufferSize(cusolverDnHandle_t, cusolverEigMode_t, cublasFillMode_t, int, const T*, int, const T*, int*); \
    cusolverStatus_t cusolverDn##P##syevd(cusolverDnHandle_t, cusolverEigMode_t, cublasFillMode_t, int, T*, int, T*, T*, int, int*); \
    cusolverStatus_t cusolverDn##P##syevdx_bufferSize(cusolverDnHandle_t, cusolverEigMode_t, cusolverEigRange_t, cublasFillMode_t, int, const T*, int, T, T, int, int, int*, const T*, int*); \
    cusolverStatus_t cusolverDn##P##syevdx(cusolverDnHandle_t, cusolverEigMode_t, cusolverEigRange_t, cublasFillMode_t, int, T*, int, T, T, int, int, int*, T*, T*, int, int*);
SYCLRT_XTB_DECL(D, double)
SYCLRT_XTB_DECL(S, float)
enum cublasMath_t { CUBLAS_DEFAULT_MATH = 0 };
inline cublasStatus_t cublasSetMathMode(cublasHandle_t, unsigned) { return CUBLAS_STATUS_SUCCESS; }
cublasStatus_t cublasDgemmStridedBatched(cublasHandle_t, cublasOperation_t, cublasOperation_t, int, int, int, const double*, const double*, int, long long, const double*, int, long long, const double*, double*, int, long long, int batch);
cublasStatus_t cublasDsyr2k(cublasHandle_t, cublasFillMode_t, cublasOperation_t, int, int, const double*, const double*, int, const double*, int, const double*, double*, int);
cublasStatus_t cublasDger(cublasHandle_t, int, int, const double*, const double*, int, const double*, int, double*, int);
/// Upper triangle of the symmetric product C = A^T B (n x n), A and B k x n.
cublasStatus_t syclrtDgemmtUpper(cublasHandle_t, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc);
/// Lower triangle of the symmetric product C = A B^T (n x n), A and B n x k.
cublasStatus_t syclrtDgemmtLowerNT(cublasHandle_t, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc);
/// Lower triangle of C = A B^T + B A^T (n x n), A and B n x k.
cublasStatus_t syclrtSsyr2kLower(cublasHandle_t, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc);
/// Triangles of the symmetric products C = A B^T (lower, A and B n x k) and C = A^T B (upper, A and B k x n), FP32.
cublasStatus_t syclrtSgemmtLowerNT(cublasHandle_t, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc);
cublasStatus_t syclrtSgemmtUpperTN(cublasHandle_t, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc);
/**
 * FP32 matrix products on the matrix units (XMX) of the card, Claude Generated (Dec 2026). oneMKL writes each factor as a sum of 1, 2 or 3
 * bf16 numbers; n x n products of 6000 to 8000 on an Arc Pro B70: relative error 2e-3, 7e-6, 9e-7 at 88, 47, 26 TFLOP/s (FP32: 1.6e-6 at 21).
 * The object sets the number of parts for the gemm, syrk, syr2k and gemmt calls of this thread until its end; 0 = plain FP32, needed
 * where the rounding matters (sums that are exact on a grid). A device without matrix units computes in FP32.
 */
class SyclrtParts {
public:
    explicit SyclrtParts(int parts);
    ~SyclrtParts();
    SyclrtParts(const SyclrtParts&) = delete;
    SyclrtParts& operator=(const SyclrtParts&) = delete;
    void set(int parts);
private:
    int m_before;
};
/// x y for FP32 vectors, summed in FP64 (host result).
cublasStatus_t syclrtDotF(cublasHandle_t, size_t n, const float* x, const float* y, double* r);
cublasStatus_t cublasSaxpy(cublasHandle_t, int, const float*, const float*, int, float*, int);

// ---- cuFFT: 3D real <-> half-complex, out of place, unnormalised ----------------------------------------------------
enum cufftResult { CUFFT_SUCCESS = 0, CUFFT_EXEC_FAILED = 6 };
enum cufftType { CUFFT_D2Z, CUFFT_Z2D };
using cufftHandle = int;
struct cufftDoubleComplex { double x, y; };
cufftResult cufftPlan3d(cufftHandle*, int nx, int ny, int nz, cufftType);
cufftResult cufftSetStream(cufftHandle, cudaStream_t);
cufftResult cufftExecD2Z(cufftHandle, double*, cufftDoubleComplex*);
cufftResult cufftExecZ2D(cufftHandle, cufftDoubleComplex*, double*);
cufftResult cufftDestroy(cufftHandle);

/// Threads of the host part of the eigensolver (syclrt_eig.h); 0 = default.
void syclrtSetHostThreads(int n);
int syclrtHostThreads();
int syclrtHostLimit();   // largest matrix factorised or diagonalised by the host LAPACK
void syclrtWarmUp(int nao, int nocc, int host_limit);   // syclrt_warmup.cpp, returns at once
