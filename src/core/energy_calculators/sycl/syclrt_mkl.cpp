/*
 * < cuBLAS / cuSOLVER / cuFFT subset on oneMKL - implementation >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see syclrt_mkl.h.
 */
#include "syclrt_mkl.h"

#include <oneapi/mkl.hpp>

#include "syclrt_eig.h"
#include "src/core/energy_calculators/qm_methods/host_lapack.h"

#include <map>
#include <memory>
#include <mutex>
#include <atomic>
#include <cmath>
#include <optional>
#include <thread>

namespace {
namespace mkl = oneapi::mkl;
namespace bl = oneapi::mkl::blas::column_major;

mkl::uplo up(cublasFillMode_t u) { return u == CUBLAS_FILL_MODE_LOWER ? mkl::uplo::lower : mkl::uplo::upper; }

template <class F> cublasStatus_t blas(cublasHandle_t h, F f)
{
    try {
        f(syclrt::queue_for(h->stream));
        syclrt::finish(h->stream);
        return CUBLAS_STATUS_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUBLAS_STATUS_EXECUTION_FAILED;
    }
}

/// Scalar argument in either pointer mode; the device mode costs a read-back.
template <class T> T scalar(cublasHandle_t h, sycl::queue& q, const T* p)
{
    if (!h->device_ptr) return *p;
    T v;
    q.memcpy(&v, p, sizeof(T)).wait();
    return v;
}

/// Runs a LAPACK call to completion and stores info (0, or the LAPACK value of a failed factorisation) on the device.
template <class F> cusolverStatus_t lapack(cusolverDnHandle_t h, int* info, F f)
{
    int v = 0;
    try {
        sycl::queue& q = syclrt::queue_for(h->stream);
        try {
            f(q);
            q.wait_and_throw();
        } catch (const mkl::lapack::exception& e) {
            v = static_cast<int>(e.info());
            if (v == 0) v = -1;
        }
        q.memcpy(info, &v, sizeof(int)).wait();
        return CUSOLVER_STATUS_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUSOLVER_STATUS_EXECUTION_FAILED;
    }
}

struct Scratch {   ///< device scratch of one call, released after the call has completed
    sycl::queue& q;
    void* p;
    Scratch(sycl::queue& qq, std::size_t bytes) : q(qq), p(sycl::malloc_device(std::max<std::size_t>(bytes, 8), qq))
    {
        if (!p) throw std::runtime_error("oneMKL scratch allocation failed");
    }
    ~Scratch() { q.wait(); sycl::free(p, q); }
    template <class T> T* as() { return static_cast<T*>(p); }
};

std::atomic<int> g_hostThreads { 0 };   // -threads of a gfn1/gfn2 run, set by syclrtSetHostThreads
int hostThreads()   // without a value: the default of XtbGpuComputationalMethod::setThreadCount
{
    if (const int n = g_hostThreads.load(); n > 0) return n;
    const unsigned hc = std::thread::hardware_concurrency();
    return hc > 0 ? static_cast<int>(std::min(hc, 8u)) : 4;
}
/// Largest matrix for the host LAPACK. Eigenvectors, Arc Pro B70 against 8 threads of a Ryzen 9 9950X3D: host faster up to
/// n = 1700, about equal at 3000.
int hostLimit() { return hostThreads() >= 4 ? 2000 : 512; }

/// gfn1/gfn2, small matrices: LAPACK of the executable. The first oneMKL call of a process costs 50 to 70 ms (kernel creation).
template <class T> cusolverStatus_t potrf(cusolverDnHandle_t h, cublasFillMode_t u, int n, T* A, int lda, T* w, int lw, int* info)
{
    int v = 0;
    bool host = false;
    if (h->host_potrf && n <= hostLimit() && lda == n && curcuma::hostlapack::available()) {
        try {
            sycl::queue& q = syclrt::queue_for(h->stream);
            std::vector<T, curcuma::hostlapack::Aligned<T>> a(static_cast<std::size_t>(n) * n);
            q.memcpy(a.data(), A, sizeof(T) * a.size()).wait_and_throw();
            host = curcuma::hostlapack::potrf(u == CUBLAS_FILL_MODE_LOWER, n, a.data(), &v, hostThreads());
            if (host) {
                q.memcpy(A, a.data(), sizeof(T) * a.size());
                q.memcpy(info, &v, sizeof(int)).wait_and_throw();
            }
        } catch (const std::exception& e) {
            syclrt::set_error(cudaErrorUnknown, e.what());
            return CUSOLVER_STATUS_EXECUTION_FAILED;
        }
        if (host) return CUSOLVER_STATUS_SUCCESS;
    }
    return lapack(h, info, [&](sycl::queue& q) { mkl::lapack::potrf(q, up(u), n, A, lda, w, lw).wait_and_throw(); });
}
template <class T> cusolverStatus_t potrs(cusolverDnHandle_t h, cublasFillMode_t u, int n, int m, const T* A, int lda, T* B, int ldb, int* info)
{
    return lapack(h, info, [&](sycl::queue& q) {
        const std::int64_t s = mkl::lapack::potrs_scratchpad_size<T>(q, up(u), n, m, lda, ldb);
        Scratch w(q, s * sizeof(T));
        mkl::lapack::potrs(q, up(u), n, m, const_cast<T*>(A), lda, B, ldb, w.as<T>(), s).wait_and_throw();
    });
}
template <class F> cusolverStatus_t size(cusolverDnHandle_t h, int* lw, F f)
{
    try {
        *lw = static_cast<int>(std::max<std::int64_t>(1, f(syclrt::queue_for(h->stream))));
        return CUSOLVER_STATUS_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUSOLVER_STATUS_EXECUTION_FAILED;
    }
}

using Desc = mkl::dft::descriptor<mkl::dft::precision::DOUBLE, mkl::dft::domain::REAL>;
struct Plan {
    std::unique_ptr<Desc> d;
    cudaStream_t stream = nullptr;
    std::optional<sycl::queue> queue;
    bool committed = false;
};
std::mutex g_mtx;
std::map<int, Plan> g_plans;
int g_next = 1;
template <class F> cufftResult fft(cufftHandle h, F f)
{
    try {
        Plan* p;
        {
            std::lock_guard<std::mutex> l(g_mtx);
            p = &g_plans.at(h);
        }
        sycl::queue& q = syclrt::queue_for(p->stream);
        if (!p->committed) {
            p->d->commit(q);
            p->committed = true;
        }
        f(*p->d);
        syclrt::finish(p->stream);
        return CUFFT_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUFFT_EXEC_FAILED;
    }
}
} // namespace

/**
 * Dot product with fixed groups, so that the result is the same in every run (Claude Generated, Dec 2026).
 *
 * oneMKL 2026 on the Arc Pro B70 reads behind the end of long vectors (dot and nrm2, n rounded up to whole blocks). The values
 * there are old data when the buffer is larger than n: the band energy Tr(P H0) of gfn2 at 1410 atoms was 0.16 to 0.42 Eh too
 * low in some MD steps. At most 1024 groups of 256 items, each item sums every (groups x 256)-th element; both sums
 * have a fixed order.
 */
template <class T, class R> void dotSum(cublasHandle_t h, sycl::queue& q, size_t n, const T* x, std::ptrdiff_t ix, const T* y, std::ptrdiff_t iy, R* r, bool root)
{
    constexpr size_t wg = 256, kGroups = 1024;
    if (!h->reduce) {
        void* p = sycl::malloc_host<double>(kGroups, q);
        if (!p) throw std::runtime_error("no memory for the partial sums of dot");
        h->reduce = std::shared_ptr<void>(p, [ctx = q.get_context()](void* m) { sycl::free(m, ctx); });
    }
    double* part = static_cast<double*>(h->reduce.get());
    const size_t groups = std::min(kGroups, std::max<size_t>(1, (n + wg - 1) / wg)), step = groups * wg;
    q.submit([&](sycl::handler& cg) {
      sycl::local_accessor<double, 1> t(wg, cg);
      cg.parallel_for(sycl::nd_range<1>(step, wg), [=](sycl::nd_item<1> it) {
        double a = 0;
        for (size_t e = it.get_global_id(0); e < n; e += step)
            a += static_cast<double>(x[static_cast<std::ptrdiff_t>(e) * ix]) * y[static_cast<std::ptrdiff_t>(e) * iy];
        const size_t l = it.get_local_id(0);
        t[l] = a;
        for (size_t s = wg / 2; s > 0; s /= 2) {
            sycl::group_barrier(it.get_group());
            if (l < s) t[l] += t[l + s];
        }
        if (l == 0) part[it.get_group(0)] = t[0];
      });
    });
    if (h->device_ptr) {
        q.single_task([=] {
            double a = 0;
            for (size_t g = 0; g < groups; ++g) a += part[g];
            *r = static_cast<R>(root ? sycl::sqrt(a) : a);
        });
        return;
    }
    q.wait_and_throw();
    double a = 0;
    for (size_t g = 0; g < groups; ++g) a += part[g];
    *r = static_cast<R>(root ? std::sqrt(a) : a);
}

cublasStatus_t syclrtDotF(cublasHandle_t h, size_t n, const float* x, const float* y, double* r)
{
    return blas(h, [&](sycl::queue& q) { dotSum(h, q, n, x, 1, y, 1, r, false); });
}

cublasStatus_t cublasDaxpy(cublasHandle_t h, int n, const double* a, const double* x, int ix, double* y, int iy)
{
    return blas(h, [&](sycl::queue& q) { bl::axpy(q, n, scalar(h, q, a), x, ix, y, iy); });
}
cublasStatus_t cublasDcopy(cublasHandle_t h, int n, const double* x, int ix, double* y, int iy)
{
    return blas(h, [&](sycl::queue& q) { bl::copy(q, n, x, ix, y, iy); });
}
cublasStatus_t cublasDdot(cublasHandle_t h, int n, const double* x, int ix, const double* y, int iy, double* r)
{
    return blas(h, [&](sycl::queue& q) { dotSum(h, q, static_cast<size_t>(std::max(n, 0)), x, ix, y, iy, r, false); });
}
cublasStatus_t cublasDsymv_64(cublasHandle_t h, cublasFillMode_t u, std::int64_t n, const double* a, const double* A, std::int64_t lda, const double* x, std::int64_t ix, const double* b, double* y, std::int64_t iy)
{
    return blas(h, [&](sycl::queue& q) { bl::symv(q, up(u), n, scalar(h, q, a), A, lda, x, ix, scalar(h, q, b), y, iy); });
}
cublasStatus_t cublasSsymv_64(cublasHandle_t h, cublasFillMode_t u, std::int64_t n, const float* a, const float* A, std::int64_t lda, const float* x, std::int64_t ix, const float* b, float* y, std::int64_t iy)
{
    return blas(h, [&](sycl::queue& q) { bl::symv(q, up(u), n, scalar(h, q, a), A, lda, x, ix, scalar(h, q, b), y, iy); });
}
cublasStatus_t cublasDsymm(cublasHandle_t h, cublasSideMode_t s, cublasFillMode_t u, int m, int n, const double* a, const double* A, int lda, const double* B, int ldb, const double* b, double* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::symm(q, s == CUBLAS_SIDE_LEFT ? mkl::side::left : mkl::side::right, up(u), m, n, scalar(h, q, a), A, lda, B, ldb, scalar(h, q, b), C, ldc);
    });
}

cusolverStatus_t cusolverDnDpotrf_bufferSize(cusolverDnHandle_t h, cublasFillMode_t u, int n, double*, int lda, int* lw)
{
    return size(h, lw, [&](sycl::queue& q) { return mkl::lapack::potrf_scratchpad_size<double>(q, up(u), n, lda); });
}
cusolverStatus_t cusolverDnSpotrf_bufferSize(cusolverDnHandle_t h, cublasFillMode_t u, int n, float*, int lda, int* lw)
{
    return size(h, lw, [&](sycl::queue& q) { return mkl::lapack::potrf_scratchpad_size<float>(q, up(u), n, lda); });
}
cusolverStatus_t cusolverDnDpotrf(cusolverDnHandle_t h, cublasFillMode_t u, int n, double* A, int lda, double* w, int lw, int* info) { return potrf(h, u, n, A, lda, w, lw, info); }
cusolverStatus_t cusolverDnSpotrf(cusolverDnHandle_t h, cublasFillMode_t u, int n, float* A, int lda, float* w, int lw, int* info) { return potrf(h, u, n, A, lda, w, lw, info); }
cusolverStatus_t cusolverDnDpotrs(cusolverDnHandle_t h, cublasFillMode_t u, int n, int m, const double* A, int lda, double* B, int ldb, int* info) { return potrs(h, u, n, m, A, lda, B, ldb, info); }
cusolverStatus_t cusolverDnSpotrs(cusolverDnHandle_t h, cublasFillMode_t u, int n, int m, const float* A, int lda, float* B, int ldb, int* info) { return potrs(h, u, n, m, A, lda, B, ldb, info); }
cusolverStatus_t cusolverDnDpotri_bufferSize(cusolverDnHandle_t h, cublasFillMode_t u, int n, double*, int lda, int* lw)
{
    return size(h, lw, [&](sycl::queue& q) { return mkl::lapack::potri_scratchpad_size<double>(q, up(u), n, lda); });
}
cusolverStatus_t cusolverDnDpotri(cusolverDnHandle_t h, cublasFillMode_t u, int n, double* A, int lda, double*, int, int* info)
{
    // the callers size their buffer for the largest fragment, oneMKL checks it per n: own scratch
    return lapack(h, info, [&](sycl::queue& q) {
        const std::int64_t s = mkl::lapack::potri_scratchpad_size<double>(q, up(u), n, lda);
        Scratch w(q, s * sizeof(double));
        mkl::lapack::potri(q, up(u), n, A, lda, w.as<double>(), s).wait_and_throw();
    });
}
cusolverStatus_t cusolverDnDgetrf_bufferSize(cusolverDnHandle_t h, int m, int n, double*, int lda, int* lw)
{
    return size(h, lw, [&](sycl::queue& q) { return mkl::lapack::getrf_scratchpad_size<double>(q, m, n, lda); });
}
cusolverStatus_t cusolverDnDgetrf(cusolverDnHandle_t h, int m, int n, double* A, int lda, double* w, int* piv, int* info)
{
    return lapack(h, info, [&](sycl::queue& q) {
        const int k = std::min(m, n);
        Scratch p(q, k * sizeof(std::int64_t));
        std::int64_t* p64 = p.as<std::int64_t>();
        mkl::lapack::getrf(q, m, n, A, lda, p64, w, mkl::lapack::getrf_scratchpad_size<double>(q, m, n, lda)).wait_and_throw();
        q.parallel_for(sycl::range<1>(k), [=](sycl::id<1> i) { piv[i] = static_cast<int>(p64[i]); });
    });
}
cusolverStatus_t cusolverDnDgetrs(cusolverDnHandle_t h, cublasOperation_t t, int n, int m, const double* A, int lda, const int* piv, double* B, int ldb, int* info)
{
    return lapack(h, info, [&](sycl::queue& q) {
        const auto tr = t == CUBLAS_OP_N ? mkl::transpose::nontrans : mkl::transpose::trans;
        const std::int64_t s = mkl::lapack::getrs_scratchpad_size<double>(q, tr, n, m, lda, ldb);
        Scratch p(q, n * sizeof(std::int64_t)), w(q, s * sizeof(double));
        std::int64_t* p64 = p.as<std::int64_t>();
        q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) { p64[i] = piv[i]; });
        mkl::lapack::getrs(q, tr, n, m, const_cast<double*>(A), lda, p64, B, ldb, w.as<double>(), s).wait_and_throw();
    });
}

// ---- gfn1/gfn2 (Claude Generated, Dec 2026) -------------------------------------------------------------------------
namespace {
mkl::transpose tr(cublasOperation_t t) { return t == CUBLAS_OP_N ? mkl::transpose::nontrans : mkl::transpose::trans; }
mkl::side sd(cublasSideMode_t s) { return s == CUBLAS_SIDE_LEFT ? mkl::side::left : mkl::side::right; }
mkl::diag dg(cublasDiagType_t d) { return d == CUBLAS_DIAG_UNIT ? mkl::diag::unit : mkl::diag::nonunit; }
/// sqrt(x x), see dotSum. No scaling against overflow.
template <class T> cublasStatus_t nrm2(cublasHandle_t h, int n, const T* x, int ix, T* r)
{
    return blas(h, [&](sycl::queue& q) { dotSum(h, q, static_cast<size_t>(std::max(n, 0)), x, ix, x, ix, r, true); });
}
/// Eigenvectors 1..ncol. Lower triangle and vectors: small matrices on the host, larger ones with syclrt_eig.h; oneMKL is the
/// fallback without a host LAPACK (n = 5800, Arc Pro B70: 2.2 s against 21 s).
template <class T> cusolverStatus_t syevd(cusolverDnHandle_t h, cusolverEigMode_t m, cublasFillMode_t u, int n, int ncol, T* A, int lda, T* W, int* info)
{
    const int kHostN = hostLimit();
    return lapack(h, info, [&](sycl::queue& q) {
        if (m == CUSOLVER_EIG_MODE_VECTOR && u == CUBLAS_FILL_MODE_LOWER && curcuma::hostlapack::available()) {
            if (n <= kHostN && lda == n) {
                std::vector<T, curcuma::hostlapack::Aligned<T>> a(static_cast<std::size_t>(n) * n), w(n);
                q.memcpy(a.data(), A, sizeof(T) * a.size()).wait_and_throw();
                if (curcuma::hostlapack::syevd(n, a.data(), w.data(), hostThreads())) {
                    q.memcpy(A, a.data(), sizeof(T) * a.size());
                    q.memcpy(W, w.data(), sizeof(T) * w.size()).wait_and_throw();
                    return;
                }
            } else if (syclrt::eig::solve<T>(q, n, ncol, A, lda, W, [](int k, T* d, T* e, T* Z) { return curcuma::hostlapack::stedc(k, d, e, Z, hostThreads()); }, hostThreads()))
                return;
        }
        const auto job = m == CUSOLVER_EIG_MODE_VECTOR ? mkl::job::vec : mkl::job::novec;
        const std::int64_t s = mkl::lapack::syevd_scratchpad_size<T>(q, job, up(u), n, lda);
        Scratch w(q, s * sizeof(T));
        mkl::lapack::syevd(q, job, up(u), n, A, lda, W, w.as<T>(), s).wait_and_throw();
    });
}
} // namespace

cublasStatus_t cublasSaxpy(cublasHandle_t h, int n, const float* a, const float* x, int ix, float* y, int iy)
{
    return blas(h, [&](sycl::queue& q) { bl::axpy(q, n, scalar(h, q, a), x, ix, y, iy); });
}
// syevdx: all eigenvalues, vectors 1..iu only (the callers ask for 1..iu) in the leading columns, as cuSOLVER does.
/// y = a op(A) x + b y with the same bits in every run. oneMKL's gemv has this property only for the transposed form
/// (Arc Pro B70, oneAPI 2026.2). Plain form: one group per 32 rows, its 16 sub-groups share the columns, partial sums added in order.
template <class T>
void gemv(sycl::queue& q, cublasOperation_t t, std::int64_t m, std::int64_t n, T a, const T* A, std::int64_t lda, const T* x, std::int64_t ix, T b, T* y, std::int64_t iy)
{
    if (t != CUBLAS_OP_N || ix != 1 || iy != 1) {
        bl::gemv(q, tr(t), m, n, a, A, lda, x, ix, b, y, iy);
        return;
    }
    if (m <= 0) return;
    constexpr int R = 32, C = 16;
    q.submit([&](sycl::handler& cg) {
        sycl::local_accessor<T, 1> part(sycl::range<1>(R * C), cg);
        cg.parallel_for(sycl::nd_range<1>((m + R - 1) / R * R * C, R * C), [=](sycl::nd_item<1> it) [[sycl::reqd_sub_group_size(R)]] {
            const auto sg = it.get_sub_group();
            const int c = static_cast<int>(sg.get_group_linear_id()), lane = static_cast<int>(sg.get_local_linear_id());
            const std::int64_t r = static_cast<std::int64_t>(it.get_group_linear_id()) * R + lane;
            T sum = 0;
            if (r < m)
                for (std::int64_t k = c; k < n; k += C) sum += A[r + k * lda] * x[k];
            part[c * R + lane] = sum;
            sycl::group_barrier(it.get_group());
            if (c == 0 && r < m) {
                T tot = 0;
                for (int k = 0; k < C; ++k) tot += part[k * R + lane];
                y[r] = b == T(0) ? a * tot : a * tot + b * y[r];
            }
        });
    });
}
// Compute mode of the FP32 products of this thread (SyclrtParts), FP64 is not affected.
thread_local int g_parts = 0;
template <typename T>
mkl::blas::compute_mode mode()
{
    using cm = mkl::blas::compute_mode;
    if constexpr (std::is_same_v<T, float>) {
        if (g_parts == 1) return cm::float_to_bf16 | cm::prefer_alternate;
        if (g_parts == 2) return cm::float_to_bf16x2 | cm::prefer_alternate;
        if (g_parts == 3) return cm::float_to_bf16x3 | cm::prefer_alternate;
    }
    return cm::standard;
}
/**
 * Triangular solve, in FP32 with at most 8192 rows of B and a factor of at most 8192 per oneMKL call, products for the rest, Claude
 * Generated (Dec 27, 2026). oneMKL's FP32 trsm (2026.2, Arc Pro B70) returns wrong results from about 14000 rows of B on when their number
 * is not a multiple of 32, for a lower factor with left/transposed and right/plain (checked: right up to 13500; errors up to 100 % at
 * 14000, 14500, 18000, 3 % at 15444). The other variants lose a factor of 30 in accuracy there. FP64 is right at 14500 and 15444.
 */
template <typename T>
void trsm(sycl::queue& q, mkl::side sd, mkl::uplo ul, mkl::transpose tr, mkl::diag dg, std::int64_t m, std::int64_t n, T alpha, const T* A,
          std::int64_t lda, T* B, std::int64_t ldb)
{
    const bool left = sd == mkl::side::left;
    const std::int64_t k = left ? m : n;
    if (std::is_same_v<T, float> && !left && m > 8192) {   // the rows of B are independent of each other
        for (std::int64_t i = 0; i < m; i += 8192) trsm<T>(q, sd, ul, tr, dg, std::min<std::int64_t>(8192, m - i), n, alpha, A, lda, B + i, ldb);
        return;
    }
    if (!std::is_same_v<T, float> || k <= 8192) {
        bl::trsm(q, sd, ul, tr, dg, m, n, alpha, A, lda, B, ldb);
        return;
    }
    const std::int64_t k1 = (k / 2 + 255) / 256 * 256, k2 = k - k1;
    const bool lower = ul == mkl::uplo::lower, plain = tr == mkl::transpose::nontrans;
    const T* A22 = A + k1 + k1 * lda;
    const T* off = lower ? A + k1 : A + k1 * lda;   // A21 (k2 x k1) or A12 (k1 x k2)
    T* B2 = left ? B + k1 : B + k1 * ldb;
    const auto part = [&](bool first, T f) {
        trsm<T>(q, sd, ul, tr, dg, left ? (first ? k1 : k2) : m, left ? n : (first ? k1 : k2), f, first ? A : A22, lda, first ? B : B2, ldb);
    };
    const bool first = left == (lower == plain);   // which half does not depend on the other
    part(first, alpha);
    T *X = first ? B : B2, *Y = first ? B2 : B;
    const std::int64_t kx = first ? k1 : k2, ky = first ? k2 : k1;
    if (left) bl::gemm(q, tr, mkl::transpose::nontrans, ky, n, kx, T(-1), off, lda, X, ldb, alpha, Y, ldb);
    else bl::gemm(q, mkl::transpose::nontrans, tr, m, ky, kx, T(-1), X, ldb, off, lda, alpha, Y, ldb);
    part(!first, T(1));
}
#define SYCLRT_XTB_IMPL(P, T) \
    cublasStatus_t cublas##P##nrm2(cublasHandle_t h, int n, const T* x, int ix, T* r) { return nrm2(h, n, x, ix, r); } \
    cublasStatus_t cublas##P##scal(cublasHandle_t h, int n, const T* a, T* x, int ix) \
    { return blas(h, [&](sycl::queue& q) { bl::scal(q, n, scalar(h, q, a), x, ix); }); } \
    cublasStatus_t cublas##P##gemv(cublasHandle_t h, cublasOperation_t t, int m, int n, const T* a, const T* A, int lda, const T* x, int ix, const T* b, T* y, int iy) \
    { return blas(h, [&](sycl::queue& q) { gemv<T>(q, t, m, n, scalar(h, q, a), A, lda, x, ix, scalar(h, q, b), y, iy); }); } \
    cublasStatus_t cublas##P##trmv(cublasHandle_t h, cublasFillMode_t u, cublasOperation_t t, cublasDiagType_t d, int n, const T* A, int lda, T* x, int ix) \
    { return blas(h, [&](sycl::queue& q) { bl::trmv(q, up(u), tr(t), dg(d), n, A, lda, x, ix); }); } \
    cublasStatus_t cublas##P##gemm(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k, const T* a, const T* A, int lda, const T* B, int ldb, const T* b, T* C, int ldc) \
    { return blas(h, [&](sycl::queue& q) { bl::gemm(q, tr(ta), tr(tb), m, n, k, scalar(h, q, a), A, lda, B, ldb, scalar(h, q, b), C, ldc, mode<T>()); }); } \
    cublasStatus_t cublas##P##syrk(cublasHandle_t h, cublasFillMode_t u, cublasOperation_t t, int n, int k, const T* a, const T* A, int lda, const T* b, T* C, int ldc) \
    { return blas(h, [&](sycl::queue& q) { bl::syrk(q, up(u), tr(t), n, k, scalar(h, q, a), A, lda, scalar(h, q, b), C, ldc, mode<T>()); }); } \
    cublasStatus_t cublas##P##trsm(cublasHandle_t h, cublasSideMode_t s, cublasFillMode_t u, cublasOperation_t t, cublasDiagType_t d, int m, int n, const T* a, const T* A, int lda, T* B, int ldb) \
    { return blas(h, [&](sycl::queue& q) { trsm<T>(q, sd(s), up(u), tr(t), dg(d), m, n, scalar(h, q, a), A, lda, B, ldb); }); } \
    cublasStatus_t cublas##P##trmm(cublasHandle_t h, cublasSideMode_t s, cublasFillMode_t u, cublasOperation_t t, cublasDiagType_t d, int m, int n, const T* a, const T* A, int lda, const T* B, int ldb, T* C, int ldc) \
    { return blas(h, [&](sycl::queue& q) { bl::trmm(q, sd(s), up(u), tr(t), dg(d), m, n, scalar(h, q, a), A, lda, B, ldb, T(0), C, ldc); }); } \
    cusolverStatus_t cusolverDn##P##syevd_bufferSize(cusolverDnHandle_t h, cusolverEigMode_t, cublasFillMode_t, int, const T*, int, const T*, int* lw) \
    { return size(h, lw, [&](sycl::queue&) { return std::int64_t(1); }); }   /* the solver takes its own scratch */ \
    cusolverStatus_t cusolverDn##P##syevd(cusolverDnHandle_t h, cusolverEigMode_t m, cublasFillMode_t u, int n, T* A, int lda, T* W, T*, int, int* info) \
    { return syevd(h, m, u, n, n, A, lda, W, info); } \
    cusolverStatus_t cusolverDn##P##syevdx_bufferSize(cusolverDnHandle_t h, cusolverEigMode_t m, cusolverEigRange_t, cublasFillMode_t u, int n, const T* A, int lda, T, T, int, int, int*, const T* W, int* lw) \
    { return cusolverDn##P##syevd_bufferSize(h, m, u, n, A, lda, W, lw); } \
    cusolverStatus_t cusolverDn##P##syevdx(cusolverDnHandle_t h, cusolverEigMode_t m, cusolverEigRange_t r, cublasFillMode_t u, int n, T* A, int lda, T, T, int il, int iu, int* found, T* W, T*, int, int* info) \
    { \
        if (r == CUSOLVER_EIG_RANGE_V || (r == CUSOLVER_EIG_RANGE_I && il != 1)) return CUSOLVER_STATUS_NOT_SUPPORTED; \
        *found = r == CUSOLVER_EIG_RANGE_I ? iu : n; \
        return syevd(h, m, u, n, *found, A, lda, W, info); \
    }
SYCLRT_XTB_IMPL(D, double)
SYCLRT_XTB_IMPL(S, float)

cufftResult cufftPlan3d(cufftHandle* h, int nx, int ny, int nz, cufftType)
{
    try {
        Plan p;
        p.d = std::make_unique<Desc>(std::vector<std::int64_t> { nx, ny, nz });
        const std::int64_t hz = nz / 2 + 1;
        p.d->set_value(mkl::dft::config_param::PLACEMENT, mkl::dft::config_value::NOT_INPLACE);
        p.d->set_value(mkl::dft::config_param::FWD_STRIDES, std::vector<std::int64_t> { 0, std::int64_t(ny) * nz, nz, 1 });
        p.d->set_value(mkl::dft::config_param::BWD_STRIDES, std::vector<std::int64_t> { 0, ny * hz, hz, 1 });
        std::lock_guard<std::mutex> l(g_mtx);
        *h = g_next++;
        g_plans[*h] = std::move(p);
        return CUFFT_SUCCESS;
    } catch (const std::exception& e) {
        syclrt::set_error(cudaErrorUnknown, e.what());
        return CUFFT_EXEC_FAILED;
    }
}
cufftResult cufftSetStream(cufftHandle h, cudaStream_t s)
{
    std::lock_guard<std::mutex> l(g_mtx);
    g_plans.at(h).stream = s;
    if (s) g_plans.at(h).queue = s == cudaStreamLegacy ? syclrt::queue_for(nullptr) : syclrt::queue_for(s);
    g_plans.at(h).committed = false;
    return CUFFT_SUCCESS;
}
cufftResult cufftExecD2Z(cufftHandle h, double* in, cufftDoubleComplex* out)
{
    return fft(h, [&](Desc& d) { mkl::dft::compute_forward<Desc, double, std::complex<double>>(d, in, reinterpret_cast<std::complex<double>*>(out)); });
}
cufftResult cufftExecZ2D(cufftHandle h, cufftDoubleComplex* in, double* out)
{
    return fft(h, [&](Desc& d) { mkl::dft::compute_backward<Desc, std::complex<double>, double>(d, reinterpret_cast<std::complex<double>*>(in), out); });
}
cufftResult cufftDestroy(cufftHandle h)
{
    std::lock_guard<std::mutex> l(g_mtx);
    auto it = g_plans.find(h);
    if (it == g_plans.end()) return CUFFT_EXEC_FAILED;
    if (it->second.queue) it->second.queue->wait();   // the caller may have destroyed the stream already
    g_plans.erase(it);
    return CUFFT_SUCCESS;
}

cublasStatus_t cublasDgemmStridedBatched(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k, const double* a, const double* A, int lda,
    long long sa, const double* B, int ldb, long long sb, const double* b, double* C, int ldc, long long sc, int batch)
{
    return blas(h, [&](sycl::queue& q) { bl::gemm_batch(q, tr(ta), tr(tb), m, n, k, scalar(h, q, a), A, lda, sa, B, ldb, sb, scalar(h, q, b), C, ldc, sc, batch); });
}
cublasStatus_t cublasDsyr2k(cublasHandle_t h, cublasFillMode_t u, cublasOperation_t t, int n, int k, const double* a, const double* A, int lda, const double* B, int ldb, const double* b, double* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) { bl::syr2k(q, up(u), tr(t), n, k, scalar(h, q, a), A, lda, B, ldb, scalar(h, q, b), C, ldc); });
}
cublasStatus_t cublasDger(cublasHandle_t h, int m, int n, const double* a, const double* x, int ix, const double* y, int iy, double* A, int lda)
{
    return blas(h, [&](sycl::queue& q) { bl::ger(q, m, n, scalar(h, q, a), x, ix, y, iy, A, lda); });
}
cublasStatus_t syclrtDgemmtUpper(cublasHandle_t h, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::gemmtr(q, mkl::uplo::upper, mkl::transpose::trans, mkl::transpose::nontrans, n, k, 1.0, A, lda, B, ldb, 0.0, C, ldc);
    });
}
cublasStatus_t syclrtDgemmtLowerNT(cublasHandle_t h, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::gemmtr(q, mkl::uplo::lower, mkl::transpose::nontrans, mkl::transpose::trans, n, k, 1.0, A, lda, B, ldb, 0.0, C, ldc);
    });
}
cublasStatus_t syclrtSsyr2kLower(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::syr2k(q, mkl::uplo::lower, mkl::transpose::nontrans, n, k, 1.0f, A, lda, B, ldb, 0.0f, C, ldc, mode<float>());
    });
}
cublasStatus_t syclrtSgemmtLowerNT(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::gemmtr(q, mkl::uplo::lower, mkl::transpose::nontrans, mkl::transpose::trans, n, k, 1.0f, A, lda, B, ldb, 0.0f, C, ldc, mode<float>());
    });
}
cublasStatus_t syclrtSgemmtUpperTN(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{
    return blas(h, [&](sycl::queue& q) {
        bl::gemmtr(q, mkl::uplo::upper, mkl::transpose::trans, mkl::transpose::nontrans, n, k, 1.0f, A, lda, B, ldb, 0.0f, C, ldc, mode<float>());
    });
}
SyclrtParts::SyclrtParts(int parts) : m_before(g_parts) { g_parts = parts; }
SyclrtParts::~SyclrtParts() { g_parts = m_before; }
void SyclrtParts::set(int parts) { g_parts = parts; }
int syclrtHostThreads() { return hostThreads(); }
void syclrtSetHostThreads(int n) { g_hostThreads.store(n); }
int syclrtHostLimit() { return hostLimit(); }
