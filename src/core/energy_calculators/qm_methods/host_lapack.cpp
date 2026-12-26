/*
 * < LAPACK of the executable for GPU plugins >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): see host_lapack.h.
 */
#include "host_lapack.h"

#if defined(EIGEN_USE_BLAS) || defined(USE_BLAS) || defined(USE_MKL)

#include "xtb_native.h"   // MklThreadScope

#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a, const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void ssyevd_(const char* jobz, const char* uplo, const int* n, float* a, const int* lda, float* w, float* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dstedc_(const char* compz, const int* n, double* d, double* e, double* z, const int* ldz, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void sstedc_(const char* compz, const int* n, float* d, float* e, float* z, const int* ldz, float* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
void spotrf_(const char* uplo, const int* n, float* a, const int* lda, int* info);
}

namespace {
constexpr int kMaxN = 32000;   // 2 n^2 of the workspace must fit into int

template <class T, class F> bool runSyevd(int n, T* A, T* w, int threads, F f)
{
    if (n < 1 || n > kMaxN) return false;
    curcuma::xtb::MklThreadScope scope(threads);
    int lwork = -1, liwork = -1, info = 0, iq = 0;
    T q = 0;
    f("V", "L", &n, A, &n, w, &q, &lwork, &iq, &liwork, &info);
    if (info != 0) return false;
    lwork = 1 + 6 * n + 2 * n * n;   // the queried size loses digits in FP32
    liwork = iq > 3 + 5 * n ? iq : 3 + 5 * n;
    std::vector<T, curcuma::hostlapack::Aligned<T>> work(lwork);
    std::vector<int> iwork(liwork);
    f("V", "L", &n, A, &n, w, work.data(), &lwork, iwork.data(), &liwork, &info);
    return info == 0;
}
template <class T, class F> bool runStedc(int n, T* d, T* e, T* Z, int threads, F f)
{
    if (n < 1 || n > kMaxN) return false;
    curcuma::xtb::MklThreadScope scope(threads);
    int lwork = 1 + 4 * n + n * n, liwork = 3 + 5 * n, info = 0;
    std::vector<T, curcuma::hostlapack::Aligned<T>> work(lwork);
    std::vector<int> iwork(liwork);
    f("I", &n, d, e, Z, &n, work.data(), &lwork, iwork.data(), &liwork, &info);
    return info == 0;
}
template <class T, class F> bool runPotrf(bool lower, int n, T* A, int* info, int threads, F f)
{
    if (n < 1 || n > kMaxN) return false;
    curcuma::xtb::MklThreadScope scope(threads);
    f(lower ? "L" : "U", &n, A, &n, info);
    return true;
}
} // namespace

namespace curcuma::hostlapack {
bool available() { return true; }
bool potrf(bool lower, int n, double* A, int* info, int threads) { return runPotrf(lower, n, A, info, threads, dpotrf_); }
bool potrf(bool lower, int n, float* A, int* info, int threads) { return runPotrf(lower, n, A, info, threads, spotrf_); }
bool syevd(int n, double* A, double* w, int threads) { return runSyevd(n, A, w, threads, dsyevd_); }
bool syevd(int n, float* A, float* w, int threads) { return runSyevd(n, A, w, threads, ssyevd_); }
bool stedc(int n, double* d, double* e, double* Z, int threads) { return runStedc(n, d, e, Z, threads, dstedc_); }
bool stedc(int n, float* d, float* e, float* Z, int threads) { return runStedc(n, d, e, Z, threads, sstedc_); }
} // namespace curcuma::hostlapack

#else

namespace curcuma::hostlapack {
bool available() { return false; }
bool potrf(bool, int, double*, int*, int) { return false; }
bool potrf(bool, int, float*, int*, int) { return false; }
bool syevd(int, double*, double*, int) { return false; }
bool syevd(int, float*, float*, int) { return false; }
bool stedc(int, double*, double*, double*, int) { return false; }
bool stedc(int, float*, float*, float*, int) { return false; }
} // namespace curcuma::hostlapack

#endif
