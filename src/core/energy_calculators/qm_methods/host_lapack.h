/*
 * < LAPACK of the executable for GPU plugins >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): a plugin may link another LAPACK with other integers (libcurcuma_sycl.so: 64 bit), so it
 * calls the one of the executable through these functions. All return false without LAPACK (no USE_BLAS / USE_MKL) or when it fails.
 */
#pragma once

#include <cstddef>
#include <new>

namespace curcuma::hostlapack {

/// 64-byte aligned memory for std::vector: the last bits of MKL's ssyevd depend on the alignment of its arrays.
template <class T> struct Aligned {
    using value_type = T;
    Aligned() = default;
    template <class U> Aligned(const Aligned<U>&) {}
    T* allocate(std::size_t n) { return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(64))); }
    void deallocate(T* p, std::size_t) { ::operator delete(p, std::align_val_t(64)); }
    template <class U> void construct(U*) noexcept {}   // no zero fill: work space and buffers that are overwritten
    template <class U> bool operator==(const Aligned<U>&) const { return true; }
    template <class U> bool operator!=(const Aligned<U>&) const { return false; }
};

bool available();

/// A Z = Z diag(w), lower triangle of A (n x n, column major); eigenvectors to A, ascending eigenvalues to w (dsyevd / ssyevd).
bool syevd(int n, double* A, double* w, int threads);
bool syevd(int n, float* A, float* w, int threads);

/// Cholesky factor of A in its lower or upper triangle, the other one is left alone (dpotrf / spotrf). info: LAPACK value.
bool potrf(bool lower, int n, double* A, int* info, int threads);
bool potrf(bool lower, int n, float* A, int* info, int threads);

/// Tridiagonal matrix with diagonal d and off-diagonal e: eigenvalues to d, eigenvectors to Z (n x n), dstedc / sstedc.
bool stedc(int n, double* d, double* e, double* Z, int threads);
bool stedc(int n, float* d, float* e, float* Z, int threads);

} // namespace curcuma::hostlapack
