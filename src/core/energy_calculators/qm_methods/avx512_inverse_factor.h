/*
 * <Inverse Cholesky factor of a dense matrix in one pass, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). S = L L^T, wanted is X = L^-1 only. Elimination on S and on the unit matrix at the same time, by blocks k:
 *   S_kk = L_kk L_kk^T                       LAPACK, one thread
 *   [X_k. | U_k.] = L_kk^-1 [X_k. | S_k.]    row block k, U = L^T
 *   X_i. = X_i. - U_ki^T X_k.                rows below, columns up to block k
 *   S_ij = S_ij - U_ki^T U_kj                k < i <= j
 * U_k. is not needed again, so the rest of S (upper triangle) and X (lower triangle) share one matrix. 2/3 n^3 operations in two products
 * with the same left factor instead of a factorisation (n^3 / 3), a copy and a triangular inversion (n^3 / 3).
 */
#pragma once

#include "avx512_product.h"

#include <algorithm>
#include <cstring>
#include <vector>

#ifdef CURCUMA_AVX512_KERNEL
extern "C" {
void dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
void dtrtri_(const char* uplo, const char* diag, const int* n, double* a, const int* lda, int* info);
}

namespace curcuma::avx512 {

/// A (n x n, column-major, upper triangle read) becomes L^-1 with zeros above the diagonal. run(f) calls f(tid, nth) on every thread, the
/// LAPACK calls between the parallel parts must be serial (caller). false: not positive definite or no memory, A is destroyed.
template <class Run> bool inverseFactor(int n, double* A, Run&& run)
{
    constexpr int nb = 96;   // whole tiles of the product: what it writes below the diagonal stays inside the diagonal blocks
    using P = Packed<double>;
    static_assert(nb % P::MR == 0 && nb % P::NR == 0);
    const auto at = [&](int i, int j) { return A + i + static_cast<std::size_t>(j) * n; };
    run([&](int tid, int nth) { for (int j = tid; j < n; j += nth) std::fill(at(0, j) + j + 1, at(0, j) + n, 0.0); });
    std::vector<double> D(nb * nb);
    Buffer rowbuf;
    double* R = static_cast<double*>(rowbuf.get(sizeof(double) * nb * static_cast<std::size_t>(n)));
    if (!R) return false;
    P diag, left;
    for (int k = 0; k < n; k += nb) {
        const int b = std::min(nb, n - k), next = k + b, rest = n - next;
        std::fill(D.begin(), D.end(), 0.0);
        for (int j = 0; j < b; ++j) std::copy(at(k, k + j), at(k, k + j) + j + 1, D.data() + j * b);
        int info = 0;
        dpotrf_("U", &b, D.data(), &b, &info);
        if (info == 0) dtrtri_("U", "N", &b, D.data(), &b, &info);
        if (info != 0) return false;
        if (!diag.set(D.data(), b, true, b, b, [](auto&& f) { f(0, 1); })) return false;
        for (int j = 0; j < b; ++j) std::memset(at(k, k + j), 0, sizeof(double) * b);   // the block of X is the unit matrix so far
        for (int j = 0; j < b; ++j) *at(k + j, k + j) = 1.0;
        if (!diag.multiply(at(k, 0), n, false, n, R, b, run)) return false;
        run([&](int tid, int nth) {
            for (int j = tid; j < n; j += nth) {
                if (j < next) std::copy(R + static_cast<std::size_t>(j) * b, R + static_cast<std::size_t>(j) * b + b, at(k, j));
                else std::memset(at(k, j), 0, sizeof(double) * b);
            }
        });
        if (rest == 0) break;
        const double* U = R + static_cast<std::size_t>(next) * b;
        if (!left.set(U, b, true, rest, b, run)
            || !left.multiply(R, b, false, next, at(next, 0), n, run, false, -1.0, true)
            || !left.multiply(U, b, false, rest, at(next, next), n, run, true, -1.0, true)) return false;
    }
    return true;
}
} // namespace curcuma::avx512
#endif
