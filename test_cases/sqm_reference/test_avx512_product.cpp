/*
 * <Test: own AVX-512 matrix products against plain loops>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026). FP64, FP32 and bf16, all transpositions, upper triangle only, C += alpha A B, sizes around the panel and
 * block limits, one and four threads. Elements outside the requested part and behind the matrix must stay untouched.
 * On a processor without the instructions nothing is tested (message, exit code 0).
 */
#include "src/core/energy_calculators/qm_methods/avx512_tridiagonal.h"

#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <thread>
#include <vector>

using namespace curcuma::avx512;

template <class K> int check(const char* name, double limit)
{
    using R = typename Packed<K>::Real;
    if (!available<K>()) { std::printf("%s: not available on this processor\n", name); return 0; }
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> u(0.1, 1.0);   // one sign: no cancellation, the relative error of an element is meaningful
    const int sizes[][3] = { { 1, 1, 1 }, { 47, 3, 9 }, { 48, 2, 8 }, { 49, 257, 7 }, { 97, 513, 1 }, { 150, 1025, 33 }, { 130, 70, 130 }, { 400, 33, 90 }, { 130, 130, 70 }, { 1100, 1100, 9 }, { 60, 300, 300 }, { 300, 300, 300 } };
    int failed = 0, done = 0;
    double worst = 0.0;
    for (const auto& s : sizes)
        for (int mode = 0; mode < 288; ++mode) {   // op(A) triangular from 32 on, op(B) from 96 on, only if square
            const Shape shapes[] = { Shape::Full, Shape::Upper, Shape::Lower }, shape = shapes[mode / 32 % 3], shapeB = shapes[mode / 96];
            if ((shape != Shape::Full && s[0] != s[1]) || (shapeB != Shape::Full && s[1] != s[2])) continue;
            const bool ta = mode & 1, tb = mode & 2, upper = mode & 4, add = mode & 8;
            const int threads = mode & 16 ? 4 : 1, m = s[0], k = s[1], n = s[2], lda = (ta ? k : m) + 3, ldb = (tb ? n : k) + 5, ldc = m + 2;
            const R alpha = add ? R(0.5) : R(1);
            const auto run = [&](const std::function<void(int, int)>& f) {
                std::vector<std::thread> pool;
                for (int i = 1; i < threads; ++i) pool.emplace_back(f, i, threads);
                f(0, threads);
                for (auto& t : pool) t.join();
            };
            std::vector<R> A(static_cast<std::size_t>(lda) * (ta ? m : k)), B(static_cast<std::size_t>(ldb) * (tb ? k : n)), C(static_cast<std::size_t>(ldc) * n, R(2));
            for (auto& x : A) x = static_cast<R>(u(gen));
            for (auto& x : B) x = static_cast<R>(u(gen));
            for (int i = 0; i < m && shape != Shape::Full; ++i)
                for (int l = 0; l < k; ++l)
                    if (shape == Shape::Upper ? l < i : l > i) A[ta ? l + i * lda : i + l * lda] = R(0);
            for (int l = 0; l < k && shapeB != Shape::Full; ++l)
                for (int j = 0; j < n; ++j)
                    if (shapeB == Shape::Upper ? j < l : j > l) B[tb ? j + l * ldb : l + j * ldb] = R(0);
            Packed<K> p;
            bool ok = p.set(A.data(), lda, ta, m, k, run) && p.multiply(B.data(), ldb, tb, n, C.data(), ldc, run, upper, alpha, add, shape, shapeB);
            for (int j = 0; j < n && ok; ++j) {
                for (int i = 0; i < m; ++i) {
                    if (upper && i > j) continue;
                    double sum = 0.0;
                    for (int l = 0; l < k; ++l) sum += static_cast<double>(ta ? A[l + i * lda] : A[i + l * lda]) * static_cast<double>(tb ? B[j + l * ldb] : B[l + j * ldb]);
                    const double want = alpha * sum + (add ? 2.0 : 0.0), e = want == 0.0 ? std::fabs(C[i + j * ldc]) : std::fabs(C[i + j * ldc] - want) / want;
                    worst = std::max(worst, e);
                    ok = ok && e < limit;
                }
                for (int i = m; i < ldc; ++i) ok = ok && C[i + j * ldc] == R(2);
            }
            ++done;
            if (!ok) { ++failed; std::printf("%s: %d x %d x %d mode %d wrong\n", name, m, k, n, mode); }
        }
    std::printf("%s: %d cases, %d failed, largest relative error %.1e\n", name, done, failed, worst);
    return failed;
}

/// Q T Q^T against the matrix, Q from the reflectors. Sizes around the panel width and the groups of eight columns.
template <class T> int checkTridiagonal(const char* name, double limit)
{
#ifdef CURCUMA_AVX512_KERNEL
    if (!available<T>()) { std::printf("%s tridiagonal: not available on this processor\n", name); return 0; }
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    int failed = 0, done = 0;
    double worst = 0.0;
    for (const int n : { 1, 2, 3, 7, 8, 9, 31, 32, 33, 34, 65, 100, 257 })
        for (const int threads : { 1, 3, 8 }) {
#ifdef _OPENMP
            omp_set_num_threads(threads);
#endif
            const int lda = paddedRows<T>(n);
            Buffer store;
            T* A = static_cast<T*>(store.get(sizeof(T) * static_cast<std::size_t>(lda) * n));
            std::vector<double> M(static_cast<std::size_t>(n) * n), R(M.size(), 0.0);
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) A[i + j * lda] = T(1000);   // the lower triangle must not be read
            for (int j = 0; j < n; ++j)
                for (int i = 0; i <= j; ++i) { const T v = static_cast<T>(u(gen)); A[i + j * lda] = v; M[i + j * n] = M[j + i * n] = v; }
            std::vector<T> d(n), e(n), tau(n);
            bool ok = reduceToTridiagonal(n, A, lda, d.data(), e.data(), tau.data());
            for (int i = 0; i < n; ++i) { R[i + i * n] = d[i]; if (i + 1 < n) R[i + (i + 1) * n] = R[i + 1 + i * n] = e[i]; }
            std::vector<double> v(n), w(n);
            for (int c = n - 2; c >= 0; --c)   // R <- H R H
                for (int side = 0; side < 2; ++side) {
                    for (int i = 0; i < n; ++i) v[i] = i <= c ? 0.0 : i == c + 1 ? 1.0 : A[i + c * lda];
                    for (int j = 0; j < n; ++j) { w[j] = 0.0; for (int i = c + 1; i < n; ++i) w[j] += (side ? R[j + i * n] : R[i + j * n]) * v[i]; }
                    for (int j = 0; j < n; ++j) for (int i = c + 1; i < n; ++i) (side ? R[j + i * n] : R[i + j * n]) -= tau[c] * v[i] * w[j];
                }
            for (std::size_t i = 0; i < M.size(); ++i) { const double err = std::fabs(R[i] - M[i]); worst = std::max(worst, err); ok = ok && err < limit; }
            ++done;
            if (!ok) { ++failed; std::printf("%s tridiagonal: n %d, %d threads wrong\n", name, n, threads); }
        }
    std::printf("%s tridiagonal: %d cases, %d failed, largest error %.1e\n", name, done, failed, worst);
    return failed;
#else
    return 0;
#endif
}

int main()
{
    // bf16: 2^-8 per factor in the worst case
    return check<double>("FP64", 1.0e-13) + check<float>("FP32", 2.0e-5) + check<BF16>("bf16", 8.0e-3) + checkTridiagonal<double>("FP64", 1.0e-12) + checkTridiagonal<float>("FP32", 1.0e-3) ? 1 : 0;
}
