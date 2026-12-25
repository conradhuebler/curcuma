/*
 * <Test: own AVX-512 matrix products against plain loops>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026). FP64, FP32 and bf16, all transpositions, upper triangle only, C += alpha A B, sizes around the panel and
 * block limits, one and four threads. Elements outside the requested part and behind the matrix must stay untouched.
 * On a processor without the instructions nothing is tested (message, exit code 0).
 */
#include "src/core/energy_calculators/qm_methods/avx512_product.h"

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
    const int sizes[][3] = { { 1, 1, 1 }, { 47, 3, 9 }, { 48, 2, 8 }, { 49, 257, 7 }, { 97, 513, 1 }, { 150, 1025, 33 }, { 130, 70, 130 }, { 400, 33, 90 }, { 130, 130, 70 }, { 1100, 1100, 9 } };
    int failed = 0, done = 0;
    double worst = 0.0;
    for (const auto& s : sizes)
        for (int mode = 0; mode < (s[0] == s[1] ? 96 : 32); ++mode) {   // from 32 on op(A) triangular
            const Shape shape = mode < 32 ? Shape::Full : mode < 64 ? Shape::Upper : Shape::Lower;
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
            Packed<K> p;
            bool ok = p.set(A.data(), lda, ta, m, k, run) && p.multiply(B.data(), ldb, tb, n, C.data(), ldc, run, upper, alpha, add, shape);
            for (int j = 0; j < n && ok; ++j) {
                for (int i = 0; i < m; ++i) {
                    if (upper && i > j) continue;
                    double sum = 0.0;
                    for (int l = 0; l < k; ++l) sum += static_cast<double>(ta ? A[l + i * lda] : A[i + l * lda]) * static_cast<double>(tb ? B[j + l * ldb] : B[l + j * ldb]);
                    const double want = alpha * sum + (add ? 2.0 : 0.0), e = std::fabs(C[i + j * ldc] - want) / want;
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

int main()
{
    // bf16: 2^-8 per factor in the worst case
    return check<double>("FP64", 1.0e-13) + check<float>("FP32", 2.0e-5) + check<BF16>("bf16", 8.0e-3) ? 1 : 0;
}
