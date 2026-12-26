/*
 * <Test of the divide and conquer for symmetric tridiagonal matrices, avx512_divide_conquer.h>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Residual T Z - Z e, Z^T Z - 1, order of the eigenvalues and their sum (trace of T), for 0 to 3 levels
 * of merges, all and some eigenvectors, and matrices with little and with much deflation (equal eigenvalues, zero couplings).
 */
#include "src/core/energy_calculators/qm_methods/avx512_divide_conquer.h"

#include <cstdio>
#include <random>

#ifdef CURCUMA_AVX512_KERNEL
using namespace curcuma::avx512;

template <class T> int check(const char* name, double limit)
{
    if (!available<T>()) { std::printf("%s: not available on this processor\n", name); return 0; }
    std::mt19937 gen(5);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    int failed = 0, done = 0;
    double worst = 0.0;
    DivideConquer<T> dc;   // one object for all sizes, as in the SCF
    for (const int n : { 1, 2, 3, 17, 99, 100, 101, 200, 333, 400, 601 })
        for (const int kind : { 0, 1, 2, 3 })   // random; 2 on the diagonal, 1 beside it; weak and zero couplings; diagonal
            for (const int threads : { 1, 3, 8 }) {
#ifdef _OPENMP
                omp_set_num_threads(threads);
#endif
                std::vector<T> d0(n), e(n, T(0));
                for (int i = 0; i < n; ++i) d0[i] = static_cast<T>(kind == 0 ? u(gen) : kind == 1 ? 2.0 : i % 5);
                for (int i = 0; i + 1 < n; ++i) e[i] = static_cast<T>(kind == 0 ? u(gen) : kind == 1 ? 1.0 : kind == 2 ? (i % 7 ? 1.0e-3 * u(gen) : 0.0) : 0.0);
                for (const int want : { n, n / 2 + 1 }) {
                    const std::size_t rows = n;
                    std::vector<T> d = d0, Q(rows * n, T(7)), Z(rows * want);
                    bool ok = dc.solve(n, d.data(), e.data(), want, Q.data(), Z.data());
                    double err = 0.0, trace = 0.0;
                    for (int i = 0; i < n; ++i) { trace += static_cast<double>(d[i]) - d0[i]; ok = ok && (i == 0 || d[i] >= d[i - 1]); }
                    err = std::fabs(trace) / n;
                    for (int j = 0; j < want; ++j) {
                        const T* z = Z.data() + rows * j;
                        for (int i = 0; i < n; ++i) {
                            double r = (static_cast<double>(d0[i]) - d[j]) * z[i];
                            if (i > 0) r += static_cast<double>(e[i - 1]) * z[i - 1];
                            if (i + 1 < n) r += static_cast<double>(e[i]) * z[i + 1];
                            err = std::max(err, std::fabs(r));
                        }
                        for (int k = 0; k <= j; ++k) {
                            double o = k == j ? -1.0 : 0.0;
                            for (int i = 0; i < n; ++i) o += static_cast<double>(z[i]) * Z[i + rows * k];
                            err = std::max(err, std::fabs(o));
                        }
                    }
                    worst = std::max(worst, err);
                    ++done;
                    if (!ok || !(err < limit)) { ++failed; std::printf("%s: n %d, matrix %d, %d threads, %d vectors wrong (%.1e)\n", name, n, kind, threads, want, err); }
                }
            }
    std::printf("%s: %d cases, %d failed, largest error %.1e\n", name, done, failed, worst);
    return failed;
}
int main() { return check<double>("FP64", 1.0e-12) + check<float>("FP32", 1.0e-4) ? 1 : 0; }
#else
int main() { std::puts("no AVX-512 kernel in this build"); return 0; }
#endif
