/*
 * <Host share of the matrix-free GFN-FF Phase-2 EEQ product on a GPU run.>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026).
 */
#include "eeq_matvec_host.h"
#include "../coulomb_farfield.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <thread>
#include <vector>

namespace {

// Pairs (i, j) with row0 <= i < N and j <= i, each formed once: a_ij x_j goes to row i, a_ij x_i to row j.
// a_ij = erf(r / sqrt(alpha_i + alpha_j)) / r, a_ii = gam_i + sqrt(2/pi) / sqrt(alpha_i), as in k_eeq_build_matrix;
// for r^2 >= 42.25 (alpha_i + alpha_j) the erf is 1. Real = precision of the matrix element, sums are FP64.
template <class Real>
void chunkProduct(int i_begin, int i_end, const double* cx, const double* cy, const double* cz, const double* alpha,
                  const double* gam, double cutoff_sq, const double* v, double* y)
{
    constexpr int kBlock = 512;
    constexpr double kTsqrt2pi = 0.797884560802866;
    const Real cut = static_cast<Real>(cutoff_sq);
    Real a[kBlock], r2[kBlock];
    for (int i = i_begin; i < i_end; ++i) {
        const double xi = cx[i], yi = cy[i], zi = cz[i], vi = v[i];
        const Real ai = static_cast<Real>(alpha[i]);
        double row = (gam[i] + kTsqrt2pi / std::sqrt(alpha[i])) * vi;
        for (int j0 = 0; j0 < i; j0 += kBlock) {
            const int n = std::min(kBlock, i - j0);
            int near = 0;
#pragma omp simd reduction(+ : near)
            for (int k = 0; k < n; ++k) {
                const Real dx = static_cast<Real>(xi - cx[j0 + k]);
                const Real dy = static_cast<Real>(yi - cy[j0 + k]);
                const Real dz = static_cast<Real>(zi - cz[j0 + k]);
                const Real d2 = dx * dx + dy * dy + dz * dz;
                r2[k] = d2;
                a[k] = Real(1) / std::sqrt(d2);
                near += d2 < Real(curcuma_coulomb_farfield::kX2) * (ai + static_cast<Real>(alpha[j0 + k])) ? 1 : 0;
            }
            if (near > 0)
                for (int k = 0; k < n; ++k) {
                    const Real s = ai + static_cast<Real>(alpha[j0 + k]);
                    if (r2[k] < Real(curcuma_coulomb_farfield::kX2) * s) a[k] *= std::erf(r2[k] * a[k] / std::sqrt(s));
                }
            if (cut > Real(0))
                for (int k = 0; k < n; ++k)
                    if (r2[k] > cut) a[k] = Real(0);
            double acc = 0.0;
#pragma omp simd reduction(+ : acc)
            for (int k = 0; k < n; ++k) {
                const double e = static_cast<double>(a[k]);
                acc += e * v[j0 + k];
                y[j0 + k] += e * vi;
            }
            row += acc;
        }
        y[i] += row;
    }
}

} // namespace

void eeqHostTileRowsMatvec(int N, int row0, const double* cx, const double* cy, const double* cz, const double* alpha,
                           const double* gam, double cutoff_sq, const double* v, double* out, int threads,
                           bool single_precision)
{
    // Fixed number of chunks with equal pair counts, each with its own output vector, added in chunk order:
    // the result does not depend on the number of threads or on scheduling.
    constexpr int kChunks = 96;
    int bound[kChunks + 1];
    const double lo = static_cast<double>(row0) * row0, hi = static_cast<double>(N) * N;
    for (int c = 0; c <= kChunks; ++c)
        bound[c] = std::clamp(static_cast<int>(std::lround(std::sqrt(lo + (hi - lo) * c / kChunks))), row0, N);
    bound[0] = row0;
    bound[kChunks] = N;
    static thread_local std::vector<double> part;
    part.resize(static_cast<size_t>(kChunks) * N);
    double* P = part.data();
    // std::thread, not OpenMP: this translation unit lives in the CUDA plugin, where the OpenMP pragmas ran serially.
    auto parallel = [threads](int items, auto&& work) {
        std::atomic<int> next(0);
        auto loop = [&] {
            for (int c = next++; c < items; c = next++) work(c);
        };
        std::vector<std::thread> pool;
        for (int t = 1; t < threads; ++t) pool.emplace_back(loop);
        loop();
        for (auto& t : pool) t.join();
    };
    parallel(kChunks, [&](int c) {
        double* y = P + static_cast<size_t>(c) * N;
        std::fill(y, y + bound[c + 1], 0.0);
        if (single_precision)
            chunkProduct<float>(bound[c], bound[c + 1], cx, cy, cz, alpha, gam, cutoff_sq, v, y);
        else
            chunkProduct<double>(bound[c], bound[c + 1], cx, cy, cz, alpha, gam, cutoff_sq, v, y);
    });
    constexpr int kSlice = 4096;
    parallel((N + kSlice - 1) / kSlice, [&](int b) {
        const int i_end = std::min(N, (b + 1) * kSlice);
        for (int i = b * kSlice; i < i_end; ++i) {
            double s = 0.0;
            for (int c = 0; c < kChunks; ++c)
                if (i < bound[c + 1]) s += P[static_cast<size_t>(c) * N + i];
            out[i] = s;
        }
    });
}
