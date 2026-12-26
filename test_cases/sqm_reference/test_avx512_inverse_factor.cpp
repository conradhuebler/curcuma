/*
 * <Inverse Cholesky factor in one pass (avx512_inverse_factor.h)>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * X = L^-1 of S = L L^T: lower triangle, positive diagonal, X S X^T = 1 (these three make it unique), the same bits in every run; an
 * indefinite matrix is refused in the first, a middle and the last block. Sizes around the block length (96) and the tiles (24 x 8).
 *
 * Claude Generated (Dec 2026). GPL-3.0.
 */

#include "src/core/energy_calculators/qm_methods/avx512_inverse_factor.h"
#include "src/core/energy_calculators/qm_methods/xtb_native.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdio>
#ifdef _OPENMP
#include <omp.h>
#endif

int main()
{
#ifdef CURCUMA_AVX512_KERNEL
    if (!curcuma::avx512::available<double>()) { std::printf("processor without the kernels, skipped\n"); return 0; }
    using Mat = Eigen::MatrixXd;
    curcuma::xtb::MklThreadScope threads(3);
    const auto run = [](auto&& f) {
#ifdef _OPENMP
#pragma omp parallel
        f(omp_get_thread_num(), omp_get_num_threads());
#else
        f(0, 1);
#endif
    };
    bool ok = true;
    for (const int n : { 1, 2, 23, 95, 96, 97, 120, 191, 192, 193, 215, 401, 700 }) {
        Mat S(n, n);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) S(i, j) = 0.5 * std::exp(-0.03 * std::abs(i - j)) * (1 + 0.2 * std::cos(0.7 * i)) * (1 + 0.2 * std::cos(0.7 * j)) + (i == j ? 0.1 : 0.0);
        Mat X = S, Y = S;
        Y.triangularView<Eigen::StrictlyLower>().setConstant(std::nan(""));   // not read
        const bool made = curcuma::avx512::inverseFactor(n, X.data(), run) && curcuma::avx512::inverseFactor(n, Y.data(), run);
        const double unit = (X * S * X.transpose() - Mat::Identity(n, n)).cwiseAbs().maxCoeff();
        const double above = Mat(X.triangularView<Eigen::StrictlyUpper>()).cwiseAbs().maxCoeff();
        const bool good = made && X == Y && above == 0.0 && X.diagonal().minCoeff() > 0.0 && unit < 1.0e-13;
        std::printf("n %4d: X S X^T - 1 %.1e %s\n", n, unit, good ? "ok" : "WRONG");
        ok = ok && good;
    }
    for (const int at : { 5, 150, 299 }) {
        Mat S = Mat::Identity(300, 300);
        S(at, at) = -1.0;
        if (curcuma::avx512::inverseFactor(300, S.data(), run)) { std::printf("indefinite matrix accepted (%d)\n", at); ok = false; }
    }
    return ok ? 0 : 1;
#else
    return 0;
#endif
}
