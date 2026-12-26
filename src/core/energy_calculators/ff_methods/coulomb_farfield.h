/*
 * Far-field threshold of the erf-damped Coulomb pair E = q_i q_j erf(g r)/r, g = 1/sqrt(alp_i + alp_j), one value for the
 * CPU (ff_workspace_gfnff.cpp, eeq_solver.cpp, coulomb_pair_simd.h), CUDA and ROCm kernels.
 * Claude Generated (Dec 19, 2026). Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * For g r >= 6.5 (tested as r^2 >= 42.25 (alp_i + alp_j), no sqrt, erf or exp) erf is exactly 1.0 in FP64 (std::erf,
 * portable_erf, CUDA erf from x = 5.9007, HIP erf from 6.0) and the dropped Gaussian exp(-42.25) = 4.4e-19 is below half an
 * ulp of the force, so the shortcut is exact up to rounding. The GPU kernels used 6.0 (exp(-36) = 2.3e-16, about one ulp)
 * until Dec 19, 2026. Pure constexpr header: included by .cu and .hip files.
 */
#pragma once

namespace curcuma_coulomb_farfield {
inline constexpr double kGammaR = 6.5;
inline constexpr double kX2 = kGammaR * kGammaR;   // 42.25
}
