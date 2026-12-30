/*
 * < Native QM on Intel GPUs: one translation unit per CUDA source >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): compiled once per file of qm_methods/cuda/qm_gpu_*.cu, rewritten by scripts/cuda2sycl.py;
 * QM_SYCL_FILE is the rewritten file. Entry points curcuma_sycl_create_qm_*, namespaces qmgpu_sycl*. docs/QM_SYCL.md
 */
#include "syclrt.h"
#include "syclrt_mkl.h"

// CUDA device functions without a prefix that the device <cmath> does not have in the global namespace
static inline int min(int a, int b) { return a < b ? a : b; }
static inline int max(int a, int b) { return a > b ? a : b; }
static inline long long min(long long a, long long b) { return a < b ? a : b; }
static inline long long max(long long a, long long b) { return a > b ? a : b; }
static inline double min(double a, double b) { return sycl::fmin(a, b); }
static inline double max(double a, double b) { return sycl::fmax(a, b); }
using std::isfinite;


#include QM_SYCL_FILE
