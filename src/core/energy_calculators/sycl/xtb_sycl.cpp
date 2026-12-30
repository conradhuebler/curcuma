/*
 * < gfn1/gfn2 on Intel GPUs: kernels and device context >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the CUDA sources of qm_methods/cuda, rewritten by scripts/cuda2sycl.py at build time.
 */
#include "xtb_sycl_names.h"

#include "syclrt.h"
#include "syclrt_mkl.h"

// CUDA device functions without a prefix that the device <cmath> does not have in the global namespace
static inline int min(int a, int b) { return a < b ? a : b; }
static inline int max(int a, int b) { return a > b ? a : b; }
static inline double min(double a, double b) { return sycl::fmin(a, b); }
static inline double max(double a, double b) { return sycl::fmax(a, b); }
using std::isfinite;

#include "xtb_gpu_context.cu.h"
