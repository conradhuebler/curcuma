/*
 * < GFN-FF device code of the SYCL backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the CUDA sources in one translation unit, each rewritten by scripts/cuda2sycl.py at build time
 * (CMakeLists.txt, USE_SYCL). One unit because kernels and their launches are spread over the files.
 */
#include "gfnff_sycl_names.h"

#include "src/core/energy_calculators/ff_methods/cuda/ff_workspace_gpu.h"   // before the D4_MAX_REF macro of gfnff_kernels.cuh

#include "gfnff_kernels.cuh"
// Started inside the CUDA sources, defined in gfnff_kernels_sycl.cu, which uses their helper functions.
template <bool GRAD>
__global__ void k_dispersion_compact_rows_sycl(
    int, const int*, int, const int*, const int*, const int*, const int*, int, const double*, const double*, const double*,
    const double*, const double*, const double*, const double*, double, const double*, const double*, const double*, double*,
    double*, double*);
template <typename R>
__global__ void k_eeq_build_matrix_f32_tiles_sycl(int, const double*, const double*, const double*, const double*, const double*, R*,
                                                  double, long long);
template <bool SHORT, typename R = float>
__global__ void k_eeq_matvec_f32_tiles_sycl(int, const R*, const double*, double*, long long);

__global__ void k_generate_cn_pairs_count_sycl(int, const double*, const double*, const double*, const int*, double, double, int*,
                                               const float4*);
__global__ void k_generate_cn_pairs_write_sycl(int, const double*, const double*, const double*, const int*, double, double, int*,
                                               int*, int*, double*, const float4*);
__global__ void k_hbonds_sycl(int, const int*, const int*, const int*, const int*, const int*, const double*, const
    double*, const double*, const double*, const double*, const double*, const double*, const double*, const int*, const
    int*, const int*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const
    double*, const double*, double*, double*, double*);
__global__ void k_hb_ab_pairs_sycl(int, const double*, const double*, const double*, const double*, const double*, const char*,
                                   double, int, int*, int*, int*, const float4*);
__global__ void k_rep_rows_count_sycl(int, const double*, const double*, const double*, double, RepDevTables, int*, const float4*);
__global__ void k_rep_rows_build_sycl(int, const double*, const double*, const double*, const int*, double, RepDevTables, const int*,
                                      int*, int*, double*, double*, double*, const float4*);
__global__ void k_disp_rows_sycl(int, const double*, const double*, const double*, const int*, double, int*, const int*, int*, int*,
                                 const float4*);
template <bool SHORT>
__global__ void k_eeq_matvec_free_tiles_f32_sycl(int, const double*, const double*, const double*, const double*, const double*,
                                                 double, const double*, double*, long long);
__global__ void k_eeq_matvec_free_tiles_sycl(int, int, const double*, const double*, const double*, const double*, const double*,
                                             double, const double*, double*, long long);
__global__ void k_eeq_free_reduce_sycl(int, int, const double*, double*);
__global__ void k_hb_alpha_select_sycl(int, const int*, const int*, const int*, const int*, const int*, const int*, const double*,
    const double*, const double*, double, double, int, int*, int*, int*, int*, double*);
__global__ void k_hb_alpha_bonds_sycl(int, const int*, const int*, const int*, int*, int*);
__global__ void k_spheres_sycl(int, const int*, const double*, const double*, const double*, float4*);
__global__ void k_li_neighbours_sycl(int, const double*, const double*, const double*, const float4*, const float4*,
                                     const unsigned int*, double, double, int, int*, int*, int*);
__global__ void k_li_blocks_f32_sycl(int, const int*, int, const double*, const double*, const double*, const int*, int,
                                     const double*, const double*, double, const int*, const int*, int, int*, double*, int*);
__global__ void k_li_csr_spmv_sycl(int, const int*, const int*, const double*, const double*, double*, int);
template <bool PROJECT>
__global__ void k_frag_sum_sycl(int, double*, const int*, const int*, const double*, double*);

#include "gfnff_kernels.cu.h"
#include "eeq_solver_gpu.cu.h"
#include "gfnff_kernels_sycl.cu.h"
#include "ewald_gpu.cu.h"
#include "ff_workspace_gpu.cu.h"
