/*
 * < Declarations of the CUDA kernels of gfnff_kernels_tuned.cuh >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). CUDA only (not included with USE_SYCL); defined in gfnff_kernels.cu through
 * gfnff_kernels_tuned.cuh and in eeq_solver_gpu.cu through eeq_kernels_tuned.cuh.
 */
#pragma once
#ifndef USE_SYCL
#include "gfnff_kernels.cuh"

/// Scale of the safety margin of the sphere test (1 = default); -gfnff.dev_cuda_sphere_margin (negative control only).
cudaError_t gfnffSetSphereMargin(float margin);
__global__ void k_spheres_cu(int n, const int* __restrict__ list, const double* __restrict__ cx, const double* __restrict__ cy,
                             const double* __restrict__ cz, float4* __restrict__ sphere);
__global__ void k_generate_cn_pairs_count_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_count,
    const float4* __restrict__ sphere);
__global__ void k_generate_cn_pairs_write_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr, int* d_counter,
    int* idx_i, int* idx_j, double* rcov_sum, const float4* __restrict__ sphere);
__global__ void k_hb_ab_pairs_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ bas, const double* __restrict__ aci, const char* __restrict__ ab_ok, double thr1, int cap,
    int* d_counter, int* ab_i, int* ab_j, const float4* __restrict__ sphere);
__global__ void k_hb_hnb_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const char* __restrict__ ab_ok, const int* __restrict__ hyd_list, int n_hyd, double thr2,
    int* __restrict__ count, const int* __restrict__ off, int* __restrict__ out, const float4* __restrict__ sphere);
__global__ void k_rep_rows_count_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double cutoff_sq, RepDevTables t, int* __restrict__ row_count, const float4* __restrict__ sphere);
__global__ void k_rep_rows_build_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut, const float4* __restrict__ sphere);
__global__ void k_disp_rows_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, int* __restrict__ row_count, const int* __restrict__ row_off,
    int* __restrict__ out_i, int* __restrict__ out_j, const float4* __restrict__ sphere);

__global__ void k_soa_force_add_cu(int N, unsigned long long* __restrict__ soa, double* __restrict__ grad);
__global__ void k_repulsion_soa_cu(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ alpha,
    const double* __restrict__ repab, const double* __restrict__ r_cut, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double* grad, double* energy, unsigned long long* __restrict__ fj, int N);
void launch_dispersion_compact_rows_soa_cu(cudaStream_t s, int N, const int* row_off, bool gradient, int n, const int* idx_i,
    const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw, const double* dgw, const double* A,
    const double* W, const double* r4r2_tab, const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
    const double* cy, const double* cz, double* dEdcn, double* grad, double* energy, unsigned long long* fj);
void launch_dispersion_compact_rows_xe_cu(int mode, cudaStream_t s, int N, const int* row_off, bool gradient, int n,
    const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw, const double* dgw, const double* A,
    const double* W, const double* r4r2_tab, const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
    const double* cy, const double* cz, double* dEdcn, double* grad, double* energy);
__global__ void k_coulomb_tiles_xe_cu(int natoms, const int* __restrict__ tiles, const double* __restrict__ alp, double r_cut,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ charges, double* grad, double* energy);
template <bool PBC>
__global__ GFNFF_KERNEL_BOUNDS void k_hbonds_sh_cu(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const int* __restrict__ idx_k,
    const int* __restrict__ elem_A, const int* __restrict__ elem_B, const double* __restrict__ q_H, const double* __restrict__ q_A,
    const double* __restrict__ q_B, const double* __restrict__ basicity_A, const double* __restrict__ basicity_B,
    const double* __restrict__ acidity_A, const double* __restrict__ acidity_B, const double* __restrict__ r_cut,
    const int* __restrict__ case_type, const int* __restrict__ nb_B_offset, const int* __restrict__ nb_B_count,
    const int* __restrict__ nb_B_flat, const int* __restrict__ acceptor_parent, const int* __restrict__ nb_C_offset,
    const int* __restrict__ nb_C_count, const int* __restrict__ nb_C_flat, const double* __restrict__ repz_B,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double* grad, double* energy, double* __restrict__ e_triple);
void launch_k_hbonds_xe_cu(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple, double* vir);
void launch_k_hbonds_sh_cu(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple, double* vir);
__global__ void k_hb_alpha_select_cu(int n, const int* __restrict__ tA, const int* __restrict__ tH, const int* __restrict__ tB,
    const int* __restrict__ atom_types, const int* __restrict__ key_off, const int* __restrict__ key_A, const double* __restrict__ crx,
    const double* __restrict__ cry, const double* __restrict__ crz, double kn, double margin, int cap, int* d_counter,
    int* has, int* __restrict__ out_H, int* __restrict__ out_B, double* __restrict__ out_rcov);
__global__ void k_hb_alpha_bonds_cu(int nb, const int* __restrict__ slot, const int* __restrict__ bond_H, const int* __restrict__ has,
    int* __restrict__ nr_hb, int* __restrict__ hb_H_atom);
#endif // USE_SYCL
