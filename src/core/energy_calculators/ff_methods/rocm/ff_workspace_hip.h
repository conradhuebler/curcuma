/*
 * <FFWorkspaceHip - ROCm include shim for the shared FFWorkspaceGPU declaration>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Sep 2026): cuda/ff_workspace_gpu.h is backend-neutral (Pimpl: no
 * CUDA/HIP type appears in the interface), so the ROCm build uses that one declaration
 * instead of a hipified copy that has to be kept in sync by hand.
 *
 * Why the rename instead of one shared class name: the HIP port was generated with
 * hipify, so rocm/gfnff_rocm.hip defines its members as FFWorkspaceHip::... (7k lines,
 * only compilable with a ROCm SDK).  Keeping the name also keeps the two plugins'
 * exported symbols distinct - gpu_plugin.cpp dlopen's libcurcuma_cuda.so and
 * libcurcuma_rocm.so with RTLD_GLOBAL, so identical strong symbols in both would bind
 * across plugin boundaries.  The two object-like macros below give the shared
 * declaration its ROCm names; nothing else in this build spells "FFWorkspaceGPU".
 */

#pragma once

#define FFWorkspaceGPU     FFWorkspaceHip
#define FFWorkspaceGPUImpl FFWorkspaceHipImpl

#include "../cuda/ff_workspace_gpu.h"

/**
 * @brief ROCm-only GFN-FF switches of WP9 (Parameter Registry, gfnff scope).
 *
 * Claude Generated (Oct 2026). The shared wrapper template does not know them, so the ROCm
 * method class (GFNFFHipComputationalMethod) reads them from its configuration and publishes
 * them through rocmGfnffOptionsSlot() while setMolecule() and calculateEnergy() run; the
 * FFWorkspaceHip and EEQSolverHip constructors (called from there) copy them. The member
 * defaults are the fallback defaults and must equal the PARAM defaults in gfnff.h.
 */
struct RocmGfnffOptions {
    bool dc6dcn_tables = false;   ///< -gfnff.rocm_dc6dcn_tables: tabulated dc6dcn (k_d4_partner_tables)
    bool device_schur  = true;    ///< -gfnff.rocm_device_schur: Schur step of the dense EEQ on the device
    bool fixed_point   = true;    ///< -gfnff.rocm_fixed_point: order-independent fixed-point accumulation (WP10)
    // Claude Generated (Dec 3, 2026): kernel switches that were environment variables until Dec 3, 2026. The member
    // defaults equal the PARAM defaults in ff_methods/gfnff.h.
    bool coul_fast     = true;    ///< -gfnff.rocm_coul_fast: k_coulomb_tiles_fast_hip (rsqrt far field)
    bool disp_half     = true;    ///< -gfnff.rocm_disp_half: half-list D4 gather (fixed point, no split)
    bool gather_shfl   = true;    ///< -gfnff.rocm_gather_shfl: wave-shuffle repulsion/HB slot/half D4 gathers
    bool hb_waves8     = false;   ///< -gfnff.rocm_hb_waves8: k_hbonds<false, 8> (INACTIVE path, see gfnff_rocm.hip)
    int  eeq_dense_check = 1;     ///< -gfnff.rocm_eeq_dense_check: 0 off, 1 on, 2 on and every check rejects (test)
    bool solver_lock   = false;   ///< -gfnff.rocm_solver_lock: process-wide, OR (qm_methods/rocm/rocm_solver_guard.h)
    // Claude Generated (Dec 2026, P4 of ROCM_POTENTIAL_REVIEW_2026-11): stream overlap of the GFN-FF step.
    bool eeq_event_order = true;  ///< -gfnff.rocm_eeq_event_order: device PPCG waits on an event after k_build_eeq_rhs (F1)
    bool disp_early      = true;  ///< -gfnff.rocm_disp_early: early D4 gradient also with worker streams (F2)
    // Claude Generated (Dec 5, 2026, P12 K9): opt-in, changes the charges in the last bits.
    bool eeq_matfree     = true;  ///< -gfnff.rocm_eeq_matfree: matrix-free FP32 matvec in the projected PCG (K9)
    // Claude Generated (Dec 2026): opt-in, changes results (class C).
    bool eeq_no_matrix   = false; ///< -gfnff.rocm_eeq_no_matrix: projected PCG without the N x N FP64 matrix (O(N) memory)
};

/// Claude Generated (Oct 2026): thread-local slot of the options above (nullptr: member defaults).
/// Defined in rocm/gfnff_rocm.hip.
const RocmGfnffOptions*& rocmGfnffOptionsSlot();
