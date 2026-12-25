/*
 * <GFNFFHipComputationalMethod — ROCm backend of the shared GFN-FF GPU wrapper>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): ComputationalMethod adapter for gfnff GPU path.
 * Claude Generated (Sep 2026): the ~1400 lines of wrapper logic moved to the shared
 * class template GFNFFGpuMethodImpl<Backend> (gfnff_gpu_method_impl.h), which the CUDA
 * wrapper uses as well.  This file is now only the ROCm backend traits plus the
 * concrete class that keeps the established public name.
 * Available only when compiled with USE_ROCM=ON.
 *
 * Usage:
 *   ./curcuma -sp mol.xyz -method gfnff -gpu rocm    # Explicit GPU
 *   ./curcuma -sp mol.xyz -method gfnff -gpu rocm   # GPU
 *   ./curcuma -sp mol.xyz -method gfnff             # CPU (default)
 */

#pragma once

#ifdef USE_ROCM

#include "../ff_methods/rocm/ff_workspace_hip.h"
#include "../ff_methods/rocm/eeq_solver_hip.h"
#include "gfnff_gpu_method_impl.h"

/// Claude Generated (Oct 2026): defined in ff_methods/rocm/eeq_solver_hip.hiph (same plugin): copies the
/// charges of the last small-system device EEQ solve of this host thread when device and n match.
bool curcumaRocmEEQHostCharges(double* host, const double* device, int n);

/**
 * @brief ROCm backend traits for GFNFFGpuMethodImpl.
 *
 * Claude Generated (Sep 2026).  Everything the shared wrapper needs to know about the
 * backend it drives: the two device classes, the strings it puts in log lines, and the
 * one capability that actually differs between CUDA and ROCm (the device Schur EEQ).
 */
struct GFNFFRocmBackend {
    using Workspace = FFWorkspaceHip;
    using EEQSolver = EEQSolverHip;

    /// Backend name used in log prose.
    static constexpr const char* name = "ROCm";
    /// Device workspace class name, used in the init-failure message.
    static constexpr const char* workspace_name = "FFWorkspaceHip";

    /// The device Schur EEQ solves (WP5-A / WP7-A / WP7-B / WP7-C) are NOT ported to
    /// HIP — they return false and the wrapper falls back to the WP2 GPU solve + CPU
    /// Schur complement.  That is the expected path here, not a numerical failure, so
    /// the wrapper reports it at verbosity 3 instead of warning.
    static constexpr bool has_device_schur = false;
    /// Oct 2026 (Claude Generated): the WP7-E projected PCG (solveWithDeviceRHSAndGPUProjectedPCG)
    /// is ported (diagonal Jacobi, or the local inverse below).
    static constexpr bool has_device_ppcg = true;
    /// Claude Generated (Oct 2026): the local-inverse preconditioner of the projected PCG, built on the
    /// host (EEQSolver::buildLocalInverse) and uploaded (setLocalInversePreconditioner).
    static constexpr bool has_localinv_upload = true;
    /// Claude Generated (Oct 2026): device build of the local inverse (requestLocalInverseDeviceBuild,
    /// localInverseDeviceStats); the default, -gfnff.dev_localinv_host_build=1 selects the host build.
    static constexpr bool has_localinv_device_build = true;
    /// Claude Generated (Dec 2026): the row-sum clamp of the device build (k_li_clamp_rowsums_hip, EEQSolverHip::
    /// setLocalInverseClamp, port of CUDA 5bffba19); the host build (buildLocalInverse, shared wrapper code) clamps as well.
    static constexpr bool has_localinv_device_clamp = true;
    /// No released multi-GPU split on ROCm: the split path has never run with more than one device.
    static constexpr bool has_multi_gpu_split = false;
    /// Claude Generated (Nov 2026, ROCM_PARITY_A6): the projected-PCG EEQ split is compiled in (EEQSolverHip::
    /// setSplitDevices, port of the CUDA split) but runs only with -gfnff.rocm_multi_gpu_split true, with a warning;
    /// checked on one GPU only (-gfnff.dev_rocm_split_same_device=1). Coulomb-tile and D4 split: ROCM_PARITY_SPL.
    static constexpr bool has_multi_gpu_split_opt_in = true;
    /// Claude Generated (Dec 2026): true = one molecule is split only with an explicit -gfnff.gpu_split_devices.
    static constexpr bool multi_gpu_split_on_request = false;
    /// Claude Generated (Dec 2026): cuda_eeq_fp32 with gpu_split_devices splits the FP32 tiles (setTileSplit).
    static constexpr bool has_fp32_tile_split = false;
    /// Claude Generated (Dec 2026): packed lower-triangle EEQ matrix (SYCL only); not ported to ROCm.
    static constexpr bool eeq_packed_matrix = false;
    /// G3 (Dec 2026): -gfnff.cuda_eeq_fp32 is CUDA only; ROCm keeps its own FP32 matvec (-gfnff.dev_rocm_eeq_fp32).
    static constexpr bool has_eeq_fp32_matrix = false;
    /// Claude Generated (Dec 2026): meaning of -gfnff.cuda_eeq_fp32 auto on this backend.
    static constexpr bool eeq_fp32_default = false;
    /// K1 (Oct 2026, Claude Generated): CN pair list as a Verlet list with skin
    /// (gpu_cn_pair_skin_bohr), rebuilt on its own displacement test (cnPairListStale()).
    static constexpr bool has_cn_pair_skin = true;
    /// A16/B10 (Nov 2026): the HIP CN kernels (k_cn_compute, k_cn_compute_pairs, k_cn_chainrule) skip pairs beyond
    /// the CPU CN range (cn_cutoff_bohr, setCNCutoffR2Max); the CN chain-rule virial of the periodic hybrid is
    /// k_cn_chainrule_virial (has_periodic_virial).
    static constexpr bool has_cn_cutoff = true;
    /// K2/K3 (Oct 2026): dispersion and the device EEQ solve overlap dc6dcn on own streams
    /// (recordEEQInputsReady(), launchDispersionGradientEarly(), EEQ setInputReadyEvent()).
    /// Claude Generated (Oct 2026): on ROCm K2 in the single-stream mode (below 500 atoms): the dispersion gather is
    /// enqueued right after the Gaussian weights, so the GPU works on it while the host solves the EEQ.
    /// Dec 2026 (P4): with worker streams K2 behind -gfnff.rocm_disp_early and K3 (input event of the device
    /// projected PCG) behind -gfnff.rocm_eeq_event_order, both default true; setStreamPriorityHigh() returns false.
    static constexpr bool has_stream_overlap = true;
    /// Claude Generated (Oct 2026, Nov 24, 2026): -gfnff.charge_groups and -gfnff.cn_zero_guard run on the ROCm device:
    /// the groups reach the device EEQ through prepareEEQParametersForGPU (fraglist -> uploadFragmentTopology, qfrag ->
    /// rhs_constraints; small one-workgroup solve, dense Cholesky + host Schur, projected PCG), the guard through
    /// k_coulomb_postprocess (same exact CN == 0.0 test as FFWorkspace::postProcess and the CUDA kernel, commit
    /// 9e8a609c). Measured on one RX 9060 XT (gfx1200), docs/ROCM_PARITY_A1.md; until Nov 2026 false (CPU fallback).
    static constexpr bool has_charge_groups_cn_guard = true;
    /// Claude Generated (Oct 2026): -gfnff.gpu_staged_list_upload reaches the ROCm workspace; there it selects the
    /// pinned staged upload of the repulsion lists only (FFWorkspaceHip::updateRepulsion). The D4 list is built on
    /// the device, the HB list is packed by -threads host threads regardless of the switch.
    static constexpr bool has_staged_list_upload = true;
    /// Claude Generated (Oct 2026): H-bond triples enumerated on the device (FFWorkspaceHip::detectHBondsOnDevice(),
    /// rows by (case, A) instead of a key sort); -gfnff.gpu_hb_detect_on_device false restores the host detection.
    static constexpr bool has_device_hb_detect = true;
    /// Claude Generated (Nov 2026, revgfnff GPU hybrid, docs/REV_GFNFF_GPU.md): host/device rev hybrid (ROCm: the HIP workspace shares the declaration but neither defines setHostDEdcn nor honours setBondedOnDevice);
    /// false = -method revgfnff -gpu takes the counted CPU fallback.
    static constexpr bool has_rev_hybrid = false;
    /// Claude Generated (Oct 2026): -gfnff.gpu_disp_pairs_on_device defaults to true on ROCm as well (ordered
    /// device build with the gather CSR on the device, FFWorkspaceHip::generateDispersionPairListOnGPU);
    /// -gfnff.gpu_disp_pairs_on_device false restores the host build.
    static constexpr bool default_disp_pairs_on_device = true;
    /// WP9-A (Claude Generated, Oct 2026): -gfnff.gpu_rep_pairs_on_device reaches the ROCm workspace
    /// (FFWorkspaceHip::generateNonbondedRepulsionOnGPU, ordered row build with the gather CSR on the device);
    /// false keeps the staged host build (FFWorkspaceHip::updateRepulsion).
    static constexpr bool has_device_repulsion_build = true;
    /// A2 (Nov 24, 2026, Claude Generated; port of the CUDA S1, ROCM_PARITY_A2.md): the local term kernels (angle,
    /// dihedral, inversion, sTors, HB, XB) are templates on PBC with the CPU image frame, the device D4/repulsion pair
    /// builders, the device H-bond detection, k_check_displacement(_pair) and the host displacement tests apply the
    /// minimum image, the D4 tail runs as k_d4_tail_W/k_d4_tail_atoms. Released with -gfnff.gpu_periodic true and
    /// coulomb_ewald false (S1 mode: minimum-image Coulomb, non-periodic EEQ).
    static constexpr bool has_periodic_local_terms = true;
    /// B1 (Nov 24, 2026, Claude Generated; port of the CUDA S2/S3, docs/ROCM_PARITY_B1.md): the periodic hybrid with
    /// coulomb_ewald true: local terms on the device, charges from the host periodic EEQ (device CN), the device pair
    /// Coulomb off (FFWorkspaceHip::setCoulombPairOnDevice(false); self term and TERM 1b stay), the Ewald pair term from
    /// FFWorkspace::evaluateEwaldCoulomb (device Ewald below, or the host with -gfnff.gpu_ewald_device false).
    static constexpr bool has_periodic_hybrid = true;
    /// B2 (Nov 24, 2026, Claude Generated; port of the CUDA A1-GPU and HB-X, docs/ROCM_PARITY_B2.md): device virial of
    /// the periodic hybrid (FFWorkspaceHip::setWantVirial/downloadVirial, *_vir kernels, *_virial pair kernels, HB/XB
    /// crossing kernels), assembled by the shared assembleHybridVirial(); -compute_pressure and the barostat run.
    static constexpr bool has_periodic_virial = true;
    /// Dec 2026 (triclinic stage 4c): skewed cells run on the device (reduced engine cell uploaded, general minimum image,
    /// skewed device Ewald and PME, k_pme_mul_skew); run against the CPU on one RX 9060 XT (docs/GFNFF_TRICLINIC.md).
    static constexpr bool has_triclinic_cells = true;
    /// Claude Generated (Dec 2026): a skewed cell uses the device D4 pair list (default_disp_pairs_on_device); on two water boxes
    /// (1536, 8232 atoms, 80/85/75 deg) energy equal, gradient within 4.2e-16 Eh/A of the host list (docs/GFNFF_TRICLINIC.md).
    static constexpr bool skew_d4_pairs_on_device = true;
    /// B1 (Nov 2026): device Ewald sum of the periodic hybrid (GfnffEwaldHip, rocm/ewald_hip.hip; HIP port of
    /// GfnffEwaldGPU); defined in gfnff_hip_method.cpp. nullptr when no HIP stream could be created (the hybrid then
    /// keeps the host Ewald, counted fallback).
    static std::unique_ptr<curcuma::ewald::EwaldDeviceOps> createEwaldDevice();

    /// Deliverable 3 (Jun 2026): from 16 fragments on, the dense device Cholesky (O(N^3) plus a
    /// host Schur step over nfrag+1 columns) is not used. Oct 2026: there the device projected PCG
    /// runs when the solver resolves to ppcg; otherwise, or when it fails, the exact CPU EEQ.
    static constexpr int default_eeq_cpu_fragment_threshold = 16;

    /// Blocking device->host copy of n doubles (GPU-Schur charge download).
    /// Defined in gfnff_hip_method.cpp so <hip/hip_runtime.h> stays out of this header.
    static void downloadDoubles(double* host, const double* device, int n);

    /// Claude Generated (Oct 2026): charge download after a device EEQ solve. The small-system solve
    /// (rocm/eeq_solver_hip.hiph) already read its charges back with its status; they are copied from
    /// that pinned host copy, anything else is downloaded. Detected by gfnffBackendEEQChargeDownload in
    /// gfnff_gpu_method_impl.h; a backend without the member (CUDA) calls downloadDoubles as before.
    static void downloadEEQCharges(double* host, const double* device, int n)
    {
        if (!curcumaRocmEEQHostCharges(host, device, n))
            downloadDoubles(host, device, n);
    }

    /// Multi-GPU (Claude Generated, Sep 2026): number of visible devices, and make `device`
    /// current on the calling thread (the runtime's current device is per host thread).
    static int  deviceCount();
    static bool setDevice(int device);
};

// The wrapper is instantiated in exactly one translation unit (gfnff_hip_method.cpp),
// same as before the template refactor.
extern template class GFNFFGpuMethodImpl<GFNFFRocmBackend>;

/**
 * @brief GPU-accelerated GFN-FF via HIP/ROCm (method name: "gfnff" with -gpu rocm)
 *
 * Kept as a real class (not an alias): the plugin entry point creates it by name.
 */
// NOTE: deliberately NOT 'final' — marking it final lets the compiler
// devirtualise calls through a GFNFFHipComputationalMethod* into direct references to the
// (extern-template) base members, which callers outside this plugin cannot resolve.
class GFNFFHipComputationalMethod : public GFNFFGpuMethodImpl<GFNFFRocmBackend> {
    using Base = GFNFFGpuMethodImpl<GFNFFRocmBackend>;

public:
    /// Claude Generated (Oct 2026, WP9): reads the ROCm-only switches (RocmGfnffOptions) from the config.
    GFNFFHipComputationalMethod(const std::string& method_name, const json& config)
        : Base(method_name, config)
        , m_rocm_options(readRocmOptions(config))
    {
    }

    /// The device classes are created inside these two calls; the options are published around them.
    bool setMolecule(const Mol& mol) override
    {
        RocmOptionsScope scope(m_rocm_options);
        return Base::setMolecule(mol);
    }
    double calculateEnergy(bool gradient = false) override
    {
        RocmOptionsScope scope(m_rocm_options);
        return Base::calculateEnergy(gradient);
    }
    void setParameters(const json& params) override
    {
        Base::setParameters(params);
        m_rocm_options = readRocmOptions(params);
    }

    /// Claude Generated (Oct 2026, WP9): gfnff scope first, then the top level (as the wrapper's cfg_get_bool).
    static RocmGfnffOptions readRocmOptions(const json& config)
    {
        RocmGfnffOptions o;
        const json* g = (config.contains("gfnff") && config["gfnff"].is_object()) ? &config["gfnff"] : nullptr;
        auto get = [&](const char* k, bool d) {
            if (g && g->contains(k)) return g->value(k, d);
            return config.value(k, d);
        };
        o.dc6dcn_tables = get("rocm_dc6dcn_tables", o.dc6dcn_tables);
        o.device_schur  = get("rocm_device_schur", o.device_schur);
        o.fixed_point   = get("rocm_fixed_point", o.fixed_point);
        // Claude Generated (Dec 3, 2026): former environment variables CURCUMA_ROCM_COUL_FAST, _DISP_HALF,
        // _GATHER_SHFL, _HB_WAVES8, _EEQ_DENSE_CHECK, _SOLVER_LOCK; PARAMs in ff_methods/gfnff.h.
        o.coul_fast     = get("rocm_coul_fast", o.coul_fast);
        o.disp_half     = get("rocm_disp_half", o.disp_half);
        o.gather_shfl   = get("rocm_gather_shfl", o.gather_shfl);
        o.hb_waves8     = get("rocm_hb_waves8", o.hb_waves8);
        o.solver_lock   = get("rocm_solver_lock", o.solver_lock);
        o.eeq_event_order = get("rocm_eeq_event_order", o.eeq_event_order);   // Dec 2026 (P4 F1)
        o.disp_early      = get("rocm_disp_early", o.disp_early);               // Dec 2026 (P4 F2)
        o.eeq_matfree     = get("rocm_eeq_matfree", o.eeq_matfree);             // Dec 5, 2026 (P12 K9)
        o.eeq_no_matrix   = get("rocm_eeq_no_matrix", o.eeq_no_matrix);         // Dec 2026 (Claude Generated)
        {
            const json* x = (g && g->contains("rocm_eeq_dense_check")) ? &(*g)["rocm_eeq_dense_check"]
                : (config.contains("rocm_eeq_dense_check") ? &config["rocm_eeq_dense_check"] : nullptr);
            // The CLI may deliver 2 as 2.0, so any number with an integral value 0..2 is accepted.
            const double v = (x && x->is_number()) ? x->get<double>() : -1.0;
            if (x && x->is_number() && (v == 0.0 || v == 1.0 || v == 2.0))
                o.eeq_dense_check = static_cast<int>(v);
            else if (x && x->is_boolean())
                o.eeq_dense_check = x->get<bool>() ? 1 : 0;
            else if (x)
                CurcumaLogger::warn("-gfnff.rocm_eeq_dense_check " + x->dump() + " ignored: allowed are 0, 1, 2");
        }
        return o;
    }

private:
    /// Sets rocmGfnffOptionsSlot() for the lifetime of the scope and restores the previous value.
    struct RocmOptionsScope {
        const RocmGfnffOptions* prev;
        explicit RocmOptionsScope(const RocmGfnffOptions& o) : prev(rocmGfnffOptionsSlot()) { rocmGfnffOptionsSlot() = &o; }
        ~RocmOptionsScope() { rocmGfnffOptionsSlot() = prev; }
    };
    RocmGfnffOptions m_rocm_options;
};

#endif // USE_ROCM
