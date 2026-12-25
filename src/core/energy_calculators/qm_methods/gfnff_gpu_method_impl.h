/*
 * <GFNFFGpuMethodImpl — shared CUDA/HIP host wrapper for the GFN-FF GPU path>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): ComputationalMethod adapter for the gfnff GPU path.
 * Claude Generated (Sep 2026): the CUDA (gfnff_gpu_method) and HIP (gfnff_hip_method)
 * wrappers were the same ~1400 lines twice, differing only in the device class names,
 * a few log strings and ONE functional detail (ROCm has no device GPU-Schur EEQ, so it
 * routes many-fragment systems to the exact CPU PCG).  They are now one class template
 * parameterised on a small backend traits struct:
 *
 *   struct Backend {
 *       using Workspace = FFWorkspaceGPU;      // or FFWorkspaceHip
 *       using EEQSolver = EEQSolverGPU;        // or EEQSolverHip
 *       static constexpr const char* name           = "CUDA";           // log prose
 *       static constexpr const char* workspace_name = "FFWorkspaceGPU"; // error text
 *       static constexpr bool has_device_schur      = true;   // false on ROCm
 *       static constexpr bool has_device_ppcg       = true;   // WP7-E projected PCG (ROCm too, Oct 2026)
 *       static constexpr bool has_localinv_upload   = true;   // host-built localinv upload (ROCm too, Oct 2026)
 *       static constexpr bool has_localinv_device_build = true; // device-built localinv (ROCm too, Oct 2026)
 *       static constexpr bool has_localinv_device_clamp = true; // row-sum clamp of the device build (false on ROCm, Dec 2026)
 *       static constexpr bool has_cn_pair_skin      = true;   // K1 CN pair-list skin (ROCm too, Oct 2026)
 *       static constexpr bool has_cn_cutoff         = true;   // A16 CPU CN range on the device (false on ROCm)
 *       static constexpr bool has_stream_overlap    = true;   // false on ROCm (K2/K3, Oct 2026)
 *       static constexpr bool has_charge_groups_cn_guard = true; // ROCm too since Nov 24, 2026 (false = CPU fallback)
 *       static constexpr int  default_eeq_cpu_fragment_threshold = 0;   // 16 on ROCm
 *       static void downloadDoubles(double* host, const double* device, int n);
 *   };
 *
 * The traits are defined in gfnff_gpu_method.h / gfnff_hip_method.h, which also derive
 * the concrete GFNFFGPUComputationalMethod / GFNFFHipComputationalMethod from this
 * template and declare the explicit instantiation.  The definitions are instantiated in
 * exactly ONE translation unit per backend (gfnff_gpu_method.cpp compiled by nvcc,
 * gfnff_hip_method.cpp compiled by g++), so the generated code is the same as before.
 *
 * Architecture (unchanged):
 *   - m_gfnff          : GFNFF instance (CPU topology + EEQ charges + CN)
 *   - m_gpu_workspace  : device workspace (bonds, angles, dihedrals, inversions,
 *                        dispersion, repulsion, Coulomb, HB, XB, ATM, BATM, sTors)
 *   - every energy term runs on the device (no host residual workspace since Jun 2026)
 *
 * Per-step calculation (orchestrated here, NOT delegated to GFNFF::Calculation);
 * updated Sep 28, 2026 - the list below used to describe the March 2026 CPU-EEQ pipeline:
 *   1. host list maintenance (HB/XB, D4 pair skin, repulsion skin) + GPU computeCN()
 *   2. GPU: Phase 1 = charge-independent kernels (prepareAndLaunchChargeIndependent),
 *      D4 Gaussian weights / C6 refresh (energy mode before Phase 1, gradient mode after)
 *   3. Phase-2 EEQ on the device (nfrag == 1: dense Schur-Cholesky WP5-A; nfrag > 1: WP7-E
 *      projected PCG above the ppcg thresholds, else WP7-A); host EEQ only for skip_phase2,
 *      frozen charges, or while the fragment topology is not on the device yet
 *   4. GPU: Coulomb + post-processing + download (launchChargeDependentAndFinish)
 *
 * Usage:
 *   ./curcuma -sp mol.xyz -method gfnff -gpu cuda    # CUDA backend
 *   ./curcuma -sp mol.xyz -method gfnff -gpu rocm    # ROCm backend
 *   ./curcuma -sp mol.xyz -method gfnff              # CPU (default)
 */

#pragma once

#if defined(USE_CUDA) || defined(USE_ROCM)

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "../computational_method.h"
#include "../ff_methods/gfnff.h"
#include "../ff_methods/eeq_solver.h"  // EEQSolveMethod enum
#include "src/core/curcuma_logger.h"
#include "src/core/gpu_fallback.h"
#include "src/core/gpu_device_pool.h"
#include "src/core/citation_registry.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/energy_calculators/ff_methods/cuda/gpu_utils.h"  // backend-neutral
#include "src/core/energy_calculators/ff_methods/cuda/gfnff_virial_slots.h"  // A1 (Nov 2026): device virial layout
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"
#include "src/core/energy_calculators/ff_methods/forcefield.h"
#include "src/core/energy_calculators/ff_methods/ff_terms.h"

#include <atomic>
#include <chrono>
#include <type_traits>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <utility>
#include <vector>

/// Claude Generated (Oct 2026): true when the backend has a static downloadEEQCharges(host, device, n)
/// (ROCm: charges of its small-system device EEQ come from a host copy made with the status read-back).
/// A backend without the member (CUDA) gets false and keeps Backend::downloadDoubles unchanged.
template <class B, class = void>
struct gfnffBackendEEQChargeDownload : std::false_type {};
template <class B>
struct gfnffBackendEEQChargeDownload<B, std::void_t<decltype(&B::downloadEEQCharges)>> : std::true_type {};

/// Claude Generated (Oct 2026): true iff the backend traits declare `has_device_repulsion_build = true` (CUDA).
template <class B, class = void>
struct gfnffBackendRepulsionBuild : std::false_type {};
template <class B>
struct gfnffBackendRepulsionBuild<B, std::void_t<decltype(B::has_device_repulsion_build)>>
    : std::bool_constant<B::has_device_repulsion_build> {};

/// Claude Generated (Nov 2026, TODO #35 GPU addendum): true when the device workspace has setCNAtomTypes() (CUDA);
/// without it (ROCm) a run with -gfnff.rev_cation_nonbonded takes the counted CPU fallback.
template <class W, class = void>
struct gfnffWorkspaceCNAtomTypes : std::false_type {};
template <class W>
struct gfnffWorkspaceCNAtomTypes<W, std::void_t<decltype(&W::setCNAtomTypes)>> : std::true_type {};

/// Claude Generated (Dec 2026): true when the backend's workspace and EEQ solver list their device buffers
/// (deviceMemoryReport, CUDA). A backend without the members (ROCm) gets false and the VRAM report compiles to nothing.
template <class B, class = void>
struct gfnffBackendVramReport : std::false_type {};
template <class B>
struct gfnffBackendVramReport<B, std::void_t<
    decltype(std::declval<const typename B::Workspace&>().deviceMemoryReport(
        std::declval<std::vector<std::pair<std::string, std::size_t>>&>())),
    decltype(std::declval<const typename B::EEQSolver&>().deviceMemoryReport(
        std::declval<std::vector<std::pair<std::string, std::size_t>>&>()))>> : std::true_type {};

/// VRAM report switch: -gfnff.dev_vram=1 or verbosity >= 3 (output only). Claude Generated (Dec 2026).
inline bool gfnffVramReportEnabled()
{
    static const bool env = [] { const char* e = curcuma::gfnff::devopt("dev_vram"); return e && *e && *e != '0'; }();
    return env || CurcumaLogger::get_verbosity() >= 3;
}

/// G3 (Dec 2026, Claude Generated): -gfnff.dev_eeq_no_reuse=1 makes the first call solve the device EEQ instead of
/// reusing the set-up CPU charges (measurement hook for the accuracy and FD checks of -gfnff.cuda_eeq_fp32).
inline bool eeqReuseDisabledForTest()
{
    static const bool env = [] { const char* e = curcuma::gfnff::devopt("dev_eeq_no_reuse"); return e && *e && *e != '0'; }();
    return env;
}

template <class Backend>
class GFNFFGpuMethodImpl : public ComputationalMethod {
public:
    /// Backend-provided device types (FFWorkspaceGPU/EEQSolverGPU resp. ...Hip)
    using GpuWorkspace = typename Backend::Workspace;
    using GpuEEQSolver = typename Backend::EEQSolver;

    explicit GFNFFGpuMethodImpl(const std::string& method_name, const json& config);
    ~GFNFFGpuMethodImpl();

    // === ComputationalMethod interface ===

    bool setMolecule(const Mol& mol) override;
    double calculateEnergy(bool gradient = false) override;
    Matrix getGradient() const override;
    void copyGradientTo(Matrix& target) const override;
    Vector getCharges() const override;
    Vector getBondOrders() const override;
    Position getDipole() const override;
    bool updateGeometry(const Matrix& geometry) override;
    bool hasGradient() const override { return true; }
    bool isThreadSafe() const override { return false; }
    std::string getMethodName() const override { return m_method_name; }

    // === Configuration ===

    void setThreadCount(int threads) override;
    void setParameters(const json& params) override;
    json getParameters() const override;

    // === Error handling ===

    bool hasError() const override;
    void clearError() override;
    std::string getErrorMessage() const override;

    // === Energy decomposition ===

    json getEnergyDecomposition() const override;

    /// Expose GPU dEdcn for diagnostics (valid after calculateEnergy with gradient)
    const Vector& getGPUdEdcn() const;

    /// Expose GPU workspace for gradient diagnostics (e.g. gradientBeforeCN)
    GpuWorkspace* getGPUWorkspace() const { return m_gpu_workspace.get(); }

    /// Get GPU CN result (valid after calculateEnergy)
    const Vector& getGPUCN() const { return m_gpu_cn_final; }

    // WP-P1 (May 2026): per-phase and per-stream timings for MD diagnostics
    json getLastPrepTiming() const override;
    json getStreamTimings() const override;
    void setForcePhaseTiming(bool on) override;

    /// CPU-side GFNFF instance (topology, EEQ charges, react bond list and its
    /// events). Overrides the virtual hook rather than being a plain inline
    /// accessor: this class lives in a dlopen plugin and derives from an
    /// `extern template` base, so only a vtable dispatch is resolvable from outside
    /// the plugin. Claude Generated (Sep 2026).
    GFNFF* getGFNFF() const { return m_gfnff.get(); }
    GFNFF* gfnffInstance() const override { return m_gfnff.get(); }
    bool requestsCpuFallback() const override { return m_cpu_fallback_requested; }
    std::string cpuFallbackReason() const override { return m_cpu_fallback_reason; }
    /// Claude Generated (Nov 2026, S0/S2): true only in the periodic hybrid (S2: cell, gpu_periodic, coulomb_ewald, CUDA):
    /// local terms with the minimum image on the device, periodic EEQ and Ewald Coulomb on the host, so the energy is the
    /// periodic one of the CPU path and SimpleMD wraps into the cell (A6). With coulomb_ewald false (S1: minimum-image
    /// Coulomb, non-periodic EEQ) and without a cell it is false.
    bool hasPeriodicEnergy() const override { return m_periodic_hybrid; }
    /// S2: true while the periodic hybrid is active (tests, diagnostics).
    bool periodicHybridActive() const { return m_periodic_hybrid; }
    /// Claude Generated (Dec 2026): true when the D4 pair list was built on the device (tests, diagnostics).
    bool dispPairsOnDevice() const { return m_disp_pairs_on_device; }
    /// S2: host Ewald pair energy (Eh) of the last step and its split; zero outside the hybrid.
    double hostEwaldEnergy() const { return m_host_ewald_energy; }
    const curcuma::ewald::EwaldEnergyTerms& hostEwaldTerms() const { return m_host_ewald_terms; }
    /// Device index this method is pinned to (-1 = runtime default). Claude Generated (Sep 2026).
    int gpuDevice() const { return m_gpu_device; }

private:
    /// Make the pinned device current on the calling thread (no-op when unpinned).
    void bindDevice() const { if (m_gpu_device >= 0) Backend::setDevice(m_gpu_device); }

    /**
     * @brief Initialize GPU workspace from GFNFF parameter set.
     * Called after m_gfnff->InitialiseMolecule() succeeds.
     * @return true on success; sets m_has_error on CUDA failure.
     */
    bool initGPUWorkspace();

    /// Host-side settings every GFNFF instance of this wrapper needs (device list builds, no CPU workspace refresh).
    /// Claude Generated (Nov 2026): one place, because the frag-charge override instance is built after the first one.
    void configureHostInstance(GFNFF& ff);
    /// Claude Generated (Nov 2026, GPU frag-charge placement): re-plan the ensemble placement at the topology
    /// displacement trigger; a plan other than the one the device runs is a counted fallback (the placement is kept).
    void recheckFragPlacement();

    std::unique_ptr<GFNFF>          m_gfnff;
    // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md F-16): the part of the host parameter
    // set the GPU path still reads after the workspace is built (bonds + bond_hb_data for the
    // HB bond cross-reference). It used to be the FULL set, deliberately leaked as a guard against
    // a March 2026 heap corruption whose cause (async uploads from destroyed temporaries) was fixed
    // in the same commit; measured Sep 2026: 54 MB per molecule of 1410 atoms, plus ~140 MB for
    // the leaked GFNFF object - 194 MB per structure in a GPU batch. Now freed normally;
    // -gfnff.dev_gpu_leak=1 restores the old leak (safety valve for TECHNICAL_DEBT F-Q9).
    std::unique_ptr<GFNFFParameterSet> m_gpu_params;
    std::unique_ptr<GpuWorkspace>   m_gpu_workspace;

    // Claude Generated (March 2026): GPU EEQ solver (cuSOLVER Cholesky)
    std::unique_ptr<GpuEEQSolver>   m_eeq_gpu;

    // Pre-allocated buffers for GPU EEQ Schur complement (avoid per-step heap allocs)
    std::vector<double> m_eeq_z1;           ///< [N] A⁻¹ · b_atoms
    std::vector<double> m_eeq_Z2;           ///< [N*nfrag] A⁻¹ · C^T (column-major)
    std::vector<double> m_eeq_charges_gpu;  ///< [N] final charges from GPU path
    std::vector<double> m_schur_workspace;  ///< [nfrag*(nfrag+2)] CPU Schur: S matrix + rhs + lambda (no heap after CUDA init)

    // WP2: cached topology-constant EEQ data (avoid prepareEEQParametersForGPU per step)
    std::vector<int>    m_eeq_fraglist;          ///< [N] fragment IDs (topology-constant)
    std::vector<double> m_eeq_rhs_constraints;   ///< [nfrag] target charges (topology-constant)
    std::string         m_cpu_fallback_reason;             ///< text for the counted fallback (empty: charge-rule text)
    bool                m_cpu_fallback_requested = false;  ///< charged multi-fragment system: CPU method wanted (see requestsCpuFallback())
    int                 m_eeq_nfrag = 1;         ///< number of fragments (topology-constant)

    json             m_parameters;
    std::string      m_method_name;
    std::vector<int> m_atom_types;   ///< Element numbers (Z) — stored from setMolecule()
    bool             m_allow_unconverged_charges = false; ///< Respect allow_unconverged_charges for GPU→CPU fallback (Claude Generated Apr 2026)
    bool             m_skip_phase2 = false;               ///< Skip Phase 2 EEQ refinement, use Phase 1 topology charges (Claude Generated Apr 2026)
    bool             m_initialized   = false;
    bool             m_has_error     = false;
    int              m_gpu_device    = -1;   ///< pinned device (-1 = runtime default)
    std::string      m_error_message;
    double           m_last_energy   = 0.0;
    double           m_gpu_upload_time_ms = 0.0;
    Matrix           m_cached_gradient; ///< Cached gradient (copied from GPU workspace after calculate)
    // Claude Generated (Nov 2026, S2): periodic hybrid state. The device computes every local term with the minimum
    // image (S1) plus the Coulomb self term and TERM 1b; the host GFNFF solves the periodic EEQ (Ewald matrix, P1
    // pcg, warm start) through eeqCpuFragmentRoute() and FFWorkspace::evaluateEwaldCoulomb() gives the Ewald pair
    // energy and gradient at those charges (Eh, Eh/Bohr), added to the device result here.
    bool             m_periodic_hybrid = false;
    bool             m_virial_refusal_reported = false;   ///< B1: the no-virial error is printed once per instance
    double           m_host_ewald_energy = 0.0;
    // Claude Generated (Nov 2026, TODO #35 GPU addendum): rev_cation_nonbonded hybrid - the cation induction and
    // Born-Mayer wall (FFWorkspace::evaluateCationTermsHost, O(n_cations N)) on the host, added to the device result.
    bool             m_cation_hybrid = false;
    double           m_host_cation_energy = 0.0, m_host_cation_ind = 0.0, m_host_cation_wall = 0.0;
    GeoGradMatrix    m_host_cation_grad;     ///< N x 3, Eh/Bohr; pre-allocated before the device init
    // Claude Generated (Nov 29, 2026, GPU parity, docs/REV_GFNFF_GPU.md section 10): switches that change the Phase-2
    // charges themselves. coulomb_14_oo_scale (scaled pairs in the EEQ matrix and the Coulomb kernel) and
    // rev_frag_soft_charge (soft fragment constraint, dense KKT with the contact Laplacian) take the host EEQ route
    // (eeqCpuFragmentRoute: the CPU solver with the same pairs / Laplacian); the host adds the (s - 1) pair correction of
    // the Coulomb kernel, the soft transfer energy and its gradient, and the rev_charge_state_ref offset.
    bool             m_host_eeq_route = false;    ///< C14 or SOFT: Phase-2 EEQ on the host every call
    bool             m_c14_host = false;          ///< coulomb_14_oo_scale with listed pairs
    bool             m_soft_host = false;         ///< rev_frag_soft_charge can act on this system
    bool             m_csr_host = false;          ///< rev_charge_state_ref acts on this system
    double           m_host_charge_terms_energy = 0.0, m_host_c14_energy = 0.0;
    GeoGradMatrix    m_host_charge_terms_grad;    ///< N x 3, Eh/Bohr; pre-allocated before the device init
    // Claude Generated (Nov 2026, revgfnff GPU hybrid, docs/REV_GFNFF_GPU.md): the rev family on the GPU. The device runs
    // the plain-gfnff kernels of CN, EEQ, Coulomb, dispersion, H/X-bonds and BATM; the host FFWorkspace of m_gfnff
    // (setHostHybridTerms) evaluates the rev-modified terms - bonded terms with the continuous bond order, well forms and
    // valence share, both repulsion lists with the blend, E_over, hbcoop/hbq/ionq2 and the cation terms - at the device CN;
    // energy and gradient (Eh/Bohr) are added here, the bond dE/dCN goes into the device CN chain rule (setHostDEdcn).
    bool             m_rev_hybrid = false;
    double           m_host_rev_energy = 0.0;
    FFEnergyComponents m_host_rev_comp;
    GeoGradMatrix    m_host_rev_grad;        ///< N x 3, Eh/Bohr; pre-allocated before the device init
    bool             m_rev_over_on_device = false;   ///< Nov 17, 2026 (M2): E_over on the device (PARAM rev_gpu_over)
    std::vector<double> m_rev_over_val;               ///< Nov 17, 2026 (M2): val_i of the step (FFWorkspace::overCoordinationValence)
    // Claude Generated (Nov 17, 2026, M4, docs/REV_GFNFF_GPU.md section 9): hb_coop_term / hb_qassist on the device
    // (PARAM rev_gpu_hb); the candidates follow the host H-bond list (FFWorkspace::hbListVersion()).
    bool             m_rev_hb_device = false;
    unsigned long    m_revhb_version = ~0ul;
    // Claude Generated (Dec 4, 2026, docs/REV_GFNFF_REACT_GPU.md): topology_mode react on the hybrid (PARAM rev_gpu_react).
    // A step without a stage-1b transition in flight runs the hybrid on the slot topology; the device workspace follows
    // the slot (FFWorkspace::topologyGeneration()). A step with a transition in flight is evaluated by the host CPU code.
    bool             m_rev_react = false;
    unsigned long    m_react_dev_gen = ~0ul;       ///< slot generation the device workspace was built for
    long             m_react_host_steps = 0;       ///< energy calls evaluated on the host (transition in flight)
    long             m_react_dev_steps = 0;        ///< energy calls on the hybrid
    long             m_react_dev_rebuilds = 0;     ///< device workspace rebuilds after a slot change
    double           m_react_rebuild_ms = 0.0, m_react_host_ms = 0.0;
    bool             m_react_force_list_upload = false;   ///< upload the host HB/XB lists after a device rebuild
    bool             m_react_last_host = false;           ///< the last call was evaluated on the host
    std::vector<double> m_react_eeq_chi, m_react_eeq_gam; ///< Phase-2 chi/gam on the device (empty = the slot snapshot's)
    long             m_react_eeq_uploads = 0;             ///< per-call chi/gam uploads (changed values)
    void configureRevHybridDevice(bool announce);   ///< device side of the rev hybrid (set-up and after a react rebuild)
    bool rebuildReactDevice(const GeoGradMatrix& geom_bohr);
    double reactHostStep(bool gradient);
    void reportReactSummary() const;
    /// topology-constant device EEQ inputs: the react slot's captured set with rev_gpu_react (the CPU solve uses the slot's
    /// inputs, rev_react_eeq_sync), else prepareEEQParametersForGPU() of the cached topology as before
    GFNFF::EEQGPUParams deviceEEQTopologyParams(int natoms) const;
    // Claude Generated (Nov 2026, GPU frag-charge placement, docs/FRAG_CHARGE_MODEL.md "GPU"): a charged
    // multi-fragment system whose frag_charge_model ensemble plan is ONE variant of weight 1 runs on the device with
    // that variant's fragment override (the ensemble energy is then exactly the variant's); the reference-rule
    // instance is kept only when its placement differs, for the re-plan at the displacement trigger.
    bool                   m_frag_placement_on = true;     ///< -gfnff.gpu_frag_charge_placement (false: old CPU fallback)
    bool                   m_frag_override_active = false; ///< m_gfnff carries the ensemble placement as its override
    std::string            m_frag_placement_key;           ///< key of the placement the device runs ("" = not an ensemble case)
    std::unique_ptr<GFNFF> m_frag_plan_master;             ///< reference-rule instance for the re-plan (override case only)
    int                    m_frag_plan_changes = 0;        ///< re-plans whose result differed from the placement run
    Matrix           m_host_ewald_grad;      ///< N x 3, Eh/Bohr (the device gradient unit); pre-allocated
    // gpu_box S1 (Nov 2026): virial of the periodic hybrid and the cell-change bookkeeping of NPT
    // merge of devel/methods (Nov 24, 2026): the virial parts of the host side of a periodic hybrid step, kept apart
    // because the rev host part (FFWorkspace::calculate on the same workspace) overwrites the workspace virial
    FFVirialComponents m_host_ewald_vc;      ///< virialComponents() right after evaluateEwaldCoulomb (coulomb, coulomb_bg)
    FFVirialComponents m_host_rev_virial;    ///< host rev part (bonded, share, E_over, hbcoop/hbq on the host, cation terms)
    bool             m_host_ewald_virial_ok = false, m_host_rev_virial_ok = false;
    curcuma::ewald::EwaldEnergyTerms m_host_ewald_terms;
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3): device Ewald (pair list, kernel, phase table, operator
    /// of the periodic pcg, energy/gradient/virial at fixed charges), handed to the host GFNFF (setEwaldDeviceOps);
    /// nullptr = host Ewald (S2), also with -gfnff.gpu_ewald_device false.
    std::unique_ptr<curcuma::ewald::EwaldDeviceOps> m_ewald_device;
    double m_eeq_route_cn_ms = 0.0;           ///< STEPPHASE_EEQ diagnostics: CN download of the host EEQ route
    GFNFF::PrepTiming m_eeq_route_timing;     ///< STEPPHASE_EEQ diagnostics: prepareCNAndEEQ split
public:
    /// True when the periodic hybrid evaluates its Ewald sum on the device (A2/S3).
    bool deviceEwaldActive() const { return m_ewald_device != nullptr; }
    const curcuma::ewald::EwaldDeviceOps* deviceEwald() const { return m_ewald_device.get(); }
private:

    // Claude Generated (Sep 2026): GPU-path per-phase wall-clock breakdown, so
    // getLastPrepTiming() reports real numbers instead of the CPU PrepTiming's zeros
    // (prepareCNAndEEQ is always called with skip_eeq=true on this path — see
    // calculateEnergy() below — so its own m_last_prep_timing.eeq_solve etc. stay 0).
    // These std::chrono timestamps were already taken unconditionally on every step
    // (used only for the verbosity>=2 printout below); storing them costs nothing
    // extra and the fields are populated every call — zero-cost is enforced at the
    // CALLER (simplemd.cpp only invokes LastPrepTiming() when md_diagnostics_timing
    // is set), not here.
    struct GpuPrepTiming {
        double cn = 0.0;              ///< GPU CN kernel launch (host wall-clock)
        double dlogdcn = 0.0;         ///< dlogdcn / CN-pair-list setup (gradient only)
        double hb_cn = 0.0;           ///< per-bond HB coordination number kernel
        double hbxb = 0.0;            ///< dynamic HB/XB re-detection
        // Claude Generated (Oct 2026): host-side list refreshes that were inside "total" but in no
        // named phase (step-time spikes of 35 ms / 180 ms on urea400-water1000, see Labor journal).
        double pre = 0.0;             ///< setGeometry + react topology + displacement check, before the CN launch
        double rep_update = 0.0;      ///< non-bonded repulsion pair-list refresh (step 2d)
        // Claude Generated (Oct 2026): split of hbxb (host detection / bond cross reference / device uploads)
        double hb_detect = 0.0;       ///< updateHBXBIfNeeded(): trigger test + host detection of the HB/XB lists
        double hb_rebuild = 0.0;      ///< rebuildBondHBData(): bond-HB cross reference (host)
        double hb_upload = 0.0;       ///< updateHBonds/XBonds/HBAlphaPairs/BondHBMetadata: device uploads
        double rep_upload = 0.0;      ///< part of rep_update spent in the device upload (rest: host list generation)
        double rep_pairs = 0.0;       ///< non-bonded repulsion pairs after the last refresh (count, not ms)
        double disp_update = 0.0;     ///< D4 dispersion pair-list refresh incl. device rebuild (step 2e)
        double coul_update = 0.0;     ///< Coulomb pair-list refresh (step 2e)
        double launch = 0.0;          ///< charge-independent GPU kernel launch overhead
        double eeq_solve = 0.0;       ///< EEQ Phase 2 solve — GPU Schur/PCG or CPU fallback
        double host_ewald = 0.0;      ///< S2 (Nov 2026): host Ewald Coulomb pair energy + gradient (periodic hybrid only)
        double coulomb_postprocess = 0.0; ///< Coulomb kernel + postprocess + D2H download
        double total = 0.0;           ///< calculateEnergy() wall time (excl. topology/paramgen)
    } m_last_gpu_prep_timing;

    // CN chain-rule pair list: built on the device (generateCNPairListOnGPU()); this flag
    // records whether the current list is valid.
    bool                m_cn_pairs_generated = false;

    // Task #10 (Jun 2026): CN-derivative pair-list regen controls (from PARAMs)
    bool                m_cn_pair_regen = true;       ///< regen on topology displacement
    int                 m_cn_pair_regen_every = 0;    ///< force regen every N grad steps (0=off)
    double              m_cn_pair_cutoff_factor = 2.5;///< cutoff = factor*(rcov_i+rcov_j)
    long                m_cn_pair_grad_steps = 0;     ///< gradient-step counter for regen_every
    // K1 (Oct 2026, Claude Generated): Verlet skin of the CN pair list (gpu_cn_pair_skin_bohr).
    // < 0: legacy (rebuild whenever the 0.5 Bohr topology check fires, i.e. every MD step).
    double              m_cn_pair_skin = 1.0;         ///< skin in Bohr, list cutoff + 2*skin
    double              m_cn_pair_max_disp = 0.0;     ///< allowed displacement since the last build (Bohr)
    // K2/K3 (Oct 2026, Claude Generated): stream overlap switches (gpu_eeq_overlap, gpu_dispersion_overlap).
    bool                m_eeq_overlap = true;         ///< K3: device ppcg waits on the EEQ-input event, not on dc6dcn
    bool                m_disp_overlap = true;        ///< K2: gradient k_dispersion right after dc6dcn
    bool                m_eeq_priority_set = false;   ///< K2/K3: EEQ stream priority raised once

    // GPU CN result (always used — GPU CN is the default path)
    Vector              m_gpu_cn_final;        ///< Cached GPU CN result

    // RMSD-based EEQ lazy refactorization (Apr 2026)
    // Caller tracks geometry RMSD from last full Cholesky refactorization.
    // m_eeq_rmsd_threshold == 0.0 → always refactorize (default, matches reference).
    // m_eeq_rmsd_threshold >  0.0 → lazy: reuse L when per-atom RMSD < threshold (Bohr).
    double m_eeq_rmsd_threshold = 0.0;  ///< Bohr; from eeq_rmsd_threshold param
    Matrix m_eeq_ref_geom;              ///< geometry (Bohr) at last EEQ refactorization
    bool   m_eeq_has_ref_geom = false;

    // EEQ Coulomb-matrix distance cutoff (Bohr). Default 0 = no cutoff, matches Fortran
    // goed_gfnff. Set non-zero only for performance experiments — produces HF-inconsistent
    // gradients vs. the un-truncated Coulomb energy and degrades MD energy conservation.
    double m_eeq_distance_cutoff = 0.0;  ///< Bohr; from eeq_distance_cutoff param

    // WP7-B (May 2026): GPU EEQ solver strategy for nfrag>1 systems.
    // SchurCholesky → WP5-A (nfrag=1) / WP7-A (nfrag>1) — exact, full N×N Cholesky.
    // Batched      → WP7-B (nfrag>1)                   — per-fragment Cholesky, drops cross-fragment Coulomb.
    // PCG          → WP7-C (nfrag>1)                   — iterative O(k·N²), warm-started.
    // LU           → dense LU of the augmented system (CUDA only, Oct 2026).
    // LDLT         → Bunch-Kaufman LDL^T of A_nn + Schur (CUDA only, Oct 2026).
    // Sytrf        → sytrf/sytrs (upper) of the augmented system, the reference solve (CUDA and ROCm, Nov 2026;
    //                ROCm: device dsytrf + host dsytrs; CUDA: run on an RTX 5080 Nov 17, 2026, eeq_sytrf_cuda).
    // Auto        → EEQSolver::resolveMethod (ppcg above the size thresholds, else cholesky).
    EEQSolveMethod m_eeq_strategy = EEQSolveMethod::Auto;
    /// Claude Generated (Oct 2026): energy criterion of the batched solver on the GPU path. Rebuilds
    /// the residual r = A q_b - x of the full EEQ system on the host (one O(N^2) pass, once per
    /// topology) from the device alpha/gam/rhs and the accepted batched charges, then
    /// EEQSolver::estimateBatchedError(); warns above eeq_batched_max_error_eh.
    void estimateBatchedErrorOnHost(int N, double cutoff_sq)
    {
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<double> alpha(N), gam(N), rhs(N);
        Backend::downloadDoubles(alpha.data(), m_gpu_workspace->getDeviceAlphaPtr(), N);
        Backend::downloadDoubles(gam.data(), m_gpu_workspace->getDeviceGamPtr(), N);
        Backend::downloadDoubles(rhs.data(), m_gpu_workspace->getDeviceRHSPtr(), N);
        const GeoGradMatrix& g = m_gfnff->getGeometryBohr();
        const std::vector<double>& q = m_eeq_charges_gpu;
        constexpr double tsqrt2pi = 0.797884560802866;   // as in k_eeq_build_matrix
        auto elem = [&](int i, int j) -> double {
            if (i == j) return gam[i] + tsqrt2pi / std::sqrt(alpha[i]);
            const double dx = g(i, 0) - g(j, 0), dy = g(i, 1) - g(j, 1), dz = g(i, 2) - g(j, 2);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (cutoff_sq > 0.0 && r2 > cutoff_sq) return 0.0;
            const double r = std::sqrt(r2);
            return std::erf(r / std::sqrt(alpha[i] + alpha[j])) / r;
        };
        Vector res(N);
        for (int i = 0; i < N; ++i) res(i) = elem(i, i) * q[i] - rhs[i];
        for (int i = 1; i < N; ++i)
            for (int j = 0; j < i; ++j) {
                const double a = elem(i, j);
                res(i) += a * q[j];
                res(j) += a * q[i];
            }
        std::vector<std::vector<int>> frag_atoms(m_eeq_nfrag);
        for (int i = 0; i < N && i < static_cast<int>(m_eeq_fraglist.size()); ++i) {
            const int f = m_eeq_fraglist[i] - 1;
            if (f >= 0 && f < m_eeq_nfrag) frag_atoms[f].push_back(i);
        }
        const double dE = EEQSolver::estimateBatchedError(res, frag_atoms, elem);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (dE > m_eeq_batched_max_error)
            CurcumaLogger::warn(fmt::format(
                "EEQ batched (final charges, GPU): estimated energy error from the dropped inter-fragment coupling "
                "{:.2e} Eh > eeq_batched_max_error_eh {:.1e} Eh; cholesky or ppcg give the exact charges",
                dE, m_eeq_batched_max_error));
        else if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("EEQ batched (final charges, GPU): estimated energy error {:.2e} Eh ({:.1f} ms)", dE, ms));
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info(fmt::format("EEQ batched error estimate (GPU path, host) took {:.1f} ms", ms));
    }

    // Oct 2026: energy criterion for the explicit batched solver (replaces eeq_batched_min_distance).
    /// -gfnff.cuda_eeq_fp32: true, false or auto (Backend::eeq_fp32_default); gfnff scope first, then top level. An unknown
    /// value is an error. Claude Generated (Dec 2026).
    bool eeqFp32Wanted() const
    {
        const char* k = "cuda_eeq_fp32";
        const json* v = nullptr;
        if (m_parameters.is_object()) {
            if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object() && m_parameters["gfnff"].contains(k))
                v = &m_parameters["gfnff"][k];
            else if (m_parameters.contains(k))
                v = &m_parameters[k];
        }
        if (!v) return Backend::eeq_fp32_default;
        if (v->is_boolean()) return v->get<bool>();
        if (v->is_number()) return v->get<double>() != 0.0;
        const std::string s = v->is_string() ? v->get<std::string>() : v->dump();
        if (s == "auto") return Backend::eeq_fp32_default;
        if (s == "true" || s == "1") return true;
        if (s == "false" || s == "0") return false;
        throw std::invalid_argument("-gfnff.cuda_eeq_fp32: '" + s + "' is not one of true, false, auto");
    }

    double m_eeq_batched_max_error = 1e-6;   ///< eeq_batched_max_error_eh; 0 = no estimate
    bool   m_eeq_batched_check_pending = true; ///< estimate after the next batched solve (set per topology)


    // WP7-C (May 2026): GPU PCG parameters (mirror CPU EEQSolver defaults).
    int    m_eeq_pcg_max_iter   = 200;     ///< per-PCG-call iteration cap
    double m_eeq_pcg_tolerance  = 1e-10;   ///< convergence tolerance on |r|
    // Sep 2026 (curcuma EEQ-Löser-Benchmark): block-Jacobi preconditioner size gates — see
    // eeq_solver.h PARAM gpu_block_jacobi_max_frag_atoms / gpu_block_jacobi_max_nfrag.
    int    m_eeq_block_jacobi_max_frag_atoms = 300;
    int    m_eeq_block_jacobi_max_nfrag      = 400;

    // WP7-E (Sep 2026): GPU projected PCG — single-solve replacement for WP7-C's
    // nfrag+1-solves loop on many-fragment, large systems (curcuma EEQ-Löser-Benchmark).
    // Reuses the CPU EEQSolver's own ppcg PARAMs so CPU/GPU auto-selection agree.
    int    m_eeq_ppcg_max_iter   = 500;
    double m_eeq_ppcg_tolerance  = 1e-10;  ///< GPU tol is absolute on |r| (unlike CPU's relative eeq_ppcg_tol)
    int    m_eeq_ppcg_min_nfrag  = 1;      ///< Auto strategy: prefer ProjectedPCG over PCG when nfrag>=this
    int    m_eeq_ppcg_min_atoms  = 500;    ///< ... and N>=this
    // Claude Generated (Oct 2026): local-inverse preconditioner of WP7-E (eeq_ppcg_precond localinv).
    // CUDA and ROCm (Oct 2026): built on the device (requestLocalInverseDeviceBuild, default,
    // has_localinv_device_build) or, with -gfnff.dev_localinv_host_build=1 or the CUDA multi-GPU split,
    // on the host by EEQSolver::buildLocalInverse and uploaded as CSR (has_localinv_upload).
    bool   m_eeq_localinv = false;
    double m_eeq_localinv_radius = 8.0;
    double m_eeq_localinv_ext = 10.0;
    double m_eeq_localinv_rebuild = 1.0;
    bool   m_eeq_localinv_clamp = true;        ///< eeq_localinv_clamp (Dec 2026): repair a rejected G by the row-sum clamp
    bool   m_eeq_li_clamp_sticky = false;      ///< a host build needed the clamp once: later host builds clamp at once
    long   m_eeq_li_clamps = 0;                ///< host builds clamped
    long   m_eeq_li_seen_clamps = 0;           ///< device clamps already reported
    int    m_eeq_localinv_threads = 1;
    int    m_host_threads = 1;   ///< -threads: host threads of the staged list upload (Oct 2026)
    std::shared_ptr<LocalInversePreconditioner> m_eeq_li;   ///< last build (host: G, H, S; device: geometry only)
    long   m_eeq_li_builds = 0, m_eeq_li_failures = 0;
    double m_eeq_li_build_ms = 0.0;
    long   m_eeq_li_seen_dev_builds = 0, m_eeq_li_seen_dev_failures = 0, m_eeq_li_seen_runtime = 0;
    static constexpr int kLocalInvMaxNfrag = 4096;   ///< host build: dense S^-1 on the device, nfrag^2 doubles (128 MB here)
    /// Builds (or keeps) the local inverse for the current geometry and uploads it; on any failure the
    /// device solver runs with the diagonal Jacobi. Same rebuild rule as the CPU solver.
    void prepareLocalInverseGPU(int N, double cutoff_sq);
    /// After a WP7-E solve: books device builds/rejections and reports every Jacobi re-solve as a
    /// GPU fallback (curcuma::reportGpuFallback, -gpu_strict). Claude Generated (Oct 2026).
    void finishLocalInverseGPU();
    /// true when the local inverse for N atoms is built on the device (backend has the device build,
    /// -gfnff.dev_localinv_host_build unset, and the solver can build it, e.g. no multi-GPU split).
    /// Claude Generated (Oct 2026).
    bool localInverseDeviceBuildSelected(int N) const
    {
        if constexpr (Backend::has_localinv_device_build) {
            static const bool host_build_env = [] { const char* e = curcuma::gfnff::devopt("dev_localinv_host_build"); return e && *e && *e != '0'; }();
            return !host_build_env && m_eeq_gpu && m_eeq_gpu->localInverseDeviceBuildPossible(N);
        } else {
            (void)N;
            return false;
        }
    }

    // Deliverable 3 (Jun 2026): fragment count at/above which the device EEQ solve is
    // replaced by the exact CPU PCG/block-Jacobi solver. The device path does a dense
    // N x N Cholesky for nfrag>1 (O(N^3), intractable for solvent boxes); the CPU PCG is
    // O(N^2 k) and exact. 0 = always use the device solve (CUDA default, which has the
    // device Schur paths). From eeq_rocm_cpu_fragment_threshold; the traits supply the
    // per-backend default (0 for CUDA, 16 for ROCm).
    int    m_eeq_cpu_fragment_threshold = Backend::default_eeq_cpu_fragment_threshold;
    /// Claude Generated (Oct 2026), ROCm: eeq_rocm_cpu_fragment_threshold given explicitly. Then
    /// nfrag >= threshold always takes the CPU EEQ (the pre-Oct-2026 route), also when the solver
    /// resolves to ppcg; by default the device projected PCG runs there.
    bool   m_eeq_cpu_route_forced = false;

    bool m_split_configured = false;  ///< Claude Generated (Sep 2026): multi-GPU split set up
    bool m_split_reported = false;
    int  m_calc_count = 0;  ///< counts calculateEnergy() calls; first 5 always print timing

    // Claude Generated (Sep 2026): setForcePhaseTiming(true) (from -md_diagnostics_timing)
    // used to be silently overridden every step by the unconditional
    // `setRecordKernelTimings(verbosity >= 2)` at the top of calculateEnergy() below, so a
    // GFN-FF MD run at the normal (< 2) MD verbosity never recorded GPU kernel timings even
    // though it had asked to. Mirrors GFNFF::m_force_phase_timing's do_timing OR-pattern.
    bool m_force_phase_timing = false;

    /// Claude Generated (Dec 2026): VRAM report (-gfnff.dev_vram=1 or verbosity >= 3), printed only, no numerical
    /// effect. Lists the device buffers of workspace and EEQ solver (backends with deviceMemoryReport(), CUDA) and the
    /// device memory in use (GPUUtils::getGPUMemoryInfo) after the set-up, after calls 1 and 2 and whenever a later call
    /// exceeds the previous maximum. A backend without the member (ROCm) prints nothing.
    void reportDeviceMemory(const std::string& phase);
    /// Called at every exit of calculateEnergy() (scope guard); decides whether a report is due.
    void reportDeviceMemoryAfterCall() noexcept;
    std::size_t m_vram_baseline_used = 0;   ///< device memory in use before the workspace set-up (context, other processes)
    std::size_t m_vram_max_used = 0;        ///< largest value seen by the report so far
    long m_vram_calls = 0;                  ///< calculateEnergy() calls seen by the report

    /// Claude Generated (Sep 2026): WP-A on-device D4 pair-list build from the host generator's
    /// current CN + Gaussian weights (factored out of initGPUWorkspace() so the skin-triggered
    /// rebuild of GFNFF::updateDispersionPairsIfNeeded() can repeat it).
    void buildDispersionPairsOnDevice();
    /// Claude Generated (Nov 2026, S1): cell (or the "no cell" state) into the device constant memory.
    void uploadCellToDevice();
    /// Claude Generated (Nov 2026, S1; A1 helper): tables, radius and volume of the device D4 tail from the host set-up.
    void uploadDispersionTailToDevice();
    /// Claude Generated (Nov 2026, A1): after a cell change (GFNFF::updateCell, barostat) or the radius freeze: device
    /// tail (1/V, r_c), CN pair list and graphs; the host decisions rebuild the D4/repulsion/HB lists (pending flag).
    void followHostCellChanges();
    /// Claude Generated (Nov 2026, A1): device virial + host Ewald virial -> FFWorkspace::setHybridVirial.
    void assembleHybridVirial();
    int    m_seen_cell_updates = 0;     ///< A1: GFNFF::cellUpdateCount() the device state belongs to
    double m_seen_tail_rc = -1.0;       ///< A1: D4 evaluation radius of the device tail tables
    /// Claude Generated (Oct 2026): compare the device H-bond list with detectHydrogenBondsNative() (sets, case 1
    /// with A < B); prints a summary to stderr and warns on a difference (-gfnff.gpu_hb_detect_verify).
    void verifyDeviceHBList(const std::vector<int>& di, const std::vector<int>& dj, const std::vector<int>& dk,
                            const std::vector<int>& dcase, const std::vector<int>& dparent);
    bool m_disp_pairs_on_device = false;  ///< WP-A mode active (gpu_disp_pairs_on_device)
    bool m_skew_input = false;  ///< setMolecule: skewed (non-orthorhombic) user cell; configureHostInstance keeps the host D4 list (merge M6)
    bool m_disp_pairs_requested = false;  ///< the D4 pair list is built on the device (setting, backend default, ROCm env)
    bool m_hb_detect_on_device = false;   ///< Oct 2026: H-bond triples enumerated on the device (gpu_hb_detect_on_device)
    bool m_hb_detect_verify = false;      ///< compare the device list with the host detection at every refresh
    bool m_rep_pairs_on_device = false;   ///< Oct 2026: non-bonded repulsion list rebuilt on the device (gpu_rep_pairs_on_device)
};

// ---------------------------------------------------------------------------
// Constructor
// ---------------------------------------------------------------------------

/// Claude Generated (Sep 2026, F-16): -gfnff.dev_gpu_leak=1 restores the old deliberate leak
/// of the host GFNFF object and parameter set (safety valve for the unresolved F-Q9 heap issue).
inline bool gfnffGpuLeakRequested()
{
    static const bool leak = [] {
        const char* e = curcuma::gfnff::devopt("dev_gpu_leak");
        return e && *e && std::string(e) != "0";
    }();
    return leak;
}

template <class Backend>
GFNFFGpuMethodImpl<Backend>::GFNFFGpuMethodImpl(const std::string& method_name,
                                                      const json& config)
    : m_parameters(config)
    , m_method_name(method_name)
{
    curcuma::gfnff::loadDevOptions(config);   // Dec 2026: -gfnff.dev_* options, before the first read
    // Claude Generated (April 2026): Read accuracy-related flags for GPU fallback behavior
    // config.value("gfnff", config) falls back to config itself so top-level CLI params work.
    json gfnff_cfg = config.value("gfnff", config);
    m_allow_unconverged_charges = gfnff_cfg.value("allow_unconverged_charges", false);   // re-read below with the eeq_solver scope first
    m_skip_phase2 = gfnff_cfg.value("skip_phase2", false);                               // re-read below with the eeq_solver scope first
    // eeq_rmsd_threshold: per-atom RMSD (Bohr) below which the Cholesky factor is reused.
    // 0.0 (default) = always refactorize, matches reference CPU behavior exactly.
    // Suggested MD value: 0.05–0.10 Bohr (saves ~12 ms/step when geometry barely changes).
    m_eeq_rmsd_threshold = gfnff_cfg.value("eeq_rmsd_threshold", 0.0);

    // EEQ Coulomb-matrix distance cutoff (Bohr). Default 0 = no cutoff, matches Fortran
    // goed_gfnff (gfnff_engrad.F90:1274-1391) and the CPU EEQSolver default. Non-zero
    // values violate Hellmann-Feynman vs. the full Coulomb energy → MD energy drift.
    // Read below through eeq_value() (eeq_solver scope first).

    // WP7-B/C (May 2026): EEQ solver strategy for nfrag>1.
    //   "cholesky" / "schur_cholesky" → WP5-A/WP7-A (exact, default).
    //   "batched"                     → WP7-B per-fragment Cholesky (drops cross-fragment Coulomb).
    //   "pcg"                         → WP7-C iterative PCG (warm-started).
    //   "auto"                        → EEQSolver::resolveMethod (ppcg by eeq_ppcg_min_atoms/min_nfrag, else cholesky).
    //   "lu" / "ldlt"                 → device LU / LDL^T (CUDA only; other backends reject them, EEQSolver::gpuSupports).
    //   "sytrf"                       → augmented reference solve (CUDA and ROCm, Nov 2026).
    // WP7-E: reuses the CPU EEQSolver's ppcg PARAMs (eeq_solver.h) for both the iteration
    // cap and the Auto-strategy nfrag/atom thresholds, so CPU and GPU agree on when to
    // prefer projected PCG. Note m_eeq_ppcg_tolerance is an ABSOLUTE tolerance on |r| (GPU
    // convention, like m_eeq_pcg_tolerance above) whereas the CPU's eeq_ppcg_tol is relative
    // (tol*(|b|+1)) — same PARAM value, different meaning; read as pcg_tolerance's GPU sibling.
    // Claude Generated (Sep 2026): these PARAMs belong to eeq_solver (eeq_solver.h) and the CPU
    // EEQSolver reads them from that scope. Read them from there first, so the same flag
    // (-eeq_solver.eeq_ppcg_min_nfrag 0 = exact solve) steers CPU and GPU alike.
    auto eeq_value = [&](const char* key, auto dflt) {
        const json* scopes[2] = {
            gfnff_cfg.contains("eeq_solver") ? &gfnff_cfg.at("eeq_solver") : nullptr,
            config.contains("eeq_solver") ? &config.at("eeq_solver") : nullptr };
        for (const json* scope : scopes) {
            if (scope && scope->is_object() && scope->contains(key))
                return scope->value(key, dflt);
        }
        return gfnff_cfg.value(key, dflt);
    };
    // Claude Generated (Oct 26, 2026): -eeq_solver.skip_phase2 and -eeq_solver.allow_unconverged_charges steered the CPU
    // EEQSolver but not this wrapper, which read the gfnff scope only (GPU MD of peo201-chain: -eeq_solver.skip_phase2 true
    // changed the first CPU step and left the device EEQ on, -gfnff.skip_phase2 true bypassed it).
    m_allow_unconverged_charges = eeq_value("allow_unconverged_charges", false);
    m_skip_phase2 = eeq_value("skip_phase2", false);
    // Claude Generated (Sep 28, 2026, docs/MULTI_GPU_GAPS.md X-1): the solver keys below are
    // eeq_solver PARAMs since the parameter parser registers multi-line PARAMs, so a flat flag
    // (-pcg_tolerance 1e-12) is routed to the eeq_solver scope. Read that scope first, like the
    // CPU solver, then gfnff; the GPU keeps its own fallback defaults.
    {
        std::string strategy_str = eeq_value("solve_method", gfnff_cfg.value("solve", std::string("auto")));
        m_eeq_strategy = EEQSolver::parseSolveMethod(strategy_str);
    }
    // Dec 2026 (lgfnff LG0a): eeq_distance_cutoff comes from GFNFF::cutoffs() (set below, after m_gfnff exists),
    // the same value as the CPU EEQ solver and the explicit Coulomb pair list.
    m_eeq_batched_max_error = eeq_value("eeq_batched_max_error_eh", 1e-6);
    m_eeq_pcg_max_iter   = eeq_value("max_pcg_iterations", 200);
    m_eeq_pcg_tolerance  = eeq_value("pcg_tolerance", 1e-10);
    m_eeq_block_jacobi_max_frag_atoms = eeq_value("gpu_block_jacobi_max_frag_atoms", 300);
    m_eeq_block_jacobi_max_nfrag      = eeq_value("gpu_block_jacobi_max_nfrag", 400);
    m_eeq_ppcg_max_iter  = eeq_value("eeq_ppcg_max_iter", 500);
    m_eeq_ppcg_tolerance = eeq_value("pcg_tolerance", 1e-10);
    m_eeq_ppcg_min_nfrag = eeq_value("eeq_ppcg_min_nfrag", 1);
    m_eeq_ppcg_min_atoms = eeq_value("eeq_ppcg_min_atoms", 500);
    {   // Oct 2026: local-inverse preconditioner (same PARAMs and validation as the CPU EEQSolver)
        const std::string pc = eeq_value("eeq_ppcg_precond", std::string("localinv"));
        if (pc == "localinv") m_eeq_localinv = true;
        else if (pc != "diag")
            throw std::invalid_argument(fmt::format("eeq_ppcg_precond '{}' unknown (valid: diag, localinv)", pc));
        m_eeq_localinv_radius  = eeq_value("eeq_localinv_radius_bohr", 8.0);
        m_eeq_localinv_ext     = std::max(eeq_value("eeq_localinv_ext_bohr", 10.0), m_eeq_localinv_radius);
        m_eeq_localinv_rebuild = eeq_value("eeq_localinv_rebuild_bohr", 1.0);
        m_eeq_localinv_clamp   = eeq_value("eeq_localinv_clamp", true);
        if (config.contains("threads") && config["threads"].is_number())
            m_eeq_localinv_threads = std::max(1, static_cast<int>(config["threads"].get<double>()));
        m_host_threads = m_eeq_localinv_threads;
    }
    {   // Claude Generated (Dec 18, 2026): CPU-only EEQ opt-ins are not read by the device EEQ. They used to be ignored
        // without a word on -gpu cuda|rocm; now a warning, and under -gpu_strict a stop (counted like a fallback).
        // They still act where the host EEQSolver solves (charges of the set-up geometry, which a single point reuses,
        // CPU fragment route, CPU fallback); the device projected PCG starts from the last charges, the periodic hybrid
        // uses eeq_ewald_extrapolation.
        std::string ignored;
        auto note = [&ignored](const std::string& s) { ignored += (ignored.empty() ? "" : ", ") + s; };
        const std::string extrap = eeq_value("eeq_extrapolation", std::string("none"));
        if (extrap != "none") note("eeq_extrapolation " + extrap);
        if (eeq_value("eeq_fp32", false)) note("eeq_fp32");
        if (eeq_value("eeq_matrix_free", false)) note("eeq_matrix_free");
        if (!ignored.empty()) {
            const std::string msg = fmt::format("GFN-FF {}: {} ignored by the device EEQ (CPU EEQ switches; they act "
                                                "only on host EEQ solves: set-up geometry, CPU fragment route, CPU fallback)", Backend::name, ignored);
            CurcumaLogger::warn(msg);
            if (curcuma::gpuStrict()) curcuma::reportGpuFallback("GFN-FF: CPU-only EEQ switch on the GPU path", msg);
        }
    }

    // Claude Generated (Sep 2026, multi-GPU): `gpu_device` (global CLI key, set per worker by
    // the batch capabilities) pins this method to one device. Everything below that allocates
    // on the device (workspace, EEQ solver, constant tables) is created after this bind.
    // An invalid index throws; the plugin entry point turns that into nullptr -> CPU fallback.
    if (config.contains("gpu_device")) {
        const auto& v = config["gpu_device"];
        if (v.is_number()) m_gpu_device = static_cast<int>(v.get<double>());   // CLI stores 3.0
        else if (v.is_string() && !v.get<std::string>().empty()) m_gpu_device = std::stoi(v.get<std::string>());
    }
    if (m_gpu_device >= 0) {
        const int count = Backend::deviceCount();
        if (m_gpu_device >= count || !Backend::setDevice(m_gpu_device))
            throw std::runtime_error(std::string(Backend::name) + " device " + std::to_string(m_gpu_device)
                                     + " is not available (" + std::to_string(count) + " visible)");
    }

    // Claude Generated (Nov 2026, GPU frag-charge placement): -gfnff.gpu_frag_charge_placement (PARAM, gfnff.h); the
    // gfnff scope wins over the top level, false restores the counted CPU fallback for every charged multi-fragment system.
    m_frag_placement_on = config.value("gpu_frag_charge_placement", true);
    if (config.contains("gfnff") && config["gfnff"].is_object())
        m_frag_placement_on = config["gfnff"].value("gpu_frag_charge_placement", m_frag_placement_on);

    m_gfnff = std::make_unique<GFNFF>(config);
    m_eeq_distance_cutoff = m_gfnff->cutoffs().eeq_distance_cutoff;   // LG0a: 0 = no cutoff
}

// ---------------------------------------------------------------------------
// Destructor — controlled teardown to survive CUDA heap corruption
// ---------------------------------------------------------------------------

template <class Backend>
GFNFFGpuMethodImpl<Backend>::~GFNFFGpuMethodImpl()
{
    reportReactSummary();   // Dec 4, 2026 (rev_gpu_react): one line at verbosity >= 1, nothing otherwise
    // Claude Generated (Oct 2026): the HB energy source captures this object; unregister it first, so a
    // GFNFF that outlives the wrapper (-gfnff.dev_gpu_leak) never calls into a destroyed one.
    if (m_gfnff)
        m_gfnff->setHBondEnergySource({}, {});
    if (m_gfnff)
        m_gfnff->setEwaldDeviceOps(nullptr);   // A2/S3: the device Ewald is freed below, on the right device
    bindDevice();
    m_ewald_device.reset();

    // Destroy GPU workspace first (holds CUDA resources) - on the device that owns them.
    bindDevice();
    m_gpu_workspace.reset();

    // Claude Generated (Sep 2026, F-16): freed normally now (it used to be leaked, ~140 MB per
    // molecule of 1410 atoms, see m_gpu_params). -gfnff.dev_gpu_leak=1 keeps the old leak.
    if (gfnffGpuLeakRequested()) {
        (void)m_gpu_params.release();
        (void)m_gfnff.release();
    } else {
        m_gpu_params.reset();
        m_gfnff.reset();
    }
}

// ---------------------------------------------------------------------------
// setMolecule — init topology (CPU), then upload parameters to GPU
// ---------------------------------------------------------------------------

template <class Backend>
bool GFNFFGpuMethodImpl<Backend>::setMolecule(const Mol& mol)
{
    bindDevice();
    if (!m_gfnff) {
        m_has_error = true;
        m_error_message = "GFNFFGPUMethod: m_gfnff is nullptr";
        CurcumaLogger::error(m_error_message);
        return false;
    }

    // Claude Generated (Nov 2026, S0): defence in depth behind MethodFactory::periodicCellNeedsCpu(). EnergyCalculator and
    // the delta-ML base swap a GPU GFN-FF with a cell for the CPU method before this call; any other caller that hands a
    // periodic molecule to the device path would get a non-periodic energy without a message (no Ewald, no periodic
    // EEQ, plain distances in several kernels and the multi-GPU EEQ split). Refuse until the port (stages S1-S4) is done.
    // Nov 2026 (S1): released only behind -gfnff.gpu_periodic true on a backend whose kernels carry the minimum-image
    // frames (CUDA). With coulomb_ewald false the device Coulomb is a minimum-image pair sum (not the Ewald sum of the
    // CPU) and the EEQ non-periodic; the local terms (CN, D4 + tail, repulsion, bonded, HB/XB) are periodic.
    // Nov 2026 (S2): with coulomb_ewald true (the default) the periodic HYBRID: local terms on the device, periodic EEQ
    // (Ewald matrix, P1 pcg) and the Ewald Coulomb pair term on the host; hasPeriodicEnergy() is then true. The device
    // Ewald (S3) and the device periodic EEQ (S4) are not there yet.
    m_periodic_hybrid = false;
    // Claude Generated (Dec 2026, triclinic stages 1-4 of docs/GFNFF_TRICLINIC_PLAN_2026-12.md; stages 1-3 refused skewed cells here).
    // Dec 2026 (triclinic stage 4): CUDA runs skewed cells (reduced engine cell uploaded by uploadCellToDevice(), general
    // minimum image of applyMIC, cell lists and float pre-filters off for a non-diagonal lattice, skewed device Ewald and
    // PME in GfnffEwaldGPU, the D4 pair list from the host generator, whose exact minimum image covers build radii above
    // w_min/2). ROCm carries the same code (run on an RX 9060 XT, trait has_triclinic_cells).
    const bool skew_input = mol.m_has_pbc && !PBCUtils::isOrthorhombic(mol.m_unit_cell);
    m_skew_input = skew_input;  // read by configureHostInstance (merge M6)
    if (skew_input) {
        auto flag = [&](const char* k, bool d) {
            if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object() && m_parameters["gfnff"].contains(k))
                return m_parameters["gfnff"].value(k, d);
            return m_parameters.value(k, d);
        };
        if (!Backend::has_triclinic_cells) {
            m_has_error = true;
            m_error_message = std::string("GFNFFGPUMethod: skewed (non-orthorhombic) periodic cells are not supported on ") + Backend::name
                + " (docs/GFNFF_TRICLINIC.md); omit -gpu";
            CurcumaLogger::error(m_error_message);
            return false;
        }
        if (flag("coulomb", true) && !m_gfnff->coulombEwaldRequested()) {
            m_has_error = true;
            m_error_message = "GFNFFGPUMethod: a skewed periodic cell on the GPU needs coulomb_ewald true (the S1 minimum-image "
                              "pair Coulomb of coulomb_ewald false reaches beyond half the cell width, where fractional rounding "
                              "is not the nearest image); use the default or omit -gpu";
            CurcumaLogger::error(m_error_message);
            return false;
        }
    }
    if (mol.m_has_pbc) {
        const bool opt_in = m_gfnff->gpuPeriodicRequested();
        const bool ewald = m_gfnff->coulombEwaldRequested();
        // A2 (Nov 2026): a backend with the local terms but without the hybrid runs only the S1 mode (coulomb_ewald
        // false); the default coulomb_ewald true is refused there. B1 (Nov 24, 2026): ROCm has the hybrid.
        if (!opt_in || !Backend::has_periodic_local_terms || (ewald && !Backend::has_periodic_hybrid)) {
            m_has_error = true;
            if (!opt_in)
                m_error_message = "GFNFFGPUMethod: periodic cell set, but the GPU GFN-FF path is released only with "
                                  "-gfnff.gpu_periodic true (CUDA, ROCm: local terms on the device, periodic EEQ and Ewald "
                                  "Coulomb on the host); use the CPU method (omit -gpu) for periodic systems";
            else if (!Backend::has_periodic_local_terms)
                m_error_message = std::string("GFNFFGPUMethod: gpu_periodic is available on CUDA and ROCm only (S1/S2), not on ")
                                  + Backend::name + "; use the CPU method (omit -gpu) for periodic systems";
            else
                m_error_message = std::string("GFNFFGPUMethod: the periodic hybrid (periodic EEQ, Ewald Coulomb; "
                                  "coulomb_ewald true) is available on CUDA and ROCm only, not on ") + Backend::name
                                  + "; use the CPU method (omit -gpu), or -gfnff.coulomb_ewald false for the local terms "
                                    "with a minimum-image Coulomb and a non-periodic EEQ on the device";
            CurcumaLogger::error(m_error_message);
            return false;
        }
        if (ewald) {
            m_periodic_hybrid = true;
            if (CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::info("GFN-FF GPU with a periodic cell (gpu_periodic, S2 hybrid): local terms with the minimum image "
                                    "on the device; periodic EEQ (Ewald matrix) and the Ewald Coulomb pair term on the host");
        } else {
            CurcumaLogger::warn("GFN-FF GPU with a periodic cell (gpu_periodic, S1): local terms with the minimum image; "
                                "the Coulomb term is a minimum-image pair sum and the EEQ is non-periodic (coulomb_ewald false)");
        }
    }

    // Store atom types for GPU workspace (from mol, before InitialiseMolecule)
    m_atom_types = mol.m_atoms;

    auto t_init_start = std::chrono::high_resolution_clock::now();

    // WP-A (Jun 2026): if the GPU builds the D4 pair list on device, tell the host
    // generator to skip its O(N^2) pair loop (keep only CN + gw the device reuses).
    // Must be set before InitialiseMolecule triggers host parameter generation.
    {
        // Claude Generated (Nov 2026, revgfnff GPU hybrid): the rev family runs as a host/device hybrid on a backend whose
        // workspace can leave the bonded kernels out (CUDA); react topology mode and the SQE charge model are not covered
        // and take the counted CPU fallback (set below, after InitialiseMolecule). PARAM rev_gpu_hybrid.
        // Nov 15, 2026 (gpu_cell): a periodic cell is covered when the S2 periodic hybrid runs (gpu_periodic with
        // coulomb_ewald): the host rev part is the CPU FFWorkspace, whose terms already apply the minimum image of the
        // cell; the device part is the S1/S2 periodic gfnff path. The S1 path (coulomb_ewald false) stays a fallback.
        // Decided here (needs mol) before the host instance is configured: configureHostInstance reads m_rev_hybrid.
        // Dec 4, 2026 (docs/REV_GFNFF_REACT_GPU.md): react joins the hybrid behind rev_gpu_react (default false, the
        // counted fallback as before); never with a cell (refused on the CPU too).
        const bool react = m_gfnff->topologyMode() == "react";
        m_rev_react = react && m_gfnff->revEnabled() && m_gfnff->revGpuReactRequested() && Backend::has_rev_hybrid
            && !mol.m_has_pbc;
        m_rev_hybrid = m_gfnff->revEnabled() && m_gfnff->revGpuHybridRequested()
            && Backend::has_rev_hybrid && (!mol.m_has_pbc || m_periodic_hybrid)
            && (!react || m_rev_react) && !m_gfnff->revSqeActive();
        if (!m_rev_hybrid)
            m_rev_react = false;
        configureHostInstance(*m_gfnff);
    }

    // CPU topology + parameter generation (same as CPU gfnff)
    if (!m_gfnff->InitialiseMolecule(mol)) {
        m_has_error = true;
        m_error_message = "GFNFFGPUMethod: InitialiseMolecule failed";
        CurcumaLogger::error(m_error_message);
        return false;
    }

    // Claude Generated (Nov 2026, GPU frag-charge placement, docs/FRAG_CHARGE_MODEL.md "GPU"): the wrapper never
    // calls GFNFF::Calculation(), so the frag_charge_model ensemble blend cannot run here. Before Nov 2026 every
    // charged multi-fragment system therefore took the counted CPU fallback (the reference rule would charge the
    // fragment of atom 1: GMTKN55 gfnff, 25 of 2462 structures up to 131 kcal/mol). The ensemble plan is now asked
    // for on the host: with exactly ONE variant of weight 1 (the ion-plus-neutrals case decided by the parity rule)
    // the blend is that variant's energy, gradient and charges, so the device runs the variant - the same
    // setFragmentOverride() instance the CPU blend would build - and the reference-rule instance is kept for the
    // re-plan at the displacement trigger (recheckFragPlacement). A plan with several variants, a window contact or
    // a master corner still needs the blend (weights, energy softmax, window gradient) and takes the counted CPU
    // fallback, as does a backend without the CN = 0 guard of the override (ROCm) and -gfnff.gpu_frag_charge_placement false.
    m_frag_override_active = false;
    m_frag_plan_master.reset();
    m_frag_placement_key.clear();
    m_frag_plan_changes = 0;
    std::string frag_fallback;
    if (m_gfnff->getTopologyInfo().nfrag > 1 && mol.m_charge != 0 && m_gfnff->fragEnsembleRequested()
        && m_gfnff->fragChargeOverrideActive()) {
        // charge groups (file|auto|ionpairs|metal_ions, also implied by rev_cation_nonbonded): the CPU ensemble does not
        // act on top of them (GFNFF::Calculation() runs the groups alone), so the device runs the same groups - the
        // fallback this case took until Nov 15, 2026 was unnecessary (M(H2O)n needed frag_charge_model reference).
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info("GFN-FF GPU: charge groups fix the fragment charges, the frag_charge_model ensemble does not act (as on the CPU) - device path");
    } else if (m_gfnff->getTopologyInfo().nfrag > 1 && mol.m_charge != 0 && m_gfnff->fragEnsembleRequested()) {
        GFNFF::FragPlacementSummary fp;
        const bool planned = m_gfnff->fragEnsemblePlacement(fp);
        const int natoms = static_cast<int>(m_atom_types.size());
        if (!m_frag_placement_on || !Backend::has_charge_groups_cn_guard) {
            frag_fallback = std::string("GFN-FF: charged system with several fragments needs frag_charge_model ensemble, ")
                + (Backend::has_charge_groups_cn_guard ? "gpu_frag_charge_placement false: " : "not on this backend: ")
                + "calculation on the CPU";
        } else if (!planned) {
            frag_fallback = "GFN-FF: frag_charge_model ensemble could not plan the charge placement, calculation on the CPU";
        } else if (fp.variants != 1 || fp.window_contacts > 0 || fp.corners != 1 || fp.master_corner
                   || static_cast<int>(fp.group_of_atom.size()) != natoms) {
            frag_fallback = fmt::format("GFN-FF: frag_charge_model ensemble blends {} charge variant(s) over {} corner(s) "
                                        "({} window contact(s)) here; the GPU path runs a single placement only, calculation on the CPU",
                fp.variants, fp.corners, fp.window_contacts);
        } else {
            const auto& topo = m_gfnff->getTopologyInfo();
            bool same = topo.nfrag == static_cast<int>(fp.qgroup.size()) && topo.fraglist == fp.group_of_atom
                && topo.qfrag.size() == fp.qgroup.size();
            for (size_t g = 0; same && g < fp.qgroup.size(); ++g)
                same = (topo.qfrag[g] == fp.qgroup[g]);
            m_frag_placement_key = fp.key;
            if (same) {
                if (CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info(fmt::format("GFN-FF GPU: frag_charge_model ensemble has one charge variant here ({} fragments), "
                                                    "identical to the reference rule - device path", fp.fragments));
            } else {
                auto inst = std::make_unique<GFNFF>(m_gfnff->fragVariantParameters());
                configureHostInstance(*inst);
                inst->setFragmentOverride(fp.group_of_atom, static_cast<int>(fp.qgroup.size()), fp.qgroup);
                bool ok = false;
                {
                    const int saved = CurcumaLogger::thread_verbosity();
                    CurcumaLogger::set_thread_verbosity(0);
                    ok = inst->InitialiseMolecule(mol) && !inst->eeqSolveFailed();
                    CurcumaLogger::set_thread_verbosity(saved);
                }
                if (!ok) {
                    frag_fallback = "GFN-FF: the single frag_charge_model ensemble variant failed to initialise on the host, calculation on the CPU";
                    m_frag_placement_key.clear();
                } else {
                    m_frag_plan_master = std::move(m_gfnff);
                    m_gfnff = std::move(inst);
                    m_frag_override_active = true;
                    if (CurcumaLogger::get_verbosity() >= 1) {
                        std::string groups;
                        for (size_t g = 0; g < fp.qgroup.size(); ++g)
                            if (fp.qgroup[g] != 0.0)
                                groups += fmt::format("{}group {} {:+d}", groups.empty() ? "" : ", ", g + 1, static_cast<int>(fp.qgroup[g]));
                        CurcumaLogger::result(fmt::format("GFN-FF GPU: frag_charge_model ensemble has one charge variant here ({} fragments, {}); "
                                                          "the device runs it instead of the reference rule (atom 1's fragment)", fp.fragments, groups));
                    }
                }
            }
        }
    }
    auto t_after_topo = std::chrono::high_resolution_clock::now();

    // P12 F12 (Claude Generated, Dec 5, 2026): the CPU-fallback decision needs only the host topology (fragment count
    // as the device EEQ would receive it, prepareEEQParametersForGPU: params.nfrag = topo.nfrag), so it is made before
    // the GPU upload; EnergyCalculator replaces this method when requestsCpuFallback() is true, so the upload
    // (42 ms at 653 atoms, 167 ms at 6200 atoms, ROCm) is skipped. Same result, the CPU method does the work.
    // Claude Generated (Oct 2026): the GPU wrapper never calls GFNFF::Calculation(), so the
    // frag_charge_model ensemble (CPU default) does not act here: the reference rule would put the whole
    // net charge on the fragment holding atom 1 (GMTKN55 gfnff, ROCm against CPU: 25 of 2462 structures
    // differ, up to 131 kcal/mol, all of them charged). A charged molecule with several fragments therefore
    // asks EnergyCalculator for the CPU method (requestsCpuFallback()); -gfnff.frag_charge_model reference
    // keeps the GPU and makes the CPU use the same rule.
    // Merge Dec 19, 2026: revgfnff decides this case above (frag_fallback: device placement of a single ensemble
    // variant, gpu_frag_charge_placement); the early decision of feature/gfnff-large-systems (P12 F12) uses that result.
    m_cpu_fallback_requested = !frag_fallback.empty();
    m_cpu_fallback_reason = frag_fallback;
    // Claude Generated (Oct 2026): user EEQ charge groups (-gfnff.charge_groups file|auto|ionpairs) need no CPU
    // fallback on CUDA: the topology build (calculateTopologyInfo, Phase 10) writes them into TopologyInfo::fraglist/nfrag/
    // qfrag, prepareEEQParametersForGPU hands exactly these to the device EEQ (fraglist -> uploadFragmentTopology,
    // qfrag -> rhs_constraints, one Lagrange row per group), and -gfnff.cn_zero_guard runs in k_coulomb_postprocess.
    // A charged system with groups still takes the ensemble fallback above unless frag_charge_model is reference.
    // ROCm runs the same path since Nov 24, 2026 (trait true, docs/ROCM_PARITY_A1.md); a backend with the trait
    // false asks for the CPU method.
    if constexpr (!Backend::has_charge_groups_cn_guard) {
        if (m_gfnff->hasUserChargeGroups() || m_gfnff->cnZeroGuardRequested())
            m_cpu_fallback_requested = true;
    }
    // Claude Generated (Oct 2026): the ALPB solvation term exists only in GFNFF::Calculation(), which this
    // wrapper never calls; before this check -gfnff.solvent water on -gpu rocm returned the gas-phase
    // energy without a message (caffeine, 1 run: -4.67273706 against -4.68976245 Eh on the CPU).
    if (m_gfnff->solvationActive()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: implicit solvent (ALPB) is not applied by the GPU path, calculation on the CPU";
    }
    if (m_cpu_fallback_requested) {
        CitationRegistry::cite("gfnff");
        CitationRegistry::cite("d4", "gfnff");
        return true;
    }

    // Upload parameters to GPU + create CPU residual
    if (!initGPUWorkspace()) {
        return false;
    }
    // Claude Generated (Nov 2026, S2): the periodic hybrid needs the host Ewald set-up (EEQ solver with the Ewald
    // matrix, FFWorkspace::setEwald with the same parameters, built in InitialiseMolecule as on the CPU); the device
    // then skips its pair Coulomb. Both are checked here rather than assumed.
    if constexpr (Backend::has_periodic_hybrid) {
        if (m_periodic_hybrid) {
            FFWorkspace* ws = m_gfnff->getWorkspace();
            if (!m_gfnff->periodicEEQActive() || !ws || !ws->ewaldActive()) {
                m_has_error = true;
                m_error_message = "GFNFFGPUMethod: periodic hybrid requested, but the host periodic EEQ/Ewald set-up is not active";
                CurcumaLogger::error(m_error_message);
                return false;
            }
            m_gpu_workspace->setCoulombPairOnDevice(false);
            m_host_ewald_grad = Matrix::Zero(static_cast<int>(m_atom_types.size()), 3);
            // A2/S3 (Nov 2026): Ewald pair terms and the periodic pcg operator on the device unless switched off
            // (-gfnff.gpu_ewald_device false = the S2 host Ewald, same binary). Fallbacks inside are counted.
            m_gfnff->setEwaldDeviceOps(nullptr);
            m_ewald_device.reset();
            bool want_dev = true;   // == PARAM default of gpu_ewald_device (gfnff.h)
            if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object()
                && m_parameters["gfnff"].contains("gpu_ewald_device"))
                want_dev = m_parameters["gfnff"].value("gpu_ewald_device", want_dev);
            else
                want_dev = m_parameters.value("gpu_ewald_device", want_dev);
            if (want_dev) {
                m_ewald_device = Backend::createEwaldDevice();
                if (!m_ewald_device)
                    curcuma::reportGpuFallback("gfnff_periodic_ewald_device", "device Ewald not available on this backend; host Ewald");
            }
            if (m_ewald_device) {   // Dec 2026: PARAMs pme, pme_spacing, pme_order
                const json& scope = m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object() ? m_parameters["gfnff"] : m_parameters;
                const bool pme = scope.value("pme", m_parameters.value("pme", false));
                if (!m_ewald_device->configurePme(pme, scope.value("pme_spacing", m_parameters.value("pme_spacing", 1.0)),
                                                  scope.value("pme_order", m_parameters.value("pme_order", 6))))
                    CurcumaLogger::warn(std::string("GFN-FF GPU: -gfnff.pme is not available on ") + Backend::name + "; direct Ewald sum on the device");
            }
            m_gfnff->setEwaldDeviceOps(m_ewald_device.get());
            // B1 (Nov 24, 2026): no device virial on this backend (ROCm, item B2): setWantVirial(true) refuses
            if constexpr (!Backend::has_periodic_virial)
                m_gfnff->setBackendVirialUnavailable(std::string("the GPU periodic hybrid on ") + Backend::name
                                                     + " has no device virial (pressure, barostat); use the CPU method or CUDA");
        }
    }

    // Oct 2026: from here on the non-bonded repulsion list is rebuilt on the device (default on for CUDA,
    // `-gfnff.gpu_rep_pairs_on_device false` keeps the host build). Set after the setup build on purpose.
    if constexpr (gfnffBackendRepulsionBuild<Backend>::value) {
        bool rep_dev = true;
        if (m_parameters.contains("gpu_rep_pairs_on_device")) rep_dev = m_parameters.value("gpu_rep_pairs_on_device", rep_dev);
        if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object())
            rep_dev = m_parameters["gfnff"].value("gpu_rep_pairs_on_device", rep_dev);
        if (m_rev_hybrid)
            rep_dev = false;   // the rev hybrid evaluates the repulsion (blend) on the host from the host lists
        typename GFNFF::RepulsionDeviceInputs probe;
        if (rep_dev && m_gfnff->repulsionDeviceInputs(probe)) {
            m_rep_pairs_on_device = true;
            m_gfnff->setSkipHostRepulsionPairs(true);
        }
    }
    auto t_init_end = std::chrono::high_resolution_clock::now();

    m_gpu_upload_time_ms = std::chrono::duration<double, std::milli>(t_init_end - t_after_topo).count();

    m_initialized = true;

    // Merge Dec 19, 2026: the frag_charge_model ensemble, charge-group and ALPB fallbacks are decided before the upload
    // (P12 F12 above); the revgfnff checks below need the uploaded workspace or the hybrid flags and stay here.
    // Claude Generated (Dec 4, 2026, docs/REV_GFNFF_EEQ_PHASE2_REG.md): eeq_phase2_reg changes the Phase-2 EEQ matrix and
    // adds a pair term in FFWorkspace::postProcess; neither the device EEQ nor the device Coulomb has it. Counted CPU
    // fallback (-gpu_strict true aborts), never a silent unregularised result.
    if (m_gfnff->eeqPhase2RegActive()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: eeq_phase2_reg is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Dec 9, 2026, RWP8 Q9): react_undo_energy_consistent changes when the host solves the Phase-2 charges
    // after a react regeneration; measured on the CPU only. Counted CPU fallback, never an untested device result.
    if (m_gfnff->reactUndoEnergyConsistent()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: react_undo_energy_consistent is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Dec 16, 2026, RWP8 Q10): react_corner_consistent re-detects the HB/XB lists of the stored react
    // corners on the host and changes the corner well copies; measured on the CPU only. Counted CPU fallback.
    if (m_gfnff->reactCornerConsistent()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: react_corner_consistent is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Dec 19, 2026, RWP-Q Q34): rev_share_onium_counterion changes the onium/halonium share caps; measured on
    // the CPU only (the device E_over and the host bonded terms were never run with it). Counted CPU fallback. Q35 (Dec 19,
    // 2026): every mode but off (any_neutral, any_q since Q36) takes this fallback.
    if (m_gfnff->revShareOniumCounterion()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: rev_share_onium_counterion (any mode but off) is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Dec 18, 2026, RWP8 Q12): react_contact_window_pair (per-element-pair react window) is measured on the
    // CPU only. Counted CPU fallback, never an untested device result.
    if (m_gfnff->reactContactWindowPair()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: react_contact_window_pair is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Dec 5, 2026, RWP-Q Q2b stage 1): rev_vb_diabat (forced C-Nu / C-X bond membership with a fixed charge
    // placement) is tested on the CPU only; counted CPU fallback, never an untested device result.
    if (m_gfnff->vbDiabatActive()) {
        m_cpu_fallback_requested = true;
        m_cpu_fallback_reason = "GFN-FF: rev_vb_diabat / rev_vb_evb is not implemented on the GPU path, calculation on the CPU";
    }
    // Claude Generated (Nov 21, 2026; Nov 29, 2026 GPU parity, docs/REV_GFNFF_GPU.md section 10): three switches act
    // outside the workspace terms. rev_charge_state_ref adds its offset in GFNFF::calculationSingle(), which this wrapper
    // never calls (until Nov 29: counted CPU fallback); coulomb_14_oo_scale scales listed pairs in the Phase-2 EEQ matrix
    // and in the Coulomb kernel (until Nov 29: counted fallback in MethodFactory); rev_frag_soft_charge replaces the
    // integer fragment constraint of the Phase-2 solve (until Nov 29 silently ignored here: BH76 fch3clts GPU = switch
    // off, 0.129 Eh from the CPU). On a backend with the tested hybrid seam (CUDA) the Phase-2 charges of C14 and SOFT
    // come from the host EEQ route (the CPU solver with the same pairs / Laplacian), the host adds the C14 pair
    // correction, the soft transfer energy and gradient and the CSR offset; elsewhere a counted CPU fallback.
    {
        FFWorkspace* ws0 = m_gfnff->getWorkspace();
        m_c14_host = ws0 && ws0->coulombPairScaleActive();
        m_soft_host = m_gfnff->fragSoftMayAct();
        m_csr_host = m_gfnff->chargeStateRefActive();
        m_host_eeq_route = false;
        double s14 = 1.0;   // == PARAM default of coulomb_14_oo_scale (gfnff.h)
        if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object() && m_parameters["gfnff"].contains("coulomb_14_oo_scale")
            && m_parameters["gfnff"]["coulomb_14_oo_scale"].is_number())
            s14 = m_parameters["gfnff"]["coulomb_14_oo_scale"].get<double>();
        else if (m_parameters.contains("coulomb_14_oo_scale") && m_parameters["coulomb_14_oo_scale"].is_number())
            s14 = m_parameters["coulomb_14_oo_scale"].get<double>();
        if (s14 != 1.0 && !ws0) {   // pairs cannot be checked without the host workspace: never a silent unscaled result
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = "GFN-FF: coulomb_14_oo_scale without a host workspace on the GPU path, calculation on the CPU";
        }
        if (m_c14_host || m_soft_host || m_csr_host) {
            if (!Backend::has_rev_hybrid || m_periodic_hybrid) {
                m_cpu_fallback_requested = true;
                m_cpu_fallback_reason = std::string("GFN-FF: ")
                    + (m_c14_host ? "coulomb_14_oo_scale" : m_soft_host ? "rev_frag_soft_charge" : "rev_charge_state_ref")
                    + " is not applied by the " + Backend::name + (m_periodic_hybrid ? " periodic" : "")
                    + " GPU path, calculation on the CPU";
                m_c14_host = m_soft_host = m_csr_host = false;
            } else {
                m_host_eeq_route = m_c14_host || m_soft_host;
                m_host_charge_terms_grad = GeoGradMatrix::Zero(static_cast<int>(m_atom_types.size()), 3);
                if (CurcumaLogger::get_verbosity() >= 1) {
                    std::string what;
                    if (m_c14_host) what += "coulomb_14_oo_scale (host EEQ route, pair correction)";
                    if (m_soft_host) what += std::string(what.empty() ? "" : ", ") + "rev_frag_soft_charge (host EEQ route, transfer term)";
                    if (m_csr_host) what += std::string(what.empty() ? "" : ", ") + "rev_charge_state_ref (offset)";
                    CurcumaLogger::result("GFN-FF GPU: " + what + " on the host next to the device terms");
                }
            }
        }
    }
    // Claude Generated (Nov 2026, TODO #35 GPU addendum, docs/REV_GFNFF_ANION_HB.md section 13): rev_cation_nonbonded.
    // The topology part (no cation bond, cation charge group) comes from the host topology like every other term; the
    // CN mask is uploaded in initGPUWorkspace(); induction and Born-Mayer wall run on the host (few pairs) and are
    // added to the device energy and gradient. Not covered: a periodic cell outside the S2 periodic hybrid (with it, the
    // pair loops take the minimum image of the workspace cell; no virial on the GPU path either way, Nov 15, 2026) and a
    // backend without the CN mask (ROCm) - both take the counted CPU fallback.
    m_cation_hybrid = false;
    if (m_gfnff->cationNonbondedEnabled()) {
        FFWorkspace* ws = m_gfnff->getWorkspace();
        if (!gfnffWorkspaceCNAtomTypes<GpuWorkspace>::value) {
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = std::string("GFN-FF: rev_cation_nonbonded is not implemented on the ") + Backend::name + " path, calculation on the CPU";
        } else if (m_gfnff->hasPBC() && !m_periodic_hybrid) {
            // Nov 15, 2026 (gpu_cell): both cation pair loops apply the minimum image of the workspace cell
            // (cationInductionTerm/cationWallTerm), so the S2 periodic hybrid keeps the GPU; S1 (coulomb_ewald false) does not.
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = "GFN-FF: rev_cation_nonbonded with a periodic cell needs the periodic GPU hybrid (coulomb_ewald true), calculation on the CPU";
        } else if (ws && ws->cationTermsOn()) {
            // the rev hybrid's host workspace evaluates the cation terms itself in its postProcess (no separate add)
            m_cation_hybrid = !m_rev_hybrid;
            m_host_cation_grad = GeoGradMatrix::Zero(static_cast<int>(m_atom_types.size()), 3);
        } else if (!ws) {
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = "GFN-FF: rev_cation_nonbonded without a host workspace for the cation terms, calculation on the CPU";
        }
    }

    // Claude Generated (Nov 2026, revgfnff GPU hybrid): the rev family without the hybrid (backend, cell, react, sqe,
    // rev_gpu_hybrid false) is a counted CPU fallback - never a silent plain-gfnff result (W20, Nov 12, 2026).
    if (m_gfnff->revEnabled() && !m_rev_hybrid && !m_cpu_fallback_requested) {
        m_cpu_fallback_requested = true;
        if (!m_gfnff->revGpuHybridRequested())
            m_cpu_fallback_reason = "GFN-FF: rev_gpu_hybrid false, revgfnff runs on the CPU";
        else if (!Backend::has_rev_hybrid)
            m_cpu_fallback_reason = std::string("GFN-FF: the revgfnff hybrid is not implemented on the ") + Backend::name + " path, calculation on the CPU";
        else if (m_gfnff->hasPBC())
            m_cpu_fallback_reason = "GFN-FF: revgfnff with a periodic cell runs on the GPU only in the periodic hybrid (-gfnff.gpu_periodic true "
                                    "with coulomb_ewald true), calculation on the CPU";
        else if (m_gfnff->topologyMode() == "react" && !(m_gfnff->revGpuReactRequested() && m_gfnff->revSqeActive()))
            m_cpu_fallback_reason = m_gfnff->revGpuReactRequested()
                ? "GFN-FF: revgfnff react on the GPU hybrid (rev_gpu_react) is not available here, calculation on the CPU"
                : "GFN-FF: revgfnff react topology mode is not implemented on the GPU path (opt-in -gfnff.rev_gpu_react true), calculation on the CPU";
        else
            m_cpu_fallback_reason = "GFN-FF: revgfnff rev_charge_model sqe is not implemented on the GPU path, calculation on the CPU";
    }
    if (m_rev_hybrid) {
        FFWorkspace* ws = m_gfnff->getWorkspace();
        if (!ws) {
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = "GFN-FF: revgfnff hybrid without a host workspace, calculation on the CPU";
            m_rev_hybrid = false;
            m_rev_react = false;
        } else {
            configureRevHybridDevice(true);
        }
    }
    // Claude Generated (Dec 4, 2026, docs/REV_GFNFF_REACT_GPU.md): react on the hybrid covers the plain slot topology and
    // the host-evaluated transitions; the switches that act outside the workspace terms or change the charge model of the
    // react instance stay a counted CPU fallback (not ported, not tested): C14 and CSR (host EEQ route / offset booking
    // on react events), the react frag-charge ensemble and the single-variant override, charge groups with a charge.
    if (m_rev_react && !m_cpu_fallback_requested) {
        std::string why;
        if (m_c14_host || m_host_eeq_route)
            why = "coulomb_14_oo_scale";
        else if (m_csr_host)
            why = "rev_charge_state_ref";
        else if ((m_parameters.is_object() && m_parameters.value("react_frag_charge_ensemble", false))
                 || (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object()
                     && m_parameters["gfnff"].value("react_frag_charge_ensemble", false))
                 || m_frag_override_active)
            why = "react_frag_charge_ensemble";
        if (!why.empty()) {
            m_cpu_fallback_requested = true;
            m_cpu_fallback_reason = "GFN-FF: revgfnff react with " + why + " is not implemented on the GPU hybrid (rev_gpu_react), calculation on the CPU";
            m_rev_react = false;
        }
    }
    if (m_rev_react && !m_cpu_fallback_requested) {
        m_react_dev_gen = m_gfnff->getWorkspace()->topologyGeneration();
        m_react_host_steps = m_react_dev_steps = m_react_dev_rebuilds = 0;
        m_react_rebuild_ms = m_react_host_ms = 0.0;
        CurcumaLogger::result("rev-gfnff react on the GPU hybrid (rev_gpu_react): slot topology on the hybrid, the device workspace "
                              "follows every slot change; steps with a stage-1b transition in flight run on the host CPU code "
                              "(docs/REV_GFNFF_REACT_GPU.md)");
    }

    CitationRegistry::cite("gfnff");
    CitationRegistry::cite("d4", "gfnff");

    return true;
}

// Claude Generated (Dec 4, 2026; statements moved unchanged out of setMolecule() so a react device rebuild can repeat
// them, docs/REV_GFNFF_REACT_GPU.md): the device side of the revgfnff hybrid and the matching host skips.
template <class Backend>
void GFNFFGpuMethodImpl<Backend>::configureRevHybridDevice(bool announce)
{
    FFWorkspace* ws = m_gfnff->getWorkspace();
    {
        {
            ws->setHostHybridTerms(true);
            // Claude Generated (Nov 2026, M3, docs/REV_GFNFF_GPU.md section 6): both repulsion lists with the blend on the
            // device (k_repulsion_blend; PARAM rev_gpu_repulsion, default true). The host keeps the lists (E_over, share)
            // and their refresh; the device copy is re-uploaded with every host refresh (updateRepulsion). The blend weight
            // depends on r and per-atom constants only, so no dE/dCN crosses the seam. false = M1 (host repulsion).
            bool rep_on_device = false;
            if constexpr (Backend::has_rev_hybrid) {   // ROCm shares the header but has no definition (setHostDEdcn, setRepulsionBlend)
                m_gpu_workspace->setBondedOnDevice(false);
                const auto& rv = ws->rev();
                const size_t natoms = m_atom_types.size();
                if (m_gfnff->revGpuRepulsionRequested()) {
                    if (!(rv.enabled && rv.blend_repulsion)) {
                        rep_on_device = true;   // plain list-membership repulsion: the k_repulsion of plain gfnff
                    } else if (rv.rcov.size() == natoms && rv.fat.size() == natoms) {
                        m_gpu_workspace->setRepulsionBlend(rv.rcov, rv.fat, rv.bo4_center, rv.bo4_width, rv.bo5_center, rv.bo5_width);
                        rep_on_device = m_gpu_workspace->repulsionBlendOnDevice();
                    }
                }
            }
            if (rep_on_device)
                ws->setHostSkipRepulsion(true);
            else
                m_gpu_workspace->setRepulsionEnabled(false);
            // Claude Generated (Nov 17, 2026, M2, docs/REV_GFNFF_GPU.md section 9): E_over on the device (k_rev_over_*;
            // PARAM rev_gpu_over, default true). It reads the device repulsion lists with their blend flags, so it needs
            // M3 (rep_on_device with the blend); the valence val_i is uploaded before each phase-1 launch when it changed.
            m_rev_over_on_device = false;
            if constexpr (Backend::has_rev_hybrid) {
                const auto& rv = ws->rev();
                if (rep_on_device && m_gfnff->revGpuOverRequested() && rv.enabled && rv.over_coord && rv.blend_repulsion
                    && m_gpu_workspace->repulsionBlendOnDevice()) {
                    m_gpu_workspace->setOverCoordination(rv.over_p, rv.bo2_center, rv.bo2_width, rv.over_k, rv.over_shift,
                                                         rv.over_partner_weight, rv.share_min_width);
                    m_rev_over_on_device = m_gpu_workspace->overCoordOnDevice();
                }
            }
            ws->setHostSkipOverCoordination(m_rev_over_on_device);
            // Claude Generated (Nov 17, 2026, M4, docs/REV_GFNFF_GPU.md section 9): hb_coop_term and hb_qassist on the
            // device (PARAM rev_gpu_hb, default true). Both read geometry and per-triple constants of the host H-bond list
            // only (raw topology charges, no CN, no EEQ charge), so nothing crosses the seam but the candidate list, which
            // is re-uploaded whenever the host list changes. false = M3 (host terms).
            m_rev_hb_device = false;
            m_revhb_version = ~0ul;
            if constexpr (Backend::has_rev_hybrid) {
                if (m_gfnff->revGpuHBRequested() && (ws->hbCoopTerm().enabled || ws->hbQAssist().enabled)) {
                    m_gpu_workspace->setRevHBTerms(ws->hbCoopTerm(), ws->hbQAssist());
                    m_rev_hb_device = m_gpu_workspace->revHBTermsOnDevice();
                    ws->setHostSkipHBTerms(m_rev_hb_device);
                }
            }
            m_host_rev_grad = GeoGradMatrix::Zero(static_cast<int>(m_atom_types.size()), 3);
            // result(), not info(): visible at verbosity 1, where the cli test greps for it
            if (!announce)
                return;
            if (m_rev_over_on_device)
                CurcumaLogger::result("rev-gfnff GPU hybrid: CN, EEQ, Coulomb, dispersion, repulsion blend, over-coordination, H/X-bonds and BATM on the device; "
                                        "bonded terms and the rev H-bond terms on the host (docs/REV_GFNFF_GPU.md)");
            else if (rep_on_device)
                CurcumaLogger::result("rev-gfnff GPU hybrid: CN, EEQ, Coulomb, dispersion, repulsion blend, H/X-bonds and BATM on the device; bonded terms, "
                                        "over-coordination and the rev H-bond terms on the host (docs/REV_GFNFF_GPU.md)");
            else
                CurcumaLogger::result("rev-gfnff GPU hybrid: CN, EEQ, Coulomb, dispersion, H/X-bonds and BATM on the device; bonded terms, "
                                        "repulsion blend, over-coordination and the rev H-bond terms on the host (docs/REV_GFNFF_GPU.md)");
            if (m_rev_hb_device)   // M4 (Nov 17, 2026)
                CurcumaLogger::result("rev-gfnff GPU hybrid: hb_coop_term and hb_qassist on the device (rev_gpu_hb)");
        }
    }
}

template <class Backend>
GFNFF::EEQGPUParams GFNFFGpuMethodImpl<Backend>::deviceEEQTopologyParams(int natoms) const
{
    if (m_rev_react && m_gfnff->reactSlotGPUEEQ()) {
        GFNFF::EEQGPUParams p = *m_gfnff->reactSlotGPUEEQ();
        // the per-call chi/gam of the CPU solve (dxi follows the geometry), once computed in this slot
        if (static_cast<int>(m_react_eeq_chi.size()) == natoms && static_cast<int>(m_react_eeq_gam.size()) == natoms) {
            p.chi_corrected_static = m_react_eeq_chi;
            p.gam_corrected = m_react_eeq_gam;
        }
        return p;
    }
    Vector dummy_cn = Vector::Zero(natoms);
    return m_gfnff->prepareEEQParametersForGPU(dummy_cn);
}

// Claude Generated (Dec 4, 2026, rev_gpu_react, docs/REV_GFNFF_REACT_GPU.md): the slot of the host workspace changed
// (react event, end of a stage-1b transition, fading-well regeneration). The device workspace is rebuilt from the slot's
// parameter set (GFNFF::m_cached_parameter_set, refreshed at every slot generation) exactly as plain gfnff react does,
// the hybrid configuration is applied again, and the lists the host refreshed since that generation (repulsion now,
// H/X-bonds in the HB step of this call) are uploaded.
template <class Backend>
bool GFNFFGpuMethodImpl<Backend>::rebuildReactDevice(const GeoGradMatrix& geom_bohr)
{
    const auto t0 = std::chrono::steady_clock::now();
    m_react_eeq_chi.clear();   // the new workspace starts from the slot snapshot; the call re-uploads the current values
    m_react_eeq_gam.clear();
    m_gpu_workspace.reset();
    m_eeq_gpu.reset();
    if (!initGPUWorkspace()) {
        m_has_error = true;
        m_error_message = "rev_gpu_react: GPU workspace reconstruction after a slot change failed";
        CurcumaLogger::error(m_error_message);
        return false;
    }
    m_gpu_workspace->setGeometry(geom_bohr);
    m_cn_pairs_generated = false;
    m_eeq_has_ref_geom = false;
    configureRevHybridDevice(false);
    FFWorkspace* ws = m_gfnff->getWorkspace();
    m_gpu_workspace->updateRepulsion(ws->bondedRepulsions(), ws->nonbondedRepulsions());
    m_gpu_workspace->invalidateGraph();
    m_react_force_list_upload = true;
    m_react_dev_gen = ws->topologyGeneration();
    ++m_react_dev_rebuilds;
    m_react_rebuild_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

// Claude Generated (Dec 4, 2026, rev_gpu_react): one energy call with a stage-1b transition in flight, evaluated by the
// CPU code (GFNFF::Calculation on the host instance; FFWorkspace::calculate blends the corners) with every host skip of
// the hybrid lifted for the call. The react scan of this call already ran (calculateEnergy), so it is suspended here.
// The device workspace is left as it is; the end of the transition changes the slot generation and rebuilds it.
template <class Backend>
double GFNFFGpuMethodImpl<Backend>::reactHostStep(bool gradient)
{
    const auto t0 = std::chrono::steady_clock::now();
    FFWorkspace* ws = m_gfnff->getWorkspace();
    const bool hh = ws->hostHybridTerms(), sr = ws->hostSkipRepulsion(), so = ws->hostSkipOverCoordination(),
               shb = ws->hostSkipHBTerms();
    auto restore = [&]() {
        ws->setHostHybridTerms(hh);
        ws->setHostSkipRepulsion(sr);
        ws->setHostSkipOverCoordination(so);
        ws->setHostSkipHBTerms(shb);
        m_gfnff->setReactScanSuspended(false);
    };
    ws->setHostHybridTerms(false);
    ws->setHostSkipRepulsion(false);
    ws->setHostSkipOverCoordination(false);
    ws->setHostSkipHBTerms(false);
    m_gfnff->setReactScanSuspended(true);
    double e = 0.0;
    try {
        e = m_gfnff->Calculation(gradient);
    } catch (...) {
        restore();
        throw;
    }
    restore();
    m_last_energy = e;
    if (gradient) {
        const auto& g = m_gfnff->Gradient();   // Eh/Bohr, like the device gradient (accessors convert)
        if (g.rows() == m_cached_gradient.rows() && g.cols() == m_cached_gradient.cols())
            for (int i = 0; i < g.rows(); ++i)
                for (int d = 0; d < 3; ++d)
                    m_cached_gradient(i, d) = g(i, d);
    }
    ++m_react_host_steps;
    m_react_last_host = true;
    m_react_host_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return e;
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::reportReactSummary() const
{
    if (!m_rev_react || (m_react_host_steps + m_react_dev_steps) == 0)
        return;
    static const bool env = curcuma::gfnff::devflag("dev_react_gpu_summary");   // former CURCUMA_REACT_GPU_SUMMARY
    if (CurcumaLogger::get_verbosity() < 1 && !env)
        return;
    const long n = m_react_host_steps + m_react_dev_steps;
    fmt::print("react hybrid summary (rev_gpu_react): {} calls, {} on the hybrid, {} on the host ({:.1f} %, transition in flight), "
               "{} device rebuilds ({:.2f} ms each), host calls {:.3f} ms each, {} chi/gam uploads\n",
        n, m_react_dev_steps, m_react_host_steps, 100.0 * m_react_host_steps / n, m_react_dev_rebuilds,
        m_react_dev_rebuilds > 0 ? m_react_rebuild_ms / m_react_dev_rebuilds : 0.0,
        m_react_host_steps > 0 ? m_react_host_ms / m_react_host_steps : 0.0, m_react_eeq_uploads);
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::configureHostInstance(GFNFF& ff)
{
    // Claude Generated (Oct 14, 2026): default on for CUDA and ROCm (device build in the host pair order; checked on
    // 27 structures on CUDA and 16 on ROCm, docs/GPU_STEP_PAUSES_2026-10-14.md). The gfnff scope wins over the top level.
    bool disp_dev = Backend::default_disp_pairs_on_device;
    if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object()
        && m_parameters["gfnff"].contains("gpu_disp_pairs_on_device"))
        disp_dev = m_parameters["gfnff"].value("gpu_disp_pairs_on_device", disp_dev);
    else
        disp_dev = m_parameters.value("gpu_disp_pairs_on_device", disp_dev);
    // Dec 2026 (triclinic stage 4, devel): the D4 build radius may exceed w_min/2 of a skewed cell, where the device
    // fractional rounding is not always the nearest image; the host generator builds with minimumImageExact (the
    // list the CPU path uses), so a skewed user cell keeps the host-built D4 list on a backend whose device list was
    // not compared with it (trait skew_d4_pairs_on_device; ROCm: compared, docs/GFNFF_TRICLINIC.md).
    // Merge M6 (Dec 23, 2026): revgfnff moved this block into configureHostInstance (also used for the frag-override
    // instances), so the skew flag of setMolecule is kept in m_skew_input.
    if (m_skew_input && !Backend::skew_d4_pairs_on_device)
        disp_dev = false;
    m_disp_pairs_requested = disp_dev;
    ff.setSkipHostDispPairs(disp_dev);
    // Claude Generated (Sep 2026): the device enumerates the Coulomb pairs itself;
    // `-gpu_coulomb_implicit false` restores the host pair list.
    bool coul_implicit = m_parameters.value("gpu_coulomb_implicit", true);
    if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object())
        coul_implicit = m_parameters["gfnff"].value("gpu_coulomb_implicit", coul_implicit);
    ff.setImplicitCoulombPairs(coul_implicit);
    ff.setKeepFullParameterSet(true);  // consumeCachedParameterSet() needs every pair list
    // Claude Generated (Oct 2026): the wrapper never runs the CPU workspace of m_gfnff (no
    // GFNFF::Calculation()), so its HB/XB lists need no update on a re-detection (every backend
    // since the CUDA measurement of Oct 14; first ROCm only). The rev hybrid DOES run that workspace (bonded and
    // repulsion terms), so it keeps both list copies (m_rev_hybrid, decided before this call).
    ff.setSkipHostHBWorkspaceUpdate(!m_rev_hybrid);
    // Claude Generated (Oct 2026): the repulsion lists of the wrapper come from getLast*Repulsions();
    // the CPU workspace never runs, so a refresh need not copy them into it (every backend).
    ff.setSkipHostRepulsionWorkspaceUpdate(!m_rev_hybrid);
    // Claude Generated (Dec 4, 2026, rev_gpu_react): a step with a stage-1b transition in flight runs GFNFF::Calculation()
    // on this host instance, which needs the host D4 pair list (the device keeps building its own), and a device
    // workspace built after such a stretch needs the EEQ inputs of the slot generation (syncReactSlotEEQ).
    if (m_rev_react) {
        ff.setSkipHostDispPairs(false);
        ff.setCaptureSlotGPUEEQ(true);
    }
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::recheckFragPlacement()
{
    // Claude Generated (Nov 2026, GPU frag-charge placement). The CPU blend re-plans at every step (base fragments
    // from the kept bond graph at the current distances, window contacts, placements). The device runs one fixed
    // placement, so the plan is re-asked where the GPU path re-derives its other geometry-dependent lists: at the
    // 0.5 Bohr displacement trigger. The planner is the reference-rule instance (the CPU master plans on it too);
    // in the override case that is m_frag_plan_master, which updateGeometry() keeps at the current geometry.
    GFNFF* planner = m_frag_plan_master ? m_frag_plan_master.get() : m_gfnff.get();
    if (!planner)
        return;
    GFNFF::FragPlacementSummary fp;
    bool same = false;
    {
        const int saved = CurcumaLogger::thread_verbosity();
        CurcumaLogger::set_thread_verbosity(0);
        const bool planned = planner->fragEnsemblePlacement(fp);
        CurcumaLogger::set_thread_verbosity(saved);
        same = planned && fp.variants == 1 && fp.window_contacts == 0 && fp.corners == 1 && !fp.master_corner
            && fp.key == m_frag_placement_key;
    }
    if (same)
        return;
    ++m_frag_plan_changes;
    curcuma::reportGpuFallback("GFN-FF: the frag_charge_model ensemble plan changed during the run; the GPU keeps the placement of the set-up",
        fmt::format("{} variant(s), {} corner(s), {} window contact(s) now; the CPU method would switch", fp.variants, fp.corners,
            fp.window_contacts));
}

// ---------------------------------------------------------------------------
// initGPUWorkspace — split params → GPU workspace + CPU residual workspace
// ---------------------------------------------------------------------------

template <class Backend>
bool GFNFFGpuMethodImpl<Backend>::initGPUWorkspace()
{
    try {
        const std::vector<int>& atom_types = m_atom_types;
        const int natoms = static_cast<int>(atom_types.size());
        if (natoms == 0) {
            m_has_error = true;
            m_error_message = "GFNFFGPUMethod: zero atoms after InitialiseMolecule";
            CurcumaLogger::error(m_error_message);
            return false;
        }

        // Claude Generated (March 2026): GPU memory check before allocation
        // Check available GPU memory before proceeding
        // G3 (Dec 2026, Claude Generated): -gfnff.cuda_eeq_fp32 has its own model (FP32 EEQ matrix, no symv stack);
        // read like cfg_get_bool in the set-up below (gfnff scope first, then top level). ROCm: unchanged call.
        bool mem_ok = true;
        if constexpr (Backend::has_eeq_fp32_matrix) {
            const bool fp32_eeq = eeqFp32Wanted();
            // Dec 17, 2026 (Claude Generated): the periodic hybrid solves its EEQ on the host, no dense device matrix
            mem_ok = m_periodic_hybrid ? GPUUtils::checkGPUMemoryAvailablePeriodicHybrid(natoms, 0.8)
                : fp32_eeq ? GPUUtils::checkGPUMemoryAvailableFP32Eeq(natoms, 0.8)
                           : GPUUtils::checkGPUMemoryAvailable(natoms, 0.8);
        } else {
            // Claude Generated (Dec 2026): -gfnff.rocm_eeq_no_matrix (ROCm) has its own model without the N x N matrix.
            // Read defensively: the parameter object or the value may have another JSON type (a non-boolean counts as false).
            bool no_matrix = false;
            if (m_parameters.is_object()) {
                const json* g = (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object()
                                 && m_parameters["gfnff"].contains("rocm_eeq_no_matrix"))
                    ? &m_parameters["gfnff"]["rocm_eeq_no_matrix"]
                    : (m_parameters.contains("rocm_eeq_no_matrix") ? &m_parameters["rocm_eeq_no_matrix"] : nullptr);
                no_matrix = g && g->is_boolean() && g->get<bool>();
            }
            mem_ok = (no_matrix && !m_periodic_hybrid) ? GPUUtils::checkGPUMemoryAvailableEeqNoMatrix(natoms, 0.8)
                                                       : GPUUtils::checkGPUMemoryAvailable(natoms, 0.8);
        }
        if (!mem_ok) {
            m_has_error = true;
            m_error_message = fmt::format(
                "Insufficient GPU memory for {} atoms. Use CPU fallback: -method gfnff -gpu none",
                natoms);
            CurcumaLogger::error(m_error_message);
            return false;
        }

        // Log GPU memory status at verbosity >= 2
        GPUUtils::logGPUMemoryStatus(2);
        // Dec 2026 (VRAM report): device memory in use before this workspace exists (context, other processes)
        if constexpr (gfnffBackendVramReport<Backend>::value) {
            if (gfnffVramReportEnabled()) {
                std::size_t fr = 0, tot = 0;
                if (GPUUtils::getGPUMemoryInfo(fr, tot)) m_vram_baseline_used = tot - fr;
            }
        }

        // Consume pre-generated params from initializeForceField().
        // CRITICAL: Do NOT call generateGFNFFParameterSet() again — causes heap corruption.
        std::unique_ptr<GFNFFParameterSet> pending = m_gfnff->consumeCachedParameterSet();
        if (!pending) {
            m_has_error = true;
            m_error_message = "GFNFFGPUMethod: no cached params (was InitialiseMolecule called?)";
            CurcumaLogger::error(m_error_message);
            return false;
        }

        // Pre-allocate ALL Eigen Vectors and staging buffers BEFORE CUDA init.
        // After the GPU workspace is constructed, the driver may corrupt adjacent heap
        // metadata, making Eigen Vector resize/assign crash. All per-step buffers must
        // be allocated now and reused via memcpy in the hot path.
        m_gpu_cn_final = Vector::Zero(natoms);
        m_cached_gradient = Matrix::Zero(natoms, 3);
        m_gfnff->preAllocateForGPUPath(natoms);

        // Pre-allocate EEQ staging buffers before CUDA init (heap safety).
        // After the GPU workspace is constructed, the driver may corrupt adjacent heap
        // metadata, making any malloc/new crash. All per-step buffers must be allocated NOW.
        {
            int nfrag_actual = m_gfnff->getTopologyInfo().nfrag;
            if (m_rev_react && m_gfnff->reactSlotGPUEEQ())   // Dec 4, 2026: the device runs the slot's fragments
                nfrag_actual = std::max(nfrag_actual, m_gfnff->reactSlotGPUEEQ()->nfrag);
            int nf = std::max(nfrag_actual, 1);
            m_eeq_z1.resize(natoms, 0.0);
            // Dec 2026 (Claude Generated): the N x nfrag and nfrag^2 buffers serve only the WP2 + host-Schur fallback,
            // which grows them itself. Pre-allocated only while small (20000 waters in 100k atoms: 16 GB and 3.2 GB).
            constexpr size_t kPreallocMax = size_t(32) << 20;   // doubles
            if (static_cast<size_t>(natoms) * nf <= kPreallocMax) m_eeq_Z2.resize(static_cast<size_t>(natoms) * nf, 0.0);
            m_eeq_charges_gpu.resize(natoms, 0.0);
            // CPU Schur workspace: [S: nf×nf | rhs: nf | lambda: nf]
            // Avoids Eigen MatrixXd/VectorXd heap allocs in the nfrag>1 hot path.
            if (static_cast<size_t>(nf) * (nf + 2) <= kPreallocMax) m_schur_workspace.assign(nf * (nf + 2), 0.0);
        }

        // === 1. Create GPU workspace from full parameter set ===
        // All energy terms (including HB, XB, ATM, BATM, sTors) run on GPU.
        m_gpu_workspace = std::make_unique<GpuWorkspace>(*pending, natoms, atom_types);
        // Claude Generated (Oct 2026): -gfnff.cn_zero_guard on the device (k_coulomb_postprocess), same exact
        // CN == 0.0 test as the CPU FFWorkspace; before this the wrapper fell back to the CPU method.
        // Oct 31, 2026: like the CPU workspace (GFNFF::cnZeroGuardEffective) the guard is also on whenever a
        // fragment-charge override is active (charge groups put q = -1 on an isolated counter-ion); the user groups
        // are in the topology at this point (calculateTopologyInfo Phase 10 ran before the parameter set). Not run
        // on hardware after this change (no CUDA build of this worktree).
        m_gpu_workspace->setCnZeroGuard(m_gfnff->cnZeroGuardEffective());
        // Claude Generated (Nov 2026, TODO #35 GPU addendum): rev_cation_nonbonded leaves the cation out of every
        // coordination number; the device CN kernels then read the masked atom numbers (cation Z 0) of the host.
        if constexpr (gfnffWorkspaceCNAtomTypes<GpuWorkspace>::value) {
            if (m_gfnff->cationNonbondedEnabled())
                m_gpu_workspace->setCNAtomTypes(m_gfnff->cnAtomTypes());
        }

        // Claude Generated (Sep 2026, F-16): keep only what the GPU path reads later (bonds and
        // the bond-HB cross-reference, see calculateEnergy); the rest (D4 pairs, repulsion
        // pairs, ...) is on the device now and is freed here. Old behaviour (leak the whole set)
        // with -gfnff.dev_gpu_leak=1.
        if (gfnffGpuLeakRequested()) {
            (void)m_gpu_params.release();
            m_gpu_params.reset(pending.release());
        } else {
            auto keep = std::make_unique<GFNFFParameterSet>();
            keep->bonds = std::move(pending->bonds);
            keep->bond_hb_data = std::move(pending->bond_hb_data);
            pending.reset();
            m_gpu_params = std::move(keep);
        }

        // Pass verbosity to GPU workspace for conditional diagnostics
        m_gpu_workspace->setVerbosity(CurcumaLogger::get_verbosity());

        // Claude Generated (April 2026): Forward term enable/disable flags to GPU workspace
        // Without this, GPU always computes all terms regardless of config flags.
        // Flags live under m_parameters["gfnff"] (same layout as CPU ForceField path).
        json gfnff_cfg;
        if (m_parameters.contains("gfnff") && m_parameters["gfnff"].is_object())
            gfnff_cfg = m_parameters["gfnff"];
        if (gfnff_cfg.contains("dispersion"))
            m_gpu_workspace->setDispersionEnabled(gfnff_cfg.value("dispersion", true));
        if (gfnff_cfg.contains("hbond"))
            m_gpu_workspace->setHBondEnabled(gfnff_cfg.value("hbond", true));
        if (gfnff_cfg.contains("repulsion"))
            m_gpu_workspace->setRepulsionEnabled(gfnff_cfg.value("repulsion", true));
        if (gfnff_cfg.contains("coulomb"))
            m_gpu_workspace->setCoulombEnabled(gfnff_cfg.value("coulomb", true));
        // G3a (Apr 2026): Optional fixed GPU kernel block size (0 = adaptive default)
        if (gfnff_cfg.contains("gpu_block_size"))
            m_gpu_workspace->setBlockSize(gfnff_cfg.value("gpu_block_size", 0));

        // Claude Generated (Oct 2026): per-triple hydrogen-bond energies. The device evaluates the term, so
        // GFNFF::setRecordHBondEnergies()/hydrogenBondEnergies() go to this workspace; a caller reaches them
        // through gfnffInstance() as on the CPU. The device copy is downloaded only when asked for.
        m_gfnff->setHBondEnergySource(
            [this](bool on) {
                if (m_gpu_workspace) {
                    bindDevice();
                    m_gpu_workspace->setRecordHBondEnergies(on);
                }
            },
            [this]() {
                std::vector<GFNFFHBondEnergy> out;
                if (m_gpu_workspace) {
                    bindDevice();
                    m_gpu_workspace->downloadHBondEnergies(out);
                }
                return out;
            });

        // Task #10 (Jun 2026): CN-derivative pair-list regen + cutoff knobs.
        // Prefer the nested gfnff-scoped value, fall back to top-level m_parameters.
        auto cfg_get_bool = [&](const char* k, bool d) {
            if (gfnff_cfg.contains(k)) return gfnff_cfg.value(k, d);
            return m_parameters.value(k, d);
        };
        auto cfg_get_int = [&](const char* k, int d) {
            if (gfnff_cfg.contains(k)) return gfnff_cfg.value(k, d);
            return m_parameters.value(k, d);
        };
        auto cfg_get_dbl = [&](const char* k, double d) {
            if (gfnff_cfg.contains(k)) return gfnff_cfg.value(k, d);
            return m_parameters.value(k, d);
        };
        m_cn_pair_regen         = cfg_get_bool("gpu_cn_pair_regen", true);
        m_cn_pair_regen_every   = cfg_get_int("gpu_cn_pair_regen_every", 0);
        m_cn_pair_cutoff_factor = cfg_get_dbl("gpu_cn_pair_cutoff_factor", 2.5);
        m_gpu_workspace->setCNPairCutoffFactor(m_cn_pair_cutoff_factor);
        // A16 (Nov 2026, Claude Generated): the device CN, its chain rule and its virial use the CN
        // range of the CPU (GFNFF::cnDerivativeRangeBohr): cn_cutoff_bohr > 0 is the strict test
        // r^2 < rc^2 of CNCalculator::calculateGFNFFCNWithNeighbors, i.e. r^2 <= nextafter(rc^2, 0);
        // cn_cutoff_bohr = 0 the test r^2 <= cnthr(cn_accuracy) of CNCalculator::calculateGFNFFCN.
        // Same lookup as GFNFF (the gfnff scope wins over the flat key), same fallbacks (10.0, 1.0).
        if constexpr (Backend::has_cn_cutoff) {
            // Dec 2026 (lgfnff LG0a): from the one cutoff set GFNFF::cutoffs()
            const double cn_cut = m_gfnff->cutoffs().cn_cutoff_bohr;
            const double r2_max = cn_cut > 0.0
                ? std::nextafter(cn_cut * cn_cut, 0.0)
                : CNCalculator::gfnffAccuracyThresholdSqBohr(m_gfnff->cutoffs().cn_accuracy);
            m_gpu_workspace->setCNCutoffR2Max(r2_max);
        }
        // L1 (Nov 2026, Claude Generated): faster list rebuilds with a cell, identical lists (gfnff list_fast_rebuild)
        if constexpr (Backend::has_cn_cutoff)
            m_gpu_workspace->setListFastRebuild(cfg_get_bool("list_fast_rebuild", true));
        // K1 (Oct 2026, Claude Generated): CN pair list as a Verlet list with skin s.
        // The list holds every pair with r < f*rs + 2s (rs = rcov_i + rcov_j, 4/3-scaled D3 radii,
        // f = gpu_cn_pair_cutoff_factor). A pair NOT in the list had r_build >= f*rs + 2s; after every
        // atom moved by at most D since the build, r >= f*rs + 2s - 2D. The list is rebuilt once
        // D > D_allow = s + rs_min/2 * (f - 1 - x_tail/|kn|), rs_min = smallest rs among the elements
        // present. Then every missing pair has r >= rs*(1 + x_tail/|kn|), so its erf-CN term is at most
        // 0.5*erfc(x_tail) and its dCN/dr at most |kn|/(rs*sqrt(pi))*exp(-x_tail^2). With kn = -7.5 and
        // x_tail = 8: 5.6e-30 per pair (CN) and 4.2e-28 / Bohr per pair (derivative, H-H, rs = 1.61 Bohr).
        // f = 2.5, H-H: rs_min = 1.61 Bohr, D_allow = s + 0.35 Bohr. Legacy (s < 0): rebuild on the
        // topology check only, list cutoff f*rs exactly as before.
        m_cn_pair_skin = cfg_get_dbl("gpu_cn_pair_skin_bohr", 1.0);
        if constexpr (Backend::has_cn_pair_skin) {
            if (m_cn_pair_skin >= 0.0) {
                constexpr double kn_abs = 7.5;   // |kn| of the GFN-FF erf CN (computeCN, k_cn_compute_pairs)
                constexpr double x_tail = 8.0;   // erf argument the missing pairs are guaranteed to exceed
                double rcov_min = 1e30;
                for (int z : m_atom_types) {
                    if (z >= 1 && z <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
                        rcov_min = std::min(rcov_min, GFNFFParameters::covalent_rad_d3[z - 1] * (4.0 / 3.0));
                }
                const double rs_min = 2.0 * rcov_min;
                // For f < 1 + x_tail/|kn| (2.07) even a fresh list misses larger terms; then the margin is
                // 0 and a stale list misses nothing that a fresh list keeps (r >= f*rs for every rs).
                const double c_tail = m_cn_pair_cutoff_factor - 1.0 - x_tail / kn_abs;
                const double margin = c_tail > 0.0 ? 0.5 * rs_min * c_tail : 0.0;
                m_cn_pair_max_disp = std::max(0.0, m_cn_pair_skin + margin);
                m_gpu_workspace->setCNPairSkin(m_cn_pair_skin);
                if (CurcumaLogger::get_verbosity() >= 3)
                    CurcumaLogger::info(fmt::format("  GPU CN pair list: skin {:.3f} Bohr, rebuild above {:.3f} Bohr displacement",
                                                    m_cn_pair_skin, m_cn_pair_max_disp));
            }
        }
        // K2/K3 (Oct 2026, Claude Generated): stream overlap; fallbacks are the PARAM defaults.
        m_eeq_overlap  = cfg_get_bool("gpu_eeq_overlap", true);
        m_disp_overlap = cfg_get_bool("gpu_dispersion_overlap", true);
        // Oct 2026 (Claude Generated): rebuilt D4/repulsion lists reach the device through the
        // staged pinned upload (same bytes, parallel conversion); fallback is the PARAM default.
        if constexpr (Backend::has_staged_list_upload)
            m_gpu_workspace->setStagedListUpload(cfg_get_bool("gpu_staged_list_upload", true), m_host_threads);
        // Claude Generated (Oct 2026): H-bond triples enumerated on the device (CUDA and ROCm, default on).
        if constexpr (Backend::has_device_hb_detect) {
            // the rev hybrid's host workspace needs the H-bond list (HB CN of the X-H bonds, hbcoop pairs): host detection
            m_hb_detect_on_device = !m_rev_hybrid && cfg_get_bool("gpu_hb_detect_on_device", true);
            m_hb_detect_verify = m_hb_detect_on_device && cfg_get_bool("gpu_hb_detect_verify", false);
        }
        // Claude Generated (Sep 2026): per-step D4 C6 refresh on the device, same switch as the
        // CPU path (the CPU 'Stale-CN fix B' block in GFNFF prepareCNAndEEQ).
        m_gpu_workspace->setDispersionC6Update(cfg_get_bool("dispersion_c6_update", true));

        // Deliverable 3 (Jun 2026): route high-fragment EEQ to the exact CPU PCG.
        // Backend default: 0 on CUDA (device Schur handles it), 16 on ROCm.
        // Claude Generated (Sep 2026, MULTI_GPU_GAPS F-13): read only where the backend has
        // no device Schur paths (ROCm). The key is documented as "ROCm only", and on CUDA the
        // host EEQ it selects is the path that segfaults inside a CUDA process on polymer_2x
        // (TECHNICAL_DEBT.md F-Q9), so the CUDA wrapper keeps its trait default (0).
        if constexpr (!Backend::has_device_schur) {
            m_eeq_cpu_fragment_threshold = cfg_get_int("eeq_rocm_cpu_fragment_threshold",
                                                       Backend::default_eeq_cpu_fragment_threshold);
            m_eeq_cpu_route_forced = gfnff_cfg.contains("eeq_rocm_cpu_fragment_threshold")
                                  || m_parameters.contains("eeq_rocm_cpu_fragment_threshold");
        }

        // Phase 2: Upload C6 reference table for GPU dc6dcn per-pair computation
        D4ParameterGenerator* d4 = m_gfnff->getD4Generator();
        if (d4 && !d4->getC6FlatCache().empty()) {
            m_gpu_workspace->uploadC6ReferenceTable(d4->getC6FlatCache(), d4->getRefN());
            // Phase 6: Upload reference CN values for GPU Gaussian weight kernel
            m_gpu_workspace->uploadRefCN(d4->getRefCN());

            // WP-A (Jun 2026): opt-in on-device D4 dispersion pair-list build. Replaces
            // the host GenerateDispersionPairsNative O(N^2) loop + the per-build H2D
            // upload of the pair arrays (the host-uploaded SoA from the ctor is
            // overwritten here). Needs CN + gw on the device first. Default OFF: the
            // proven host build stays the reference; the ROCm workspace additionally rebuilds
            // the gather CSR. See docs/GFNFF_PERFORMANCE_LEVERS.md.
            if (m_disp_pairs_requested) {
                m_disp_pairs_on_device = true;
                uploadCellToDevice();   // S1: the device pair build applies the minimum image of the cell
                buildDispersionPairsOnDevice();
                if (CurcumaLogger::get_verbosity() >= 1)
                    CurcumaLogger::info("GFN-FF GPU: D4 dispersion pair list built on device (gpu_disp_pairs_on_device)");
            }
            // Claude Generated (Nov 2026, S1): homogeneous D4 tail (A3c) on the device, with the radii and zeta of the
            // host set-up (one source: GFNFF::dispersionRadiiBohr(), D4ParameterGenerator::atomZeta()).
            if constexpr (Backend::has_periodic_local_terms)
                uploadDispersionTailToDevice();   // A1 (Nov 2026): also after a cell change or a radius freeze
        }

        // Claude Generated (March 2026): GPU EEQ solver (cuSOLVER/rocSOLVER Cholesky)
        // EEQ staging buffers pre-allocated above (before device init). Create solver here.
        // Lazy refactorization is RMSD-based: force_refactor flag passed per solve() call.
        // G3 (Dec 2026, Claude Generated): -gfnff.cuda_eeq_fp32 (auto: false on CUDA, true on SYCL); ROCm constructs as before.
        if constexpr (Backend::has_eeq_fp32_matrix) {
            m_gpu_workspace->setD4PairFP32(cfg_get_bool("gpu_d4_fp32", false));   // Dec 2026
            const bool fp32_matrix = eeqFp32Wanted();
            // Dec 17, 2026 (Claude Generated): in the periodic hybrid the device solver is never called for Phase 2, so it
            // is created without the N x N matrix (the lazy allocation of the FP32 mode).
            m_eeq_gpu = std::make_unique<GpuEEQSolver>(natoms, fp32_matrix || m_periodic_hybrid, Backend::eeq_packed_matrix);
            if (cfg_get_bool("rocm_eeq_no_matrix", false))
                CurcumaLogger::warn("GFN-FF GPU EEQ: -gfnff.rocm_eeq_no_matrix is implemented on ROCm only, ignored");
            if (fp32_matrix && Backend::eeq_fp32_default)
                CurcumaLogger::info("GFN-FF GPU EEQ: " + m_eeq_gpu->fp32MatrixStatus() + " (default, -gfnff.cuda_eeq_fp32 false = FP64)");
            else if (fp32_matrix && CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::warn("GFN-FF GPU EEQ: " + m_eeq_gpu->fp32MatrixStatus()
                                    + " (-gfnff.cuda_eeq_fp32, changes results; projected PCG only)");
        } else {
            m_eeq_gpu = std::make_unique<GpuEEQSolver>(natoms);
            // Claude Generated (Dec 18, 2026): the CUDA-only switches were ignored here without a word; warning, and a
            // stop under -gpu_strict (counted like a fallback).
            for (const char* k : { "cuda_eeq_fp32", "gpu_d4_fp32" })
                if (std::string(k) == "cuda_eeq_fp32" ? eeqFp32Wanted() : cfg_get_bool(k, false)) {
                    const std::string msg = fmt::format("GFN-FF {}: -gfnff.{} is implemented on CUDA only, ignored", Backend::name, k);
                    CurcumaLogger::warn(msg);
                    if (curcuma::gpuStrict()) curcuma::reportGpuFallback("GFN-FF: CUDA-only switch on another backend", msg);
                }
            // Claude Generated (Dec 2026): ROCm only (the switch is read by the ROCm method class into RocmGfnffOptions)
            if (cfg_get_bool("rocm_eeq_no_matrix", false) && CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::warn("GFN-FF GPU EEQ: projected PCG without the N x N matrix (-gfnff.rocm_eeq_no_matrix, "
                                    "changes results; dense solve paths still allocate it)");
        }
        m_eeq_priority_set = false;   // K2/K3: new solver stream has default priority

        // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md F-3): split ONE molecule over several
        // GPUs - the Coulomb tiles and the projected-PCG EEQ (matrix column blocks + matvec).
        // gpu_split_devices: auto (default) = the -gpu_devices pool, else every visible device,
        // unless this is a leased batch worker or the run is pinned with an explicit -gpu_device;
        // a comma list; none/off. Used from gpu_split_min_atoms on.
        // Nov 2026 (ROCM_PARITY_A6): a backend with has_multi_gpu_split_opt_in (ROCm) compiles the same block, but the
        // split runs only with -gfnff.rocm_multi_gpu_split true (never run with more than one device).
        if constexpr (Backend::has_multi_gpu_split || Backend::has_multi_gpu_split_opt_in) {
            std::string spec = Backend::multi_gpu_split_on_request ? "none" : "auto";
            for (const json* scope : { &gfnff_cfg, &m_parameters })
                if (scope->contains("gpu_split_devices") && (*scope)["gpu_split_devices"].is_string()) {
                    spec = (*scope)["gpu_split_devices"].get<std::string>();
                    break;
                }
            const int min_atoms = cfg_get_int("gpu_split_min_atoms", 1000);
            const int leased = curcuma::leasedGpuDevice();
            const bool auto_dev = m_parameters.value("gpu_device_auto", false);
            const bool pinned = leased < 0 && m_parameters.contains("gpu_device") && !auto_dev;
            std::vector<int> devs;
            if (spec == "auto" || spec == "all") {
                if (leased < 0 && (!pinned || spec == "all")) {
                    const auto& pool = curcuma::GpuDevicePool::instance();
                    if (pool.active()) devs = pool.devices();
                    else for (int d = 0; d < Backend::deviceCount(); ++d) devs.push_back(d);
                }
            } else if (spec != "none" && spec != "off" && !spec.empty()) {
                std::stringstream ss(spec);
                for (std::string tok; std::getline(ss, tok, ',');) {
                    try { devs.push_back(std::stoi(tok)); } catch (...) {
                        CurcumaLogger::warn("gpu_split_devices: cannot parse '" + tok + "'");
                    }
                }
                if (leased >= 0 && !devs.empty()) {
                    CurcumaLogger::warn("-gpu_split_devices ignored in a batch worker (leased device "
                                        + std::to_string(leased) + ")");
                    curcuma::reportGpuFallback("-gpu_split_devices ignored in a batch worker");
                    devs.clear();
                }
            }
            // Claude Generated (Nov 2026, S0): the multi-GPU Coulomb/EEQ split uses the non-periodic matrix columns; with
            // a cell it must stay off (setMolecule() refuses a cell already, this is the second line).
            if (devs.size() > 1 && m_gfnff->hasPBC()) {
                CurcumaLogger::warn("gpu_split_devices: ignored with a periodic cell (the split EEQ/Coulomb is not periodic)");
                devs.clear();
            }
            // Claude Generated (Nov 2026, ROCM_PARITY_A6): opt-in gate of an unreleased split (ROCm). Without the switch
            // an explicit request (a device list or "all") is refused with a counted fallback; "auto" stays silent, as
            // before the port. With the switch the EEQ split runs and the run says that it is unverified.
            if constexpr (!Backend::has_multi_gpu_split) {
                if (devs.size() > 1) {
                    const bool explicit_request = spec != "auto";
                    if (!cfg_get_bool("rocm_multi_gpu_split", false)) {
                        if (explicit_request) {
                            const std::string msg = std::string("gpu_split_devices: the ") + Backend::name
                                + " multi-GPU split (EEQ, Coulomb tiles, D4) has never run with more than one device and is off; "
                                  "-gfnff.rocm_multi_gpu_split true enables it. This calculation uses one device.";
                            CurcumaLogger::warn(msg);
                            curcuma::reportGpuFallback("GFN-FF multi-GPU split not enabled on " + std::string(Backend::name),
                                                       "-gfnff.rocm_multi_gpu_split false");
                        }
                        devs.clear();
                    }
                    // With the switch: the warning that the path is unverified comes with the first split report
                    // after the first calculation (the set-up can run at verbosity 0, e.g. inside -md).
                }
            }
            if (devs.size() > 1) {
                // FP32 tile split: EEQ and Coulomb tiles, the compact D4 list by launchDispersionHelpersEarly(). The older dispersion
                // split needs the explicit pair list on this device (about 10 GB at 41000 atoms) and stays off then.
                const bool tile_split = Backend::has_fp32_tile_split && eeqFp32Wanted();
                if constexpr (Backend::has_fp32_tile_split) m_gpu_workspace->setCoulombSplitDevices(devs, min_atoms, !tile_split);
                else m_gpu_workspace->setCoulombSplitDevices(devs, min_atoms);
                m_eeq_gpu->setSplitMixedPrecision(cfg_get_bool("gpu_eeq_mixed_precision", true),
                                                  cfg_get_dbl("gpu_eeq_mixed_rho", 1e-5));
                m_eeq_gpu->setSplitDevices(devs, std::max(min_atoms, cfg_get_int("gpu_split_eeq_min_atoms", 4000)));
                if constexpr (Backend::has_fp32_tile_split) m_eeq_gpu->setTileSplit(tile_split);
                m_split_configured = true;
            }
        }

        // WP-B (Jun 2026): FP32-factor + FP64 iterative-refinement EEQ solve. Opt-in on
        // both backends (default off until per-card tuned, mirroring the xTB
        // scf_mixed_precision X-AP3 default-off-on-CUDA policy). Reads
        // gfnff.eeq_mixed_precision, falling back to the global scf_mixed_precision intent;
        // refine steps via eeq_mixed_precision_iters (default 2, min 1). Targets the
        // factor-dominated few-fragment paths; the nfrag>1 general path stays FP64 (see
        // eeq_solver_gpu.cu / rocm/eeq_solver_hip.hiph).
        {
            bool mp = cfg_get_bool("eeq_mixed_precision",
                                   cfg_get_bool("scf_mixed_precision", false));
            int  mp_iters = cfg_get_int("eeq_mixed_precision_iters", 2);
            m_eeq_gpu->setMixedPrecision(mp, mp_iters);
            // Claude Generated (Dec 19, 2026): -gfnff.farfield_shortcut false reaches the device Coulomb and EEQ kernels
            // (device constants, process-wide per device, set at every construction). Default: 1/r from g r >= 6.5 on the
            // device and on the CPU (one threshold, coulomb_farfield.h; erf is exactly 1 in FP64 there).
            {
                const bool ff = cfg_get_bool("farfield_shortcut", true);
                m_eeq_gpu->setFarfieldShortcut(ff);
                if (m_gpu_workspace) m_gpu_workspace->setFarfieldShortcut(ff);
                if (!ff && CurcumaLogger::get_verbosity() >= 1)
                    CurcumaLogger::warn("GFN-FF GPU: far-field shortcut off (-gfnff.farfield_shortcut false), erf for every pair");
            }
            if (mp && CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::info(fmt::format(
                    "GFN-FF GPU EEQ: FP32 factor + FP64 iterative refinement ({} step(s))",
                    (mp_iters < 1 ? 1 : mp_iters)));
        }

        // WP2: Upload topology-constant EEQ parameters to GPU.
        // cn=Zero because chi_corrected_static and cnf are CN-independent.
        {
            GFNFF::EEQGPUParams topo_params = deviceEEQTopologyParams(natoms);
            m_gpu_workspace->uploadEEQTopologyParams(topo_params);
            m_eeq_fraglist         = topo_params.fraglist;
            m_eeq_rhs_constraints  = topo_params.rhs_constraints;
            m_eeq_nfrag            = topo_params.nfrag;

            // WP6: upload fragment topology for batched Cholesky (nfrag > 1), and since Sep 2026
            // also for one fragment on the device-Schur backend, which then takes the projected
            // PCG from eeq_ppcg_min_atoms on like the CPU (F-4; see singleFragmentPPCG()).
            if (m_eeq_nfrag > 1 || (m_eeq_nfrag == 1 && (Backend::has_device_schur || Backend::has_device_ppcg))) {
                m_eeq_gpu->uploadFragmentTopology(m_eeq_nfrag, m_eeq_fraglist, natoms);
                // WP7-B: cache min inter-fragment distance for batched-solver warning.
                m_eeq_batched_check_pending = true;  // batched error estimate once per topology
            }
        }

        if (CurcumaLogger::get_verbosity() >= 1) {
            CurcumaLogger::success(fmt::format(
                "gfnff-gpu: GPU workspace ready ({} atoms, {} bonds, {} disp pairs, GPU EEQ enabled)",
                natoms, m_gpu_workspace->bondCount(), m_gpu_workspace->dispersionCount()));
        }
        // Claude Generated (Nov 2026, S2): set here, not only in setMolecule(), because a react-topology rebuild
        // (calculateEnergy) constructs a fresh workspace through this function; without it the device pair Coulomb
        // would run next to the host Ewald term (double count). m_periodic_hybrid is fixed before InitialiseMolecule().
        if constexpr (Backend::has_periodic_hybrid) {
            if (m_periodic_hybrid)
                m_gpu_workspace->setCoulombPairOnDevice(false);
        }
        if constexpr (gfnffBackendVramReport<Backend>::value) {
            if (gfnffVramReportEnabled()) reportDeviceMemory("setup");
        }

        return true;

    } catch (const std::exception& e) {
        m_has_error = true;
        m_error_message = std::string(Backend::workspace_name) + " init failed: " + e.what();
        CurcumaLogger::error(m_error_message);
        return false;
    }
}

// ---------------------------------------------------------------------------
// calculateEnergy — orchestrate CN/EEQ/state/calculate (no delegation to GFNFF::Calculation)
// ---------------------------------------------------------------------------

template <class Backend>
double GFNFFGpuMethodImpl<Backend>::calculateEnergy(bool gradient)
{
    bindDevice();
    CitationRegistry::cite("gfnff");
    CitationRegistry::cite("d4", "gfnff");
    CitationRegistry::cite("eeq", "gfnff");
    CitationRegistry::cite("pyykko", "gfnff");
    CitationRegistry::cite("sanderson", "gfnff");
    CitationRegistry::cite("ghosh_islam", "gfnff");
    CitationRegistry::cite("atm", "d3");
    CitationRegistry::cite("bj", "d3");
    CitationRegistry::cite("casimir_polder", "d4");
    if (!m_initialized || !m_gfnff || !m_gpu_workspace) {
        CurcumaLogger::error("GFNFFGPUMethod: not initialized");
        return 0.0;
    }
    // Dec 2026 (VRAM report): runs at every exit of this call; prints only, see reportDeviceMemory()
    struct VramAfterCall {
        GFNFFGpuMethodImpl* self;
        ~VramAfterCall() { self->reportDeviceMemoryAfterCall(); }
    } vram_after_call{ this };

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== GFNFFGPUMethod::calculateEnergy() START (GPU path) ===");
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    // -gfnff.dev_stepphase=1: GAP lines name the host sections that no phase timer covers (> 0.5 ms)
    static const bool gap_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto gap_t = t0;
    auto gap_lap = [&](const char* what) {
        if (!gap_log) return;
        const auto now = std::chrono::high_resolution_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(now - gap_t).count();
        if (ms > 0.5) fmt::print(stderr, "GAP {} {:.2f}\n", what, ms);
        gap_t = now;
    };

    // Claude Generated (May 2026): Enable per-stream kernel timing at verbosity >= 2.
    // This disables CUDA Graph replay so events get recorded each step.
    // Claude Generated (Sep 2026): OR with m_force_phase_timing (set by
    // setForcePhaseTiming(), driven by -md_diagnostics_timing) — this used to be an
    // unconditional overwrite, so a diagnostics run below verbosity 2 silently lost
    // GPU kernel timing every step even though it had asked to force it on.
    if (m_gpu_workspace) {
        m_gpu_workspace->setRecordKernelTimings(
            CurcumaLogger::get_verbosity() >= 2 || m_force_phase_timing);
        // Static-Mode (WP-S1, May 2026): propagate frozen-state flags so GPU kernels for
        // CN / Gaussian-weights / dc6dcn / EEQ-charge-upload are skipped this step.
        m_gpu_workspace->setStaticFlags(
            m_gfnff->staticCNFrozen(),
            m_gfnff->staticChargesFrozen());
    }

    try {

    // === Phase 3: CPU/GPU Overlap Architecture (Claude Generated March 2026) ===
    //
    // Pipeline:
    //   1. GPU: computeCN → sync (need CN for EEQ)
    //   2. CPU: prepareCNAndEEQ (O(N³) EEQ solver)
    //      GPU: charge-independent kernels run in parallel (dispersion, repulsion,
    //           bonds, angles, dihedrals, inversions, storsions, hbonds, batm, atm, xbonds)
    //   3. CPU done → upload EEQ charges → launch Coulomb + postprocess → download
    //
    // This overlaps the expensive EEQ solver with ~12 GPU kernels that don't need charges.

    const int N = static_cast<int>(m_atom_types.size());
    const GeoGradMatrix& geom_bohr = m_gfnff->getGeometryBohr();

    // Claude Generated (April 2026): Upload PBC unit cell to GPU constant memory (S1: every step, also the
    // "no cell" state, because the symbols are process-wide per device; unchanged values are not re-copied)
    uploadCellToDevice();
    if (m_periodic_hybrid) {
        followHostCellChanges();   // A1 (Nov 2026): barostat cell changes and the radius freeze
        if constexpr (Backend::has_periodic_hybrid && !Backend::has_periodic_virial) {
            // B1 (Nov 24, 2026, ROCm parity): the hybrid without a device virial (ROCm, item B2 open). The host would
            // assemble only its Ewald part; refuse instead, virialValid() stays false (SimpleMD stops with its message).
            if (m_gfnff->wantVirial() && !m_virial_refusal_reported) {
                m_virial_refusal_reported = true;
                CurcumaLogger::error(std::string("GFN-FF GPU periodic hybrid on ") + Backend::name
                                     + ": no device virial (pressure, barostat) on this backend; use the CPU method or CUDA");
            }
        }
        if constexpr (Backend::has_periodic_virial) {
            m_gpu_workspace->setWantVirial(m_gfnff->wantVirial());
            double thr1 = 0.0, thr2 = 0.0;   // HB-X (Nov 2026): the host's thresholds and PARAMs
            m_gfnff->hbSearchThresholds(thr1, thr2);
            m_gpu_workspace->setHBCrossing(m_gfnff->pressureHBCrossing(), m_gfnff->pressureCrossingShell(), thr1, thr2, thr2);
        }
    }

    // --- Step 0: GPU topology displacement check (Claude Generated March 2026) ---
    // Runs on GPU where coords already live. Result fed to GFNFF::needsFullTopologyUpdate()
    // to skip CPU O(N) Eigen matrix subtraction.
    const auto t_pre_start = std::chrono::high_resolution_clock::now();
    m_gpu_workspace->setGeometry(geom_bohr);

    // React topology mode (Claude Generated Aug 2026): run the CPU hysteresis scan;
    // when it rebuilt the bonded terms, the whole device workspace is stale (bond/angle/
    // torsion SoAs, repulsion partition, Coulomb params, EEQ fragment topology). Rebuild
    // it from the refreshed cached parameter set by re-running initGPUWorkspace().
    // (Since Sep 2026 the previous parameter set is freed here; it used to be leaked, F-16.)
    m_gfnff->updateReactiveTopologyIfNeeded();
    if (m_rev_react) {
        // Claude Generated (Dec 4, 2026, rev_gpu_react, docs/REV_GFNFF_REACT_GPU.md): the slot generation decides, not the
        // rebuild flag (an end of a transition and a fading-well regeneration change the slot without it). A transition in
        // flight blends 2^k complete corners (own EEQ charges, own pair lists, dE/ds of the full corner energies): the
        // device evaluates one topology, so such a call runs the CPU code on the host instance (scan already done).
        (void)m_gfnff->consumeReactRebuild();
        FFWorkspace* ws = m_gfnff->getWorkspace();
        if (ws && ws->transitionActive())
            return reactHostStep(gradient);
        if (ws && ws->topologyGeneration() != m_react_dev_gen) {
            if (!rebuildReactDevice(geom_bohr))
                return 0.0;
        }
        // The CPU path asks for the cached topology in every call (prepareCNAndEEQ), which takes the 0.5-Bohr full
        // topology decision against the host reference geometry; a hybrid call must take it in the same calls, or the
        // re-derived topology (hybridisation, Phase-1 charges) that the next host call and slot generation read differs.
        (void)m_gfnff->getTopologyInfo();
        ++m_react_dev_steps;
        m_react_last_host = false;
    } else if (m_gfnff->consumeReactRebuild()) {
        m_gpu_workspace.reset();
        m_eeq_gpu.reset();
        if (!initGPUWorkspace()) {
            m_has_error = true;
            m_error_message = "react topology rebuild: GPU workspace reconstruction failed";
            CurcumaLogger::error(m_error_message);
            return 0.0;
        }
        m_gpu_workspace->setGeometry(geom_bohr);
        m_cn_pairs_generated = false;
        m_eeq_has_ref_geom = false;
    }
    gap_lap("after_setgeometry_react");

    // K1 (Oct 2026, Claude Generated): true when the CN pair list is a Verlet list with its own
    // reference geometry (see initGPUWorkspace() for the threshold derivation).
    bool cn_pair_skin_mode = false;
    if constexpr (Backend::has_cn_pair_skin)
        cn_pair_skin_mode = (m_cn_pair_skin >= 0.0);

    {
        bool needs_topo_update = m_gpu_workspace->checkDisplacement(0.5);
        // Dec 4, 2026 (rev_gpu_react): the host decides the full topology update by its own 0.5-Bohr rule, as on the CPU.
        // In react mode the re-derived cached topology feeds the next slot generation, and the device reference
        // geometry (reset by every device rebuild) differs from the host's, so the device decision would differ.
        if (!m_rev_react)
            m_gfnff->setExternalTopologyDecision(needs_topo_update);
        if (needs_topo_update && !m_frag_placement_key.empty())
            recheckFragPlacement();   // Nov 2026: ensemble placement re-plan (counted fallback on a change)
        if (needs_topo_update && !cn_pair_skin_mode) {
            // Reference geometry updated after topology recalculation (triggered inside prepareCNAndEEQ)
            // — updateReferenceGeometry() called below after prepareCNAndEEQ.
            // Task #10 (Jun 2026): the CN-derivative pair list is built from the current
            // geometry; when atoms have moved past the displacement threshold it is stale,
            // so drop the latch to force a rebuild in the gradient block below.
            if (m_cn_pair_regen)
                m_cn_pairs_generated = false;
        }
    }
    gap_lap("after_checkDisplacement");

    // K1 (Oct 2026, Claude Generated): rebuild an existing CN pair list BEFORE computeCN when an
    // atom moved more than m_cn_pair_max_disp since its build, so this step's CN and chain rule
    // both see a list that misses no pair with a contribution above 0.5*erfc(8). The first list
    // is still built after computeCN (below), exactly as before, so a single point is unchanged.
    if constexpr (Backend::has_cn_pair_skin) {
        if (cn_pair_skin_mode && m_cn_pair_regen && m_cn_pairs_generated
            && m_gpu_workspace->cnPairListStale(m_cn_pair_max_disp)) {
            m_gpu_workspace->generateCNPairListOnGPU();
        }
    }
    gap_lap("after_K1_cnlist_rebuild");

    // --- Step 1: GPU CN computation (G-P1: truly async, no sync here) ---
    // k_cn_compute + k_dlogdcn + 3 async D2H launches on main stream.
    // d_cn_final / d_dlogdcn are already on GPU and correct after this call.
    // finalizeCNForCPU() is called after Phase 4 launch to sync without sleeping.
    // Static-Mode (WP-S1): skip when frozen_cn — d_cn_final/d_dlogdcn retain previous-step values.
    auto t_cn_start = std::chrono::high_resolution_clock::now();
    m_last_gpu_prep_timing.pre = std::chrono::duration<double, std::milli>(t_cn_start - t_pre_start).count();
    if (!m_gpu_workspace->frozenCN()) {
        m_gpu_workspace->computeCN(m_atom_types);
    }
    // G-P1: removed immediate sync + memcpy + setD3CN here.
    // d_cn_final → d_cn D2D copy happens inside prepareAndLaunchChargeIndependent().
    // setD3CN() no longer needed: d_cn is populated GPU-side from d_cn_final.
    auto t_cn_end = std::chrono::high_resolution_clock::now();

    // --- Step 2a: Set up gradient state (CN pairs) ---
    // G-P1: dlogdcn is already on GPU from k_dlogdcn; setDlogDCN() removed (redundant).
    // d_dlogdcn is used directly by k_cn_chainrule via the main stream ordering.
    if (gradient) {
        // Task #10 (Jun 2026): optional periodic forced regen as an MD safety net for
        // slow drift that never trips the 0.5 Bohr displacement check above.
        if (m_cn_pair_regen_every > 0 && (m_cn_pair_grad_steps % m_cn_pair_regen_every == 0))
            m_cn_pairs_generated = false;
        ++m_cn_pair_grad_steps;

        if (!m_cn_pairs_generated) {
            m_gpu_workspace->generateCNPairListOnGPU();
            m_cn_pairs_generated = true;
        }
        // G-P1: removed: memcpy dlogdcn from pinned + setDlogDCN()
        // k_dlogdcn already wrote d_dlogdcn on main stream before prepareAndLaunch.
    }
    auto t_dlogdcn_end = std::chrono::high_resolution_clock::now();

    // --- Step 2c: Dynamic HB/XB re-detection (must happen before kernel launch) ---
    // Nov 2026 (S2 finding): Step 2b (per-bond HB coordination numbers) used to run BEFORE this refresh, so on every
    // step on which the HB/XB lists were rebuilt the HB CN of the X-H bonds (k_hb_cn_per_atom over the HB alpha pairs,
    // updateHBAlphaPairs below) was still that of the previous list; the CPU computes it in calculate() after
    // updateHBXBIfNeeded(). Harmless-looking during a normal MD (one stale step per refresh), but on an MD restart
    // whose first geometry lies 1 ps away from the set-up geometry the first step carried +1.6e-3 Eh in the bond term
    // (60 H2O in a 44 Bohr cell, CPU -16.0752005 vs GPU -16.0736371 Eh, forces consistent only from step 2). Step 2b
    // now follows the refresh (below), as on the CPU. A single point is unchanged (no refresh fires at step 0).
    auto t_hbxb_start = std::chrono::high_resolution_clock::now();
    // -gfnff.dev_stepphase=1: sub-timers of a fired refresh (stderr), Claude Generated (Oct 2026)
    static const bool hb_phase_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto hb_t = std::chrono::steady_clock::now();
    auto hb_lap = [&](const char* what) {
        if (!hb_phase_log) return;
        const auto now = std::chrono::steady_clock::now();
        fmt::print(stderr, "HBXBSUB {} {:.2f}\n", what, std::chrono::duration<double, std::milli>(now - hb_t).count());
        hb_t = now;
    };
    bool hbxb_updated = false;
    bool hb_on_device = false;                       // the H-bond list of this refresh was built on the device
    std::vector<int> dev_hb_i, dev_hb_j, dev_hb_k;   // its (A, H, B) triples on the host
    if constexpr (Backend::has_device_hb_detect) {
        if (m_hb_detect_on_device) {
            hb_on_device = true;
            if (m_gfnff->hbxbRefreshDue()) {
                hb_lap("refresh_due");
                const Vector& topo_q = m_gfnff->getTopologyInfo().topology_charges;
                const auto in = m_gfnff->prepareHBDetectInputs(topo_q);
                hb_lap("prepare_inputs");
                std::vector<int> dev_case, dev_parent;
                const int n_hb = m_gpu_workspace->detectHBondsOnDevice(in, dev_hb_i, dev_hb_j, dev_hb_k,
                    m_hb_detect_verify ? &dev_case : nullptr, m_hb_detect_verify ? &dev_parent : nullptr);
                hb_lap("device_detect");
                if (m_hb_detect_verify)
                    verifyDeviceHBList(dev_hb_i, dev_hb_j, dev_hb_k, dev_case, dev_parent);
                auto xb = m_gfnff->detectXBForDevice();
                hb_lap("xb_detect");
                m_gfnff->commitHBXBDeviceUpdate(n_hb, std::move(xb));
                hb_lap("commit");
                hbxb_updated = m_gfnff->consumeHBXBUpdate();
            }
        }
    }
    if (!hb_on_device) {
        m_gfnff->updateHBXBIfNeeded(nullptr);
        hbxb_updated = m_gfnff->consumeHBXBUpdate();
    }
    // Dec 4, 2026 (rev_gpu_react): a device workspace rebuilt from the slot parameter set carries the H/X-bond lists of
    // that set's generation; the host lists may have been refreshed since (host-evaluated transition steps)
    if (m_react_force_list_upload && !hb_on_device) {
        hbxb_updated = true;
        m_react_force_list_upload = false;
    }
    const auto t_hb_det_end = std::chrono::high_resolution_clock::now();
    m_last_gpu_prep_timing.hb_detect = std::chrono::duration<double, std::milli>(t_hb_det_end - t_hbxb_start).count();
    m_last_gpu_prep_timing.hb_rebuild = 0.0;
    m_last_gpu_prep_timing.hb_upload = 0.0;
    if (hbxb_updated) hb_lap("detect");
    if (hbxb_updated) {
        if (!hb_on_device)
            m_gpu_workspace->updateHBonds(m_gfnff->getLastHBonds(), m_atom_types);
        m_gpu_workspace->updateXBonds(m_gfnff->getLastXBonds(), m_atom_types);
        const auto t_hb_up1 = std::chrono::high_resolution_clock::now();
        m_last_gpu_prep_timing.hb_upload = std::chrono::duration<double, std::milli>(t_hb_up1 - t_hb_det_end).count();
        hb_lap("upload_hb_xb");

        // Claude Generated (Apr 2026): Propagate HB re-detection to bond metadata and alpha pairs.
        // Without this, the bond SoA's nr_hb/hb_H_atom and the HB alpha pair list become stale,
        // causing gradient errors at H-bond atoms during optimization/MD.
        // Reference: Fortran gfnff_ini2.f90:1008-1060 (bond_hb_AHB_set0/set1)
        if (m_gpu_params) {
            const auto t_hb_rb0 = std::chrono::high_resolution_clock::now();
            auto hb_update = hb_on_device
                ? m_gfnff->rebuildBondHBDataFromTriples(dev_hb_i, dev_hb_j, dev_hb_k, m_gpu_params->bonds)
                : m_gfnff->rebuildBondHBData(m_gfnff->getLastHBonds(), m_gpu_params->bonds);
            const auto t_hb_rb1 = std::chrono::high_resolution_clock::now();
            m_last_gpu_prep_timing.hb_rebuild = std::chrono::duration<double, std::milli>(t_hb_rb1 - t_hb_rb0).count();
            hb_lap("rebuildBondHBData");

            // Update HB alpha (H,B) pair list on GPU
            m_gpu_workspace->updateHBAlphaPairs(hb_update.bond_hb_data, m_atom_types);
            hb_lap("updateHBAlphaPairs");

            // Update per-bond nr_hb and hb_H_atom metadata on GPU
            m_gpu_workspace->updateBondHBMetadata(hb_update.bond_nr_hb, hb_update.bond_hb_H_atom);
            m_last_gpu_prep_timing.hb_upload += std::chrono::duration<double, std::milli>(
                std::chrono::high_resolution_clock::now() - t_hb_rb1).count();
            hb_lap("updateBondHBMetadata");

            // Update leaked params' bond_hb_data for HB CN computation (Step 2b)
            m_gpu_params->bond_hb_data = std::move(hb_update.bond_hb_data);

            if (CurcumaLogger::get_verbosity() >= 3) {
                CurcumaLogger::info(fmt::format(
                    "  [DEBUG] HB re-detection: updated bond_hb_data ({} entries), "
                    "hb_alpha ({} pairs), bond nr_hb for {} bonds",
                    static_cast<int>(m_gpu_params->bond_hb_data.size()),
                    [&]() { int n = 0; for (const auto& e : m_gpu_params->bond_hb_data) n += static_cast<int>(e.B_atoms.size()); return n; }(),
                    static_cast<int>(hb_update.bond_nr_hb.size())));
            }
        }

        // Phase 8: HB/XB SoA n-values changed → captured graph is stale
        m_gpu_workspace->invalidateGraph();
    }
    auto t_hbxb_end = std::chrono::high_resolution_clock::now();
    gap_t = t_hbxb_end;

    // --- Step 2b: Compute per-bond HB coordination numbers (after the HB/XB refresh, see Step 2c) ---
    // Claude Generated (Apr 2026): HB CN computed entirely on GPU via two-pass kernel.
    // Replaces CPU loop over bond_hb_data (O(n_hb_pairs) erf() evaluations).
    auto t_hb_cn_start = std::chrono::high_resolution_clock::now();
    if (m_gpu_params && !m_gpu_params->bond_hb_data.empty()) {
        m_gpu_workspace->computeBondHBCN();
    }
    auto t_hb_cn_end = std::chrono::high_resolution_clock::now();

    // --- Step 2d: Periodic non-bonded repulsion pair-list refresh ---
    // Claude Generated (Sep 2026): the repulsion pair list is otherwise built ONCE from a
    // hard 20 Bohr cutoff at setMolecule() time and never revisited (identical bug on
    // CPU and GPU, since both go through GFNFF::InitialiseMolecule() -> initGPUWorkspace()
    // once). See GFNFF::updateNonbondedRepulsionIfNeeded() for the full rationale.
    const auto t_rep_start = std::chrono::high_resolution_clock::now();
    m_gfnff->updateNonbondedRepulsionIfNeeded(nullptr);
    m_last_gpu_prep_timing.rep_upload = 0.0;
    gap_lap("repulsion_host_build");
    if constexpr (gfnffBackendRepulsionBuild<Backend>::value) {
        if (m_rep_pairs_on_device && m_gfnff->consumeNonbondedRepulsionUpdate()) {
            // The skin rule fired on the host; the list is rebuilt from the device coordinates. The
            // tables depend on the topology only and are cheap to collect, so no cache to invalidate.
            typename GFNFF::RepulsionDeviceInputs rep_in;
            if (m_gfnff->repulsionDeviceInputs(rep_in)) {
                m_gpu_workspace->generateNonbondedRepulsionOnGPU(rep_in);   // device coordinates set at the start of the call
                m_gpu_workspace->invalidateGraph();
            } else {
                m_has_error = true;
                m_error_message = "GFN-FF GPU: repulsion tables unavailable after the device build was enabled";
                CurcumaLogger::error(m_error_message);
                return 0.0;
            }
        }
    }
    if (m_gfnff->consumeNonbondedRepulsionUpdate()) {
        const auto t_rep_up = std::chrono::high_resolution_clock::now();
        m_gpu_workspace->updateRepulsion(m_gfnff->getLastBondedRepulsions(),
                                          m_gfnff->getLastNonbondedRepulsions());
        m_last_gpu_prep_timing.rep_upload = std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_rep_up).count();
        m_last_gpu_prep_timing.rep_pairs = static_cast<double>(m_gfnff->getLastNonbondedRepulsions().size());
        // Repulsion SoA n-values changed → captured graph is stale (same reasoning as HB/XB).
        m_gpu_workspace->invalidateGraph();
    }
    gap_lap("repulsion_upload");

    // --- Step 2e: D4 dispersion pair-list skin check + explicit Coulomb list refresh ---
    // Claude Generated (Sep 2026): same one-shot-list bug as the repulsion list above; see
    // GFNFF::updateDispersionPairsIfNeeded() / updateCoulombPairsIfNeeded(). Must precede
    // prepareAndLaunchChargeIndependent() and computeGaussianWeightsOnGPU(), which read the
    // dispersion SoA (k_dc6dcn_per_pair, k_dispersion). Both lists change their SoA n ->
    // the captured CUDA graph is stale and must be invalidated, exactly like HB/XB/repulsion.
    const auto t_disp_start = std::chrono::high_resolution_clock::now();
    m_last_gpu_prep_timing.rep_update = std::chrono::duration<double, std::milli>(t_disp_start - t_rep_start).count();
    gap_lap("before_dispersion_update");
    m_gfnff->updateDispersionPairsIfNeeded(nullptr);
    gap_lap("dispersion_host_generator");
    if (m_gfnff->consumeDispersionPairsUpdate()) {
        if (m_disp_pairs_on_device) {
            buildDispersionPairsOnDevice();   // host generator refreshed CN + weights; device builds pairs
            gap_lap("dispersion_device_build");
        } else if (m_gfnff->getWorkspace()) {
            m_gpu_workspace->updateDispersion(m_gfnff->getWorkspace()->d4Dispersions());
        }
        m_gpu_workspace->invalidateGraph();
    }
    const auto t_coul_start = std::chrono::high_resolution_clock::now();
    m_last_gpu_prep_timing.disp_update = std::chrono::duration<double, std::milli>(t_coul_start - t_disp_start).count();
    gap_lap("dispersion_update");
    m_gfnff->updateCoulombPairsIfNeeded(nullptr);
    if (m_gfnff->consumeCoulombPairsUpdate() && m_gfnff->getWorkspace()) {
        m_gpu_workspace->updateCoulombPairs(m_gfnff->getWorkspace()->coulombPairs());
        m_gpu_workspace->invalidateGraph();
    }
    m_last_gpu_prep_timing.coul_update = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_coul_start).count();
    // A1 (Nov 2026): every host list decision of this step has seen the cell-change flag (HB/XB refresh, repulsion,
    // D4, Coulomb lists above); the CPU path clears it at the same point of GFNFF::Calculation.
    m_gfnff->acknowledgeListsRebuilt();

    // HB/XB pair list consistency: CPU vs GPU (verbosity >= 3)
    if (CurcumaLogger::get_verbosity() >= 3 && !hb_on_device) {
        const auto& hb_cpu = m_gfnff->getLastHBonds();
        const auto& hb_gpu = m_gpu_workspace->getLastHBonds();
        if (hb_cpu.size() != hb_gpu.size()) {
            CurcumaLogger::warn(fmt::format(
                "  HB pair count mismatch: CPU={} GPU={}",
                hb_cpu.size(), hb_gpu.size()));
        } else {
            CurcumaLogger::info(fmt::format("  HB pairs: {} (CPU==GPU)", hb_cpu.size()));
        }
        size_t n_compare = std::min(hb_cpu.size(), hb_gpu.size());
        for (size_t p = 0; p < n_compare && p < 20; ++p) {
            bool same = (hb_cpu[p].i == hb_gpu[p].i &&
                         hb_cpu[p].j == hb_gpu[p].j &&
                         hb_cpu[p].k == hb_gpu[p].k &&
                         hb_cpu[p].case_type == hb_gpu[p].case_type);
            if (!same) {
                CurcumaLogger::warn(fmt::format(
                    "  HB pair[{}] diff: CPU(A={} H={} B={} case={}) GPU(A={} H={} B={} case={})",
                    p, hb_cpu[p].i, hb_cpu[p].j, hb_cpu[p].k, hb_cpu[p].case_type,
                    hb_gpu[p].i, hb_gpu[p].j, hb_gpu[p].k, hb_gpu[p].case_type));
            }
        }

        const auto& xb_cpu = m_gfnff->getLastXBonds();
        const auto& xb_gpu = m_gpu_workspace->getLastXBonds();
        if (xb_cpu.size() != xb_gpu.size()) {
            CurcumaLogger::warn(fmt::format(
                "  XB pair count mismatch: CPU={} GPU={}",
                xb_cpu.size(), xb_gpu.size()));
        } else {
            CurcumaLogger::info(fmt::format("  XB pairs: {} (CPU==GPU)", xb_cpu.size()));
        }
    }

    gap_lap("coulomb_update_and_checks");
    auto t_prep_end = std::chrono::high_resolution_clock::now();

    // === OVERLAP: Launch charge-independent GPU kernels ===
    // These run asynchronously while CPU computes EEQ parameters below.
    // k_dispersion in gradient mode is not in Phase 1 (needs dc6dcn from
    // computeGaussianWeightsOnGPU, which runs AFTER Phase 1 on d_cn — current step); it starts
    // right after dc6dcn (K2) or in Phase 2 (gpu_dispersion_overlap false).
    // G-P1: d_cn_final → d_cn D2D copy is enqueued inside prepareAndLaunchChargeIndependent().
    //
    // Claude Generated (Sep 2026): energy-only calls need the C6 of THIS geometry too (line
    // searches, energy-only scans), as on the CPU (gfnff_method.cpp, dispersionC6Stale). In
    // energy mode k_dispersion is launched inside Phase 1 on stream A, so the refresh has to be
    // enqueued BEFORE it, from d_cn_final (current step, computeCN above); the event_upload
    // fence in Phase 1 orders stream A after it.
    if constexpr (Backend::has_fp32_tile_split) m_gpu_workspace->launchDispersionHelpersEarly(gradient);
    if (!gradient && !m_gpu_workspace->frozenCN()) {
        m_gpu_workspace->computeGaussianWeightsOnGPU(/*use_cn_final=*/true);
    }
    // M2 (Nov 17, 2026): the valence of the device E_over (per-corner constant; re-uploaded only when it changed)
    if constexpr (Backend::has_rev_hybrid) {
        if (m_rev_hybrid && m_rev_over_on_device) {
            m_gfnff->getWorkspace()->overCoordinationValence(m_rev_over_val);
            m_gpu_workspace->setOverCoordValence(m_rev_over_val);
        }
    }
    // Claude Generated (Nov 17, 2026, M4): the device hbcoop/hbq candidates follow the host H-bond list (refreshed by the
    // HB/XB step above); an unchanged list (same version) is not re-uploaded.
    if constexpr (Backend::has_rev_hybrid) {
        if (m_rev_hb_device) {
            FFWorkspace* ws = m_gfnff->getWorkspace();
            if (ws->hbListVersion() != m_revhb_version) {
                const auto t_up0 = std::chrono::high_resolution_clock::now();
                FFWorkspace::RevHBCandidates cand;
                ws->exportRevHBCandidates(cand);
                const auto t_up1 = std::chrono::high_resolution_clock::now();
                m_gpu_workspace->uploadRevHBCandidates(cand);
                m_revhb_version = ws->hbListVersion();
                static const bool up_log = curcuma::gfnff::devflag("dev_stepphase");
                if (up_log)   // diagnostics only (STEPPHASE), Nov 17, 2026
                    fmt::print(stderr, "REVHBUP n={} export={:.3f} upload={:.3f}\n", cand.A.size(),
                               std::chrono::duration<double, std::milli>(t_up1 - t_up0).count(),
                               std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_up1).count());
            }
        }
    }
    // Claude Generated (Dec 4, 2026, rev_gpu_react): the CPU react solve rebuilds chi (dxi from the geometry-perceived
    // hybridisation and the CN) and gam in every call from the slot inputs; the device kept the values of the slot
    // generation (measured: 5.8e-6 Eh Coulomb on urea/water 197 at 1500 K, one call after a device rebuild). Same
    // statements on the host at the device CN, uploaded when a value changed.
    if (m_rev_react) {
        m_gpu_workspace->finalizeCNForCPU(m_gpu_cn_final);
        std::vector<double> chi, gam;
        if (m_gfnff->reactSlotPhase2ChiGam(m_gpu_cn_final, chi, gam) && (chi != m_react_eeq_chi || gam != m_react_eeq_gam)) {
            m_react_eeq_chi = std::move(chi);
            m_react_eeq_gam = std::move(gam);
            GFNFF::EEQGPUParams p = deviceEEQTopologyParams(N);
            m_gpu_workspace->uploadEEQTopologyParams(p);
            m_eeq_has_ref_geom = false;
            ++m_react_eeq_uploads;
        }
    }
    m_gpu_workspace->prepareAndLaunchChargeIndependent(gradient);

    // K3 (Oct 2026, Claude Generated): mark the main-stream point where coords + rhs_atoms are
    // written, BEFORE dc6dcn is enqueued; the device ppcg waits on it instead of on everything.
    bool eeq_input_event = false;
    (void)eeq_input_event;   // unused on backends without stream overlap
    if constexpr (Backend::has_stream_overlap) {
        if (m_eeq_overlap) {
            m_gpu_workspace->recordEEQInputsReady();
            eeq_input_event = true;
        }
    }

    // Gaussian weights + dc6dcn: must run AFTER Phase 1 so d_cn holds the current step's
    // values (Phase 1 D2D-copies d_cn_final → d_cn on main stream before sA fences).
    // Using d_cn guarantees consistency with the gradient-mode dispersion kernel.
    // Static-Mode (WP-S1): skip when frozen_cn — gw/dgw/dc6dcn buffers retain previous values.
    if (gradient && !m_gpu_workspace->frozenCN()) {
        m_gpu_workspace->computeGaussianWeightsOnGPU(/*use_cn_final=*/false);
    }
    // K2 (Oct 2026, Claude Generated): k_dispersion reads no EEQ charge (zetac6 holds the Phase-1
    // topology charges), so it runs on the pairwise stream right after dc6dcn, parallel to the EEQ
    // solve, instead of in Phase 2 after it. Off: Phase 2 launches it as before.
    if constexpr (Backend::has_stream_overlap) {
        if (gradient && m_disp_overlap)
            m_gpu_workspace->launchDispersionGradientEarly();
    }
    auto t_launch_end = std::chrono::high_resolution_clock::now();

    // WP5-D (May 2026): In the normal GPU path (nfrag==1, not skip_phase2) no CPU
    // consumer of CN remains after WP5-B+C. finalizeCNForCPU + prepareCNAndEEQ are
    // kept only for fallback branches that still need CPU-side CN/EEQ.
    // WP6 (May 2026): nfrag > 1 with valid fragment topology also skips CPU path.
    // S2: the periodic hybrid always takes eeqCpuFragmentRoute() below (CN download + host solve there).
    if (!m_periodic_hybrid && (m_skip_phase2 || (m_eeq_nfrag != 1 && !m_eeq_gpu->isFragmentTopoValid()))) {
        m_gpu_workspace->finalizeCNForCPU(m_gpu_cn_final);
        m_gfnff->prepareCNAndEEQ(gradient, /*gpu_only=*/true, &m_gpu_cn_final, /*skip_eeq=*/true);
    }

    // Update GPU reference geometry ONLY when a full topology recalculation happened.
    // Must NOT update every step — that would make the displacement check always return 0
    // and prevent topology updates during MD (instability bug).
    if (m_gfnff->consumeFullTopologyUpdate()) {
        m_gpu_workspace->updateReferenceGeometry();
        // Phase 8: all SoAs rebuilt after topology change → captured graph is stale
        m_gpu_workspace->invalidateGraph();
        // Topology rebuild means large geometry change → reset EEQ reference geometry
        // so the next step always gets a fresh Cholesky factorization.
        m_eeq_has_ref_geom = false;

        // WP2: Topology-constant EEQ parameters changed — re-upload to GPU
        GFNFF::EEQGPUParams topo_params = deviceEEQTopologyParams(N);
        m_gpu_workspace->uploadEEQTopologyParams(topo_params);
        m_eeq_fraglist        = topo_params.fraglist;
        m_eeq_rhs_constraints = topo_params.rhs_constraints;
        m_eeq_nfrag           = topo_params.nfrag;

        // WP6: upload fragment topology for batched Cholesky (nfrag > 1); one fragment too (F-4)
        if (m_eeq_nfrag > 1 || (m_eeq_nfrag == 1 && (Backend::has_device_schur || Backend::has_device_ppcg))) {
            m_eeq_gpu->uploadFragmentTopology(m_eeq_nfrag, m_eeq_fraglist, N);
            // WP7-B: refresh min inter-fragment distance after topology rebuild.
            m_eeq_batched_check_pending = true;  // batched error estimate once per topology
        }
    }

    // WP5-B (May 2026): setCNDerivatives no-op — CNF lives on GPU as eeq_topo.d_cnf.
    // WP5-C (May 2026): D4 skip-check moved to GPU (k_check_dc6dcn_skip in computeCN).
    // WP5-D (May 2026): finalizeCNForCPU + prepareCNAndEEQ removed from normal path.
    // All CN consumers are now GPU-side; no CPU round-trip needed.

    // Claude Generated (April 2026): EEQ charge selection, in priority order (updated Sep 28, 2026;
    // the old list predated WP6/WP7 and the device Schur paths):
    //   1. frozen charges (static mode) or skip_phase2: no Phase-2 solve
    //   2. host EEQ: charges already current for this geometry, the ROCm many-fragment route,
    //      or nfrag > 1 before the fragment topology is on the device
    //   3. device EEQ: nfrag == 1 -> dense Schur-Cholesky (WP5-A; always dense, see
    //      docs/MULTI_GPU_GAPS.md F-4); nfrag > 1 -> WP7-E projected PCG / WP7-A / WP7-B / WP7-C
    //   4. a rejected or failed device solve keeps the last accepted charges (reported as a
    //      GPU fallback, src/core/gpu_fallback.h)
    Vector charges(N);
    // Deliverable 3 (Jun 2026) / Oct 2026, ROCm only (threshold 0 on CUDA): exact CPU EEQ
    // (prepareCNAndEEQ with the configured solver; auto = projected PCG for many fragments) for
    // high fragment counts where the device has no usable solve. The normal device path leaves CN
    // GPU-resident (WP5-D), so m_gpu_cn_final is synced to the current geometry first.
    auto eeqCpuFragmentRoute = [&]() {
        const auto tr0 = std::chrono::high_resolution_clock::now();
        m_gpu_workspace->finalizeCNForCPU(m_gpu_cn_final);
        m_eeq_route_cn_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - tr0).count();
        m_gfnff->prepareCNAndEEQ(gradient, /*gpu_only=*/true, &m_gpu_cn_final, /*skip_eeq=*/false, &m_eeq_route_timing);
        charges = m_gfnff->getLastCharges();
        m_gpu_workspace->setEEQCharges(charges);
    };
    // Claude Generated (Oct 2026): a ROCm many-fragment system whose solver resolves to ppcg takes
    // the device projected PCG (WP7-E) instead of the CPU route, unless the threshold was given
    // explicitly (m_eeq_cpu_route_forced). Same resolution rule as the dispatch below.
    const bool many_frag_cpu_route = m_eeq_cpu_fragment_threshold > 0
        && m_eeq_nfrag >= m_eeq_cpu_fragment_threshold;
    bool many_frag_device_ppcg = false;
    if constexpr (Backend::has_device_ppcg) {
        many_frag_device_ppcg = many_frag_cpu_route && !m_eeq_cpu_route_forced
            && m_gpu_workspace->isEEQTopoValid() && m_eeq_gpu->isFragmentTopoValid()
            && EEQSolver::resolveMethod(m_eeq_strategy, N, m_eeq_nfrag, m_eeq_ppcg_min_atoms,
                                        m_eeq_ppcg_min_nfrag) == EEQSolveMethod::ProjectedPCG;
    }
    bool cpu_route_after_device = false;   ///< device ppcg failed on a many-fragment ROCm system
    if (m_gpu_workspace->frozenCharges()) {
        // Static-Mode (WP-S1): GPU d_charges retain previous-step values, no upload needed.
        // CPU-side charges fetched for any consumer that still needs them.
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("EEQ GPU Phase 2: frozen charges (static_charges mode) - skipping solve+upload");
        }
        charges = m_gfnff->getLastCharges();
    } else if (m_skip_phase2) {
        if (CurcumaLogger::get_verbosity() >= 1) {
            CurcumaLogger::warn("GPU path: skip_phase2=true - bypassing GPU EEQ, using CPU Phase 1 topology charges");
        }
        m_gfnff->prepareCNAndEEQ(gradient, /*gpu_only=*/true, &m_gpu_cn_final, /*skip_eeq=*/false);
        charges = m_gfnff->getLastCharges();
    } else if (m_host_eeq_route) {
        // Claude Generated (Nov 29, 2026, GPU parity): coulomb_14_oo_scale / rev_frag_soft_charge change the Phase-2
        // functional; the host solver (prepareCNAndEEQ at the device CN) carries the scaled pairs and the soft
        // Laplacian and decides itself whether the set-up charges are still current (soft: re-solve with a contact),
        // exactly as GFNFF::calculationSingle() does. Placed before the "charges current" shortcut on purpose.
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info("EEQ GPU Phase 2: host EEQ route (coulomb_14_oo_scale / rev_frag_soft_charge) with the device CN");
        eeqCpuFragmentRoute();
    } else if (!eeqReuseDisabledForTest() && m_gfnff->areEEQChargesCurrent(m_gfnff->getGeometryBohr())) {
        // G3 (Dec 2026): -gfnff.dev_eeq_no_reuse=1 (measurement hook) skips this reuse, so a single point
        // solves the device EEQ (accuracy and FD checks of -gfnff.cuda_eeq_fp32); unset = unchanged.
        // Step A (Claude Generated, May 2026): Geometry unchanged since last EEQ solve.
        // Reuse the CPU charges (which the topology-stage CPU EEQ already computed,
        // including LU fallback for indefinite matrices) instead of running a fresh
        // GPU Cholesky. Mirrors the CPU "Skipping redundant Phase-2 EEQ" branch in
        // prepareCNAndEEQ (gfnff_method.cpp:761-765) and avoids the indefinite-matrix
        // divergence on systems like polymer.xyz where dpotrf cannot factor A.
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(
                "EEQ GPU Phase 2: reusing cached CPU charges (geometry unchanged)");
        }
        charges = m_gfnff->getLastCharges();
        m_gpu_workspace->setEEQCharges(charges);
    } else if (m_periodic_hybrid) {
        // Claude Generated (Nov 2026, S2): periodic cell with coulomb_ewald on CUDA. The device EEQ is non-periodic
        // (dense Gaussian matrix at plain distances), so the charges come from the host periodic solve
        // (EEQSolver::calculateFinalChargesPeriodic through prepareCNAndEEQ: Ewald matrix, block-preconditioned pcg,
        // aspc warm start, eeq_ewald_tol) with the CN of the device, exactly the CPU path; uploaded like the
        // many-fragment CPU route. The same charges feed the host Ewald pair term below.
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(m_ewald_device ? "EEQ GPU Phase 2: periodic hybrid - host pcg with the device Ewald operator and the device CN"
                                               : "EEQ GPU Phase 2: periodic hybrid - host periodic EEQ (Ewald matrix) with the device CN");
        m_gfnff->setEwaldDeviceOps(m_ewald_device.get());   // A2/S3: also after a workspace rebuild
        eeqCpuFragmentRoute();
    } else if (many_frag_cpu_route && !many_frag_device_ppcg) {
        // Deliverable 3 (Jun 2026), ROCm only (threshold 0 on CUDA): high fragment count
        // (solvent box) and the solver does not resolve to ppcg (or the threshold was given
        // explicitly). The device EEQ would be a dense N x N Cholesky plus a host Schur step over
        // nfrag+1 columns, intractable here; the device PCG/batched/general-Schur variants are not
        // ported on ROCm. Route to the CPU EEQ, which keeps the charges identical to the CPU path.
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format(
                "EEQ GPU Phase 2: nfrag={} >= {} - routing to the exact CPU EEQ (device dense Cholesky avoided)",
                m_eeq_nfrag, m_eeq_cpu_fragment_threshold));
        }
        eeqCpuFragmentRoute();
    } else {
        // === GPU EEQ: Build Coulomb matrix + Cholesky solve on GPU ===
        // WP2: use topology-constant alpha/gam/chi/cnf already on GPU;
        // rhs_atoms built by k_build_eeq_rhs (launched in prepareAndLaunchChargeIndependent).
        // fraglist and nfrag are cached from last topology build (m_eeq_fraglist/m_eeq_nfrag).
        const bool use_device_rhs = m_gpu_workspace->isEEQTopoValid();

        // Guard: z1, Z2 and charges buffers must be large enough
        if (static_cast<int>(m_eeq_z1.size()) < N)
            m_eeq_z1.resize(N, 0.0);
        // Dec 2026: m_eeq_Z2 is grown at its users (ensure_Z2), not on every step
        auto ensure_Z2 = [&]() -> double* {
            const size_t need = static_cast<size_t>(N) * m_eeq_nfrag;
            if (m_eeq_Z2.size() < need) m_eeq_Z2.resize(need, 0.0);
            return m_eeq_Z2.data();
        };
        if (static_cast<int>(m_eeq_charges_gpu.size()) < N)
            m_eeq_charges_gpu.resize(N, 0.0);

        // GPU EEQ paths:
        //   nfrag == 1: WP5-A single-fragment Cholesky (always applicable)
        //   nfrag >  1: WP6 batched per-fragment Cholesky (applicable once topo uploaded)
        const bool gpu_eeq_applicable = (m_eeq_nfrag == 1)
            || (m_eeq_nfrag > 1 && m_eeq_gpu->isFragmentTopoValid());

        bool used_gpu_eeq = false;
        bool gpu_charges_accepted = true; // cleared if downloaded charges are NaN/|q|>50
        const double rhs_c0 = m_eeq_rhs_constraints.empty() ? 0.0 : m_eeq_rhs_constraints[0];

        // EEQ distance cutoff (matches CPU EEQSolver behaviour at eeq_solver.cpp:2641-2643).
        // CPU truncates Coulomb-matrix off-diagonals at 30 Bohr only when natoms > 200.
        // Below that threshold both paths must use 0.0 to keep small-molecule results
        // bit-identical to the previous behaviour.
        const double eeq_cutoff_sq = (N > GFNFFCutoffs::kEEQCutoffMinAtoms && m_eeq_distance_cutoff > 0.0)
                                       ? m_eeq_distance_cutoff * m_eeq_distance_cutoff
                                       : 0.0;

        // nfrag > 1: which solver. Default (cholesky) -> WP7-E above the CPU's ppcg thresholds,
        // WP7-A below them. "batched" -> WP7-B. "pcg" -> WP7-C (explicit only). "ppcg" -> WP7-E.
        // Claude Generated (Sep 2026): resolved ONCE here for both the verbosity-2 path report
        // and the dispatch below - they were two copies, and the report missed the new default.
        //
        // The default does what the CPU EEQSolver does with it: its SchurCholesky dispatch
        // switches to projected PCG for a large many-fragment system (eeq_solver.cpp
        // ppcg_auto: nfrag >= eeq_ppcg_min_nfrag && N >= eeq_ppcg_min_atoms). The GPU used to
        // keep the exact dense WP7-A there: a different algorithm than the CPU and 17x slower
        // on polymer_2x (1325 vs 79 ms per solve). The algorithm difference is NOT what makes
        // CPU and GPU MD trajectories part: on polymer_2x (2 ps, CSVR) two CPU runs with
        // identical settings separate by 1e-5 A at ~730 fs, CPU vs GPU WP7-A at ~700 fs, CPU vs
        // GPU WP7-E at ~710 fs - chaotic growth of rounding differences either way.
        // -eeq_solver.eeq_ppcg_min_nfrag 0 forces the exact solve, on both sides.
        // Oct 2026: the SAME rule as the CPU (EEQSolver::resolveMethod): an explicit method runs as
        // requested, auto picks projected PCG / Cholesky by eeq_ppcg_min_atoms / eeq_ppcg_min_nfrag.
        // The GPU used to carry its own copy of this logic, including an Auto branch of its own.
        const EEQSolveMethod resolved_method = EEQSolver::resolveMethod(
            m_eeq_strategy, N, m_eeq_nfrag, m_eeq_ppcg_min_atoms, m_eeq_ppcg_min_nfrag);
        const EEQSolveMethod many_frag_method = resolved_method;

        // One fragment: projected PCG (WP7-E) when it is the resolved method; WP5-A stays the fallback.
        // It is also what lets the multi-GPU split (gpu_split_devices) reach single-fragment molecules.
        const bool single_frag_ppcg = Backend::has_device_ppcg && m_eeq_nfrag == 1
            && resolved_method == EEQSolveMethod::ProjectedPCG
            && m_eeq_gpu->isFragmentTopoValid();
        const bool single_frag_pcg = Backend::has_device_schur && m_eeq_nfrag == 1
            && resolved_method == EEQSolveMethod::PCG
            && m_eeq_gpu->isFragmentTopoValid();

        // Claude Generated (Dec 2026): the device projected PCG with the local-inverse preconditioner is the
        // method of the EEQ preprint (Huebler 2026); the CPU route cites it in EEQSolver.
        if (gpu_eeq_applicable && resolved_method == EEQSolveMethod::ProjectedPCG)
            CitationRegistry::cite("eeq_ppcg", "gfnff");
        if (CurcumaLogger::get_verbosity() >= 1) {
            const char* path = "CPU-fallback";
            if (gpu_eeq_applicable) {
                if (resolved_method == EEQSolveMethod::Sytrf) {
                    // Claude Generated (Nov 2026): same path name on both backends apart from where sytrs runs.
                    path = Backend::has_device_schur ? "augmented sytrf/sytrs (upper)"
                                                     : "augmented sytrf (upper), host dsytrs, reference path";
                } else if constexpr (!Backend::has_device_schur) {
                    // ROCm: no device pcg/batched/Schur/lu/ldlt (EEQSolver::gpuSupports allows auto, cholesky,
                    // ppcg and sytrf). Oct 2026: projected PCG with the diagonal Jacobi or the host-built local
                    // inverse (eeq_ppcg_precond); every other solve is the dense device Cholesky of WP2
                    // plus the host Schur step.
                    if (resolved_method == EEQSolveMethod::ProjectedPCG && m_eeq_gpu->isFragmentTopoValid()) {
                        if (m_eeq_localinv && localInverseDeviceBuildSelected(N))
                            path = m_eeq_nfrag == 1 ? "WP7-E projected PCG, one fragment, precond=localinv gpu build=device"
                                                    : "WP7-E projected PCG, precond=localinv gpu build=device";
                        else if (m_eeq_localinv && m_eeq_nfrag <= kLocalInvMaxNfrag)
                            path = m_eeq_nfrag == 1 ? "WP7-E projected PCG, one fragment, precond=localinv gpu build=host"
                                                    : "WP7-E projected PCG, precond=localinv gpu build=host";
                        else
                            path = m_eeq_nfrag == 1 ? "WP7-E projected PCG, one fragment, diagonal Jacobi"
                                                    : "WP7-E projected PCG, diagonal Jacobi";
                    } else
                        path = "WP2 dense Cholesky + CPU Schur";
                } else if (resolved_method == EEQSolveMethod::LU) {
                    path = "augmented LU (getrf)";
                } else if (resolved_method == EEQSolveMethod::LDLT) {
                    path = "LDL^T (sytrf) + Schur";
                } else if (m_eeq_nfrag == 1) {
                    path = single_frag_ppcg ? "WP7-E projected PCG, one fragment"
                         : single_frag_pcg  ? "WP7-C PCG, one fragment"
                         : resolved_method == EEQSolveMethod::Batched ? "WP5-A Cholesky (batched is exact for one fragment)"
                                            : "WP5-A Cholesky";
                } else {
                    if      (resolved_method == EEQSolveMethod::Batched)      path = "WP7-B batched";
                    else if (resolved_method == EEQSolveMethod::ProjectedPCG) path = "WP7-E projected PCG";
                    else if (resolved_method == EEQSolveMethod::PCG)          path = "WP7-C PCG";
                    else                                                       path = "WP7-A Cholesky";
                }
            }
            // Once per run (and again if the path changes), not every MD/opt step.
            // On ROCm only ppcg, sytrf and the dense Cholesky run on the device; anything else is shown as cholesky.
            const EEQSolveMethod shown_method = (Backend::has_device_schur
                                                 || resolved_method == EEQSolveMethod::ProjectedPCG
                                                 || resolved_method == EEQSolveMethod::Sytrf)
                ? resolved_method : EEQSolveMethod::SchurCholesky;
            const std::string line = fmt::format("EEQ solver (final charges): {}{} [GPU {}, {}], N={}, nfrag={}",
                EEQSolver::methodName(shown_method),
                m_eeq_strategy == EEQSolveMethod::Auto ? " (auto)" : "",
                Backend::name, path, N, m_eeq_nfrag);
            EEQSolver::reportSolverLine(line);
        }

        // K3 (Oct 2026): one-shot input event for this step's device solve (cleared below).
        if constexpr (Backend::has_stream_overlap) {
            m_eeq_gpu->setInputReadyEvent(eeq_input_event ? m_gpu_workspace->eeqInputsReadyEvent() : nullptr);
            // The CG is the critical path; dc6dcn/dispersion on default-priority streams fill its gaps.
            if (!m_eeq_priority_set && (m_eeq_overlap || m_disp_overlap)) {
                m_eeq_priority_set = true;
                if (!m_eeq_gpu->setStreamPriorityHigh(true) && CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info("EEQ GPU: high stream priority not available, default priority kept");
            }
        }
        if (gpu_eeq_applicable) {
            // RMSD-based EEQ lazy refactorization:
            // Compute per-atom RMSD (Bohr) from geometry at last full Cholesky build.
            // If RMSD < threshold: reuse cached L (dpotrs only, saves ~12 ms/step).
            // If RMSD >= threshold or threshold==0: full refactorization.
            const GeoGradMatrix& cur_geom = m_gfnff->getGeometryBohr();
            bool force_refactor = true;
            if (m_eeq_rmsd_threshold > 0.0 && m_eeq_has_ref_geom
                    && m_eeq_ref_geom.rows() == cur_geom.rows()) {
                double rmsd_sq = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = cur_geom(i,0) - m_eeq_ref_geom(i,0);
                    double dy = cur_geom(i,1) - m_eeq_ref_geom(i,1);
                    double dz = cur_geom(i,2) - m_eeq_ref_geom(i,2);
                    rmsd_sq += dx*dx + dy*dy + dz*dz;
                }
                force_refactor = (std::sqrt(rmsd_sq / N) >= m_eeq_rmsd_threshold);
            }

            bool eeq_ok = false;
            bool used_gpu_schur = false;

            if (use_device_rhs) {
                // Claude Generated (Nov 2026): solve_method sytrf -> the reference solve (dsytrf + dsytrs,
                // uplo upper) of the augmented (N+nfrag) system, any nfrag, CUDA and ROCm. ROCm factorises on
                // the device and solves on the host with EEQSolver::hostSytrsUpper (rocSOLVER has no sytrs).
                // On failure: a counted GPU fallback and the dense Cholesky path below for this step.
                if (resolved_method == EEQSolveMethod::Sytrf && m_eeq_gpu->isFragmentTopoValid()) {
                    eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndAugmentedSytrf(
                        N, m_eeq_nfrag,
                        m_gpu_workspace->getDeviceXPtr(),
                        m_gpu_workspace->getDeviceYPtr(),
                        m_gpu_workspace->getDeviceZPtr(),
                        m_gpu_workspace->getDeviceAlphaPtr(),
                        m_gpu_workspace->getDeviceGamPtr(),
                        m_gpu_workspace->getDeviceRHSPtr(),
                        m_eeq_rhs_constraints,
                        eeq_cutoff_sq,
                        &EEQSolver::hostSytrsUpper);
                    if (eeq_ok) {
                        used_gpu_schur = true;
                    } else {
                        CurcumaLogger::warn("EEQ GPU: augmented sytrf failed, using the dense Cholesky path for this step");
                        curcuma::reportGpuFallback("GFN-FF EEQ: sytrf failed, dense Cholesky step");
                    }
                }
                // Claude Generated (Oct 2026): solve_method lu -> dense LU of the augmented
                // (N+nfrag) system on the device, any nfrag (same semantics as the CPU lu).
                // Only the CUDA backend has it (EEQSolver::gpuSupports rejects lu elsewhere);
                // the discarded branch is not instantiated for the ROCm solver type.
                if constexpr (Backend::has_device_schur) {
                    if (resolved_method == EEQSolveMethod::LU && m_eeq_gpu->isFragmentTopoValid()) {
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUAugmentedLU(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_rhs_constraints,
                            eeq_cutoff_sq);
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else {
                            CurcumaLogger::warn("EEQ GPU: augmented LU failed, using the dense Cholesky path for this step");
                            curcuma::reportGpuFallback("GFN-FF EEQ: lu failed, dense Cholesky step");
                        }
                    }
                    // Oct 2026: solve_method ldlt -> Bunch-Kaufman LDL^T of A_nn + Schur (CUDA only).
                    if (resolved_method == EEQSolveMethod::LDLT && m_eeq_gpu->isFragmentTopoValid()) {
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUSchurLDLT(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_rhs_constraints,
                            eeq_cutoff_sq);
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else {
                            CurcumaLogger::warn("EEQ GPU: LDL^T failed, using the dense Cholesky path for this step");
                            curcuma::reportGpuFallback("GFN-FF EEQ: ldlt failed, dense Cholesky step");
                        }
                    }
                }
                if (eeq_ok) {
                    // lu solved above
                } else if (m_eeq_nfrag == 1) {
                  if (single_frag_ppcg) {
                    // F-4 (Sep 2026): one fragment, projected PCG as on the CPU; WP5-A on failure.
                    prepareLocalInverseGPU(N, eeq_cutoff_sq);
                    eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUProjectedPCG(
                        N, 1,
                        m_gpu_workspace->getDeviceXPtr(),
                        m_gpu_workspace->getDeviceYPtr(),
                        m_gpu_workspace->getDeviceZPtr(),
                        m_gpu_workspace->getDeviceAlphaPtr(),
                        m_gpu_workspace->getDeviceGamPtr(),
                        m_gpu_workspace->getDeviceRHSPtr(),
                        m_eeq_fraglist,
                        m_eeq_rhs_constraints,
                        m_eeq_ppcg_max_iter,
                        m_eeq_ppcg_tolerance,
                        eeq_cutoff_sq,
                        force_refactor);
                    finishLocalInverseGPU();
                    if (eeq_ok) used_gpu_schur = true;
                    else {
                        CurcumaLogger::warn("EEQ GPU: projected PCG (one fragment) stalled, using WP5-A");
                        curcuma::reportGpuFallback("GFN-FF EEQ: projected PCG stalled, dense Cholesky step");
                    }
                  }
                  if (!eeq_ok && single_frag_pcg) {
                    // Explicit pcg on one fragment: WP7-C with nfrag = 1 (diagonal Jacobi).
                    eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUPCG(
                        N, 1,
                        m_gpu_workspace->getDeviceXPtr(),
                        m_gpu_workspace->getDeviceYPtr(),
                        m_gpu_workspace->getDeviceZPtr(),
                        m_gpu_workspace->getDeviceAlphaPtr(),
                        m_gpu_workspace->getDeviceGamPtr(),
                        m_gpu_workspace->getDeviceRHSPtr(),
                        m_eeq_fraglist,
                        m_eeq_rhs_constraints,
                        m_eeq_pcg_max_iter,
                        m_eeq_pcg_tolerance,
                        eeq_cutoff_sq,
                        force_refactor,
                        m_eeq_block_jacobi_max_frag_atoms,
                        m_eeq_block_jacobi_max_nfrag);
                    if (eeq_ok) used_gpu_schur = true;
                    else {
                        CurcumaLogger::warn("EEQ GPU: PCG (one fragment) stalled, using WP5-A");
                        curcuma::reportGpuFallback("GFN-FF EEQ: PCG stalled, dense Cholesky step");
                    }
                  }
                  if (!eeq_ok) {
                    // WP5-A: single-fragment GPU Schur (fast path).
                    eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUSchur(
                        N, 1,
                        m_gpu_workspace->getDeviceXPtr(),
                        m_gpu_workspace->getDeviceYPtr(),
                        m_gpu_workspace->getDeviceZPtr(),
                        m_gpu_workspace->getDeviceAlphaPtr(),
                        m_gpu_workspace->getDeviceGamPtr(),
                        m_gpu_workspace->getDeviceRHSPtr(),
                        m_eeq_fraglist,
                        rhs_c0,
                        eeq_cutoff_sq,
                        force_refactor);
                    if (eeq_ok) {
                        used_gpu_schur = true;
                    } else {
                        if constexpr (Backend::has_device_schur) {
                            CurcumaLogger::warn("EEQ GPU: WP5-A failed, falling back to WP2 + CPU Schur");
                            curcuma::reportGpuFallback("GFN-FF EEQ: device Schur failed, host Schur step");
                        } else if (CurcumaLogger::get_verbosity() >= 3) {
                            CurcumaLogger::info("EEQ ROCm: device GPU-Schur (nfrag=1) not ported; using WP2 GPU solve + CPU Schur");
                        }
                        // Cholesky failed (not SPD): fall back to WP2 + CPU Schur
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHS(
                            N, 1,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_gpu_workspace->getDeviceRHSConstraintsPtr(),
                            m_eeq_fraglist,
                            m_eeq_z1.data(),
                            ensure_Z2(),
                            eeq_cutoff_sq,
                            force_refactor);
                    }
                  }
                } else {
                    // nfrag > 1: strategy resolved above (many_frag_method). All fall back to
                    // WP2 + CPU-Schur on failure.
                    const EEQSolveMethod resolved = many_frag_method;

                    if (resolved == EEQSolveMethod::ProjectedPCG && m_eeq_gpu->isFragmentTopoValid()) {
                        // WP7-E: single projected-PCG solve (no nfrag+1 loop, no block-Jacobi).
                        prepareLocalInverseGPU(N, eeq_cutoff_sq);
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUProjectedPCG(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_fraglist,
                            m_eeq_rhs_constraints,
                            m_eeq_ppcg_max_iter,
                            m_eeq_ppcg_tolerance,
                            eeq_cutoff_sq,
                            force_refactor);
                        finishLocalInverseGPU();
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else if (many_frag_device_ppcg) {
                            // ROCm many-fragment system (Claude Generated, Oct 2026): no dense fallback
                            // (nfrag+1 right-hand sides plus a host Schur step), the exact CPU EEQ instead.
                            cpu_route_after_device = true;
                            CurcumaLogger::warn("EEQ GPU: WP7-E projected PCG stalled, using the CPU EEQ for this step");
                            curcuma::reportGpuFallback("GFN-FF EEQ: projected PCG stalled, CPU EEQ step");
                        } else {
                            CurcumaLogger::warn("EEQ GPU: WP7-E projected PCG stalled, falling through to WP7-A");
                            curcuma::reportGpuFallback("GFN-FF EEQ: projected PCG stalled, dense Cholesky step");
                        }
                        // On stall: silently fall through to WP7-A cholesky below.
                    }
                    if (!eeq_ok && resolved == EEQSolveMethod::PCG && m_eeq_gpu->isFragmentTopoValid()) {
                        // WP7-C: iterative PCG with warm-start (explicit solve_method=pcg only —
                        // Auto prefers WP7-E above; see PARAM gpu_block_jacobi_max_nfrag doc).
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUPCG(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_fraglist,
                            m_eeq_rhs_constraints,
                            m_eeq_pcg_max_iter,
                            m_eeq_pcg_tolerance,
                            eeq_cutoff_sq,
                            force_refactor,
                            m_eeq_block_jacobi_max_frag_atoms,
                            m_eeq_block_jacobi_max_nfrag);
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else {
                            CurcumaLogger::warn("EEQ GPU: WP7-C PCG stalled, falling through to WP7-A");
                            curcuma::reportGpuFallback("GFN-FF EEQ: PCG stalled, dense Cholesky step");
                        }
                        // On stall: silently fall through to WP7-A cholesky below.
                    }
                    if (!eeq_ok && resolved == EEQSolveMethod::Batched
                            && m_eeq_gpu->isFragmentTopoValid()) {
                        // WP7-B: per-fragment Cholesky (drops cross-fragment Coulomb).
                        // Approximate; the error is estimated after the solve (energy criterion).
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUSchurBatched(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_rhs_constraints,
                            eeq_cutoff_sq,
                            force_refactor);
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else {
                            CurcumaLogger::warn("EEQ GPU: WP7-B batched failed, falling through to WP7-A");
                            curcuma::reportGpuFallback("GFN-FF EEQ: batched failed, dense Cholesky step");
                        }
                    }
                    // WP7-A: full N×N Cholesky + GPU Schur complement for nfrag > 1.
                    // Replaces D2H of z1+Z2 (~N·(1+nfrag) doubles) with D2H of
                    // Cz1+S (nfrag + nfrag² doubles) and a tiny CPU Gauss-elim.
                    // Cross-fragment Coulomb correctly retained (single N×N Cholesky).
                    if (!eeq_ok && !cpu_route_after_device && m_eeq_gpu->isFragmentTopoValid()) {
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHSAndGPUSchurGeneral(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            m_eeq_fraglist,
                            m_eeq_rhs_constraints,
                            eeq_cutoff_sq,
                            force_refactor);
                        if (eeq_ok) {
                            used_gpu_schur = true;
                        } else {
                            if constexpr (Backend::has_device_schur) {
                                CurcumaLogger::warn("EEQ GPU: WP7-A cholesky failed, falling back to WP2 + CPU Schur");
                                curcuma::reportGpuFallback("GFN-FF EEQ: device Schur failed, host Schur step");
                            } else if (CurcumaLogger::get_verbosity() >= 3) {
                                CurcumaLogger::info("EEQ ROCm: device GPU-Schur not ported; using WP2 GPU solve + CPU Schur");
                            }
                        }
                    }
                    if (!eeq_ok && !cpu_route_after_device) {
                        // Fallback: WP2 exact GPU solve + CPU Schur complement.
                        // Triggers when fragment topo invalid OR Cholesky failed in WP7-A.
                        if constexpr (Backend::has_device_schur) {
                            CurcumaLogger::warn("EEQ GPU: all GPU Schur paths failed, falling back to WP2 + CPU Schur");
                            curcuma::reportGpuFallback("GFN-FF EEQ: device Schur failed, host Schur step");
                        } else if (CurcumaLogger::get_verbosity() >= 3) {
                            CurcumaLogger::info("EEQ ROCm: GPU-Schur not ported; using WP2 GPU solve + CPU Schur complement");
                        }
                        eeq_ok = m_eeq_gpu->solveWithDeviceRHS(
                            N, m_eeq_nfrag,
                            m_gpu_workspace->getDeviceXPtr(),
                            m_gpu_workspace->getDeviceYPtr(),
                            m_gpu_workspace->getDeviceZPtr(),
                            m_gpu_workspace->getDeviceAlphaPtr(),
                            m_gpu_workspace->getDeviceGamPtr(),
                            m_gpu_workspace->getDeviceRHSPtr(),
                            nullptr,  // d_rhs_constraints not used by WP2
                            m_eeq_fraglist,
                            m_eeq_z1.data(),
                            ensure_Z2(),
                            eeq_cutoff_sq,
                            force_refactor);
                        // On further failure: fall through to CPU EEQ at line 622
                    }
                }
            } else {
                // Fallback: EEQ topo not yet uploaded to GPU (should not happen after init)
                CurcumaLogger::warn("EEQ GPU: device RHS topo not valid, falling back to CPU param upload");
                const Vector& cn = m_gfnff->getLastCN();
                GFNFF::EEQGPUParams eeq_params = m_gfnff->prepareEEQParametersForGPU(cn);
                eeq_ok = m_eeq_gpu->solve(
                    N, eeq_params.nfrag,
                    m_gpu_workspace->getDeviceXPtr(),
                    m_gpu_workspace->getDeviceYPtr(),
                    m_gpu_workspace->getDeviceZPtr(),
                    eeq_params.alpha_corrected.data(),
                    eeq_params.gam_corrected.data(),
                    eeq_params.fraglist,
                    eeq_params.rhs_atoms.data(),
                    eeq_params.rhs_constraints.data(),
                    m_eeq_z1.data(),
                    ensure_Z2(),
                    eeq_cutoff_sq,
                    force_refactor);
                // update cached topology data in case it changed
                m_eeq_fraglist        = eeq_params.fraglist;
                m_eeq_rhs_constraints = eeq_params.rhs_constraints;
                m_eeq_nfrag           = eeq_params.nfrag;
            }

            // F8 (Claude Generated, Dec 2026): a dense device solve that failed its FP64 residual check (ROCm,
            // -gfnff.rocm_eeq_dense_check; reported as a GPU fallback there) is replaced by the exact CPU EEQ.
            if (m_eeq_gpu->consumeDenseResidualRejection() && !eeq_ok)
                cpu_route_after_device = true;

            // On successful refactorization: cache reference geometry for next RMSD check.
            if (eeq_ok && force_refactor) {
                m_eeq_ref_geom = cur_geom;
                m_eeq_has_ref_geom = true;
            }

            if (eeq_ok) {
                if (used_gpu_schur) {
                    // Download for storeChargesFromGPU() — EEQ stream already synced.
                    if constexpr (gfnffBackendEEQChargeDownload<Backend>::value)
                        Backend::downloadEEQCharges(m_eeq_charges_gpu.data(),
                                                    m_eeq_gpu->getDeviceChargesPtr(), N);
                    else
                        Backend::downloadDoubles(m_eeq_charges_gpu.data(),
                                                 m_eeq_gpu->getDeviceChargesPtr(), N);
                    // Test hook (Claude Generated, Sep 2026): -gfnff.dev_eeq_gpu_force_reject=1
                    // rejects every GPU EEQ solution, so the fallback below can be exercised on
                    // a well-conditioned molecule. Read once; zero cost when unset.
                    static const bool force_reject = [] {
                        const char* e = curcuma::gfnff::devopt("dev_eeq_gpu_force_reject");
                        return e && *e && std::string(e) != "0";
                    }();
                    if (force_reject) gpu_charges_accepted = false;
                    // Validate — mirrors gfnff_method.cpp:864-880 CPU check.
                    // GPU Cholesky can return info=0 with NaN/huge charges on ill-conditioned systems.
                    for (int i = 0; i < N && gpu_charges_accepted; ++i)
                        if (std::isnan(m_eeq_charges_gpu[i]) || std::isinf(m_eeq_charges_gpu[i]))
                            gpu_charges_accepted = false;
                    if (gpu_charges_accepted) {
                        double max_q = 0.0, min_q = 1e300, mean_q = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double q = m_eeq_charges_gpu[i];
                            max_q = std::max(max_q, std::abs(q));
                            min_q = std::min(min_q, q);
                            mean_q += q;
                        }
                        mean_q /= N;
                        if (max_q > 50.0) gpu_charges_accepted = false;
                        CurcumaLogger::info(fmt::format(
                            "EEQ GPU charges stats: min={:.6f} max_abs={:.6f} mean={:.6f}",
                            min_q, max_q, mean_q));
                    }
                    if (gpu_charges_accepted) {
                        m_gfnff->storeChargesFromGPU(m_eeq_charges_gpu.data(), N);
                        // WP5-A: D2D copy into impl.d_charges — skips the H2D upload in
                        // Phase 2. Only AFTER validation (Claude Generated, Sep 2026): this copy
                        // used to precede the check, so a rejected solution stayed on the device
                        // and Coulomb ran on it while the log reported the Phase-1 fallback.
                        m_gpu_workspace->setEEQDeviceCharges(m_eeq_gpu->getDeviceChargesPtr());
                        if (resolved_method == EEQSolveMethod::Batched && m_eeq_nfrag > 1
                            && m_eeq_batched_check_pending && m_eeq_batched_max_error > 0.0
                            && CurcumaLogger::get_verbosity() >= 1) {   // diagnostic only, see the CPU path
                            m_eeq_batched_check_pending = false;
                            estimateBatchedErrorOnHost(N, eeq_cutoff_sq);
                        }
                    } else {
                        CurcumaLogger::warn("EEQ GPU: invalid charges (NaN/Inf or |q|>50), solution rejected");
                    }
                } else {
                    // CPU Schur complement: q = z1 - Z2 * λ
                    if (m_eeq_nfrag == 1) {
                        double S = 0.0, Cz1 = 0.0;
                        for (int i = 0; i < N; ++i) {
                            S   += m_eeq_Z2[i];
                            Cz1 += m_eeq_z1[i];
                        }
                        double lambda = (Cz1 - rhs_c0) / S;
                        for (int i = 0; i < N; ++i)
                            m_eeq_charges_gpu[i] = m_eeq_z1[i] - m_eeq_Z2[i] * lambda;
                    } else {
                        // Multi-fragment Schur: S·λ = C·z1 - qfrag, q = z1 - Z2·λ
                        // Uses pre-allocated m_schur_workspace to avoid any heap allocation
                        // after device init (the GPU workspace corrupts adjacent heap metadata).
                        const int nf = m_eeq_nfrag;
                        // Grow workspace only if nfrag increased (rare topology change)
                        if (nf * (nf + 2) > static_cast<int>(m_schur_workspace.size()))
                            m_schur_workspace.assign(nf * (nf + 2), 0.0);
                        double* Sw   = m_schur_workspace.data();           // [nf×nf] row-major
                        double* rhsw = m_schur_workspace.data() + nf * nf; // [nf]
                        double* lamw = rhsw + nf;                           // [nf]

                        // Build S(f,g) = Σ_{i∈frag_f} Z2[i + g*N]
                        for (int f = 0; f < nf; ++f) {
                            for (int g = 0; g < nf; ++g) {
                                double sum = 0.0;
                                for (int i = 0; i < N; ++i)
                                    if (m_eeq_fraglist[i] == f + 1)
                                        sum += m_eeq_Z2[i + g * N];
                                Sw[f * nf + g] = sum;
                            }
                        }
                        // Build rhs(f) = Σ_{i∈frag_f} z1[i] - qfrag[f]
                        for (int f = 0; f < nf; ++f) {
                            double sum = 0.0;
                            for (int i = 0; i < N; ++i)
                                if (m_eeq_fraglist[i] == f + 1)
                                    sum += m_eeq_z1[i];
                            double qfrag_f = (f < static_cast<int>(m_eeq_rhs_constraints.size()))
                                                 ? m_eeq_rhs_constraints[f] : 0.0;
                            rhsw[f] = sum - qfrag_f;
                        }
                        // Gaussian elimination with partial pivoting (in-place on Sw/rhsw)
                        for (int col = 0; col < nf; ++col) {
                            int pivot = col;
                            double maxv = std::abs(Sw[col * nf + col]);
                            for (int row = col + 1; row < nf; ++row) {
                                double v = std::abs(Sw[row * nf + col]);
                                if (v > maxv) { maxv = v; pivot = row; }
                            }
                            if (pivot != col) {
                                for (int k = 0; k < nf; ++k)
                                    std::swap(Sw[col * nf + k], Sw[pivot * nf + k]);
                                std::swap(rhsw[col], rhsw[pivot]);
                            }
                            double inv_d = (std::abs(Sw[col * nf + col]) > 1e-15)
                                               ? 1.0 / Sw[col * nf + col] : 0.0;
                            for (int row = col + 1; row < nf; ++row) {
                                double fac = Sw[row * nf + col] * inv_d;
                                for (int k = col + 1; k < nf; ++k)
                                    Sw[row * nf + k] -= fac * Sw[col * nf + k];
                                rhsw[row] -= fac * rhsw[col];
                                Sw[row * nf + col] = 0.0;
                            }
                        }
                        // Back substitution → lamw
                        for (int i = nf - 1; i >= 0; --i) {
                            lamw[i] = rhsw[i];
                            for (int j = i + 1; j < nf; ++j)
                                lamw[i] -= Sw[i * nf + j] * lamw[j];
                            double diag = Sw[i * nf + i];
                            lamw[i] = (std::abs(diag) > 1e-15) ? lamw[i] / diag : 0.0;
                        }
                        // Apply q[i] = z1[i] - Σ_f Z2[i+f*N] * λ[f]
                        for (int i = 0; i < N; ++i) {
                            double q = m_eeq_z1[i];
                            for (int f = 0; f < nf; ++f)
                                q -= m_eeq_Z2[i + f * N] * lamw[f];
                            m_eeq_charges_gpu[i] = q;
                        }
                    }
                    charges = Eigen::Map<const Vector>(m_eeq_charges_gpu.data(), N);
                    m_gfnff->storeChargesFromGPU(m_eeq_charges_gpu.data(), N);
                    m_gpu_workspace->setEEQCharges(charges);
                }
                if (CurcumaLogger::get_verbosity() >= 3) {
                    std::string frag_info;
                    for (int f = 0; f < m_eeq_nfrag; ++f) {
                        double qsum = 0.0;
                        for (int i = 0; i < N; ++i)
                            if (m_eeq_fraglist[i] == f + 1) qsum += m_eeq_charges_gpu[i];
                        frag_info += fmt::format(" frag{}={:+.4f}", f + 1, qsum);
                    }
                    CurcumaLogger::success(fmt::format("EEQ GPU done:{}", frag_info));
                }
                // Step B (May 2026): warn once when the indefinite-matrix LU
                // fallback kicks in. Mirrors the CPU dispatcher line
                // "EEQ PCG: ill-conditioned matrix ... using LU directly".
                if (m_eeq_gpu->isUsingLUFallback() && force_refactor
                        && CurcumaLogger::get_verbosity() >= 1) {
                    CurcumaLogger::warn(fmt::format(
                        "EEQ GPU: matrix indefinite (Cholesky info={}), using LU fallback",
                        m_eeq_gpu->getLastCholInfo()));
                }
                if (gpu_charges_accepted) used_gpu_eeq = true;
            } else if (cpu_route_after_device) {
                eeqCpuFragmentRoute();   // reported above (projected PCG stalled)
                used_gpu_eeq = true;     // charges are the exact CPU solution, not a fallback to old ones
            } else {
                CurcumaLogger::warn("GPU EEQ Cholesky failed (not SPD), falling back to CPU solver");
                curcuma::reportGpuFallback("GFN-FF EEQ: device Cholesky failed (not SPD)");
            }
        } else {
            // Fragment topo not yet uploaded (first MD step before topology build).
            // CPU fallback below will populate m_eeq_fraglist for next step.
        }
        // K3 (Oct 2026): the input event belongs to this step only.
        if constexpr (Backend::has_stream_overlap) {
            m_eeq_gpu->setInputReadyEvent(nullptr);
        }

        if (!used_gpu_eeq) {
            // Fallback: skip the EEQ solve and keep the charges of the last ACCEPTED solve
            // (getLastCharges() is not updated with skip_eeq). Same as the CPU path, which keeps
            // the previous m_charges on an invalid solution (gfnff_method.cpp, "keeping previous
            // m_charges"). CN derivatives needed for gradient are still computed by
            // prepareCNAndEEQ. Claude Generated (Sep 2026): the message used to say "Phase 1
            // topology charges", which is not what is used (measured on triose: the fallback
            // energy matches neither the Phase-1 nor the current Phase-2 single point).
            CurcumaLogger::warn("GPU EEQ: no valid solution - keeping the charges of the last accepted EEQ solve");
            // Counted only when the device solve was applicable and got rejected; the first-step
            // "fragment topology not yet uploaded" route is by design (F-19, Sep 2026).
            if (gpu_eeq_applicable)
                curcuma::reportGpuFallback("GFN-FF EEQ: no valid device solution, previous charges kept");
            m_gfnff->prepareCNAndEEQ(gradient, /*gpu_only=*/true, &m_gpu_cn_final, /*skip_eeq=*/true);
            charges = m_gfnff->getLastCharges();
            m_gpu_workspace->setEEQCharges(charges);
        }
    }

    auto t_eeq_end = std::chrono::high_resolution_clock::now();

    // Claude Generated (Nov 2026, S2): periodic hybrid - the Ewald Coulomb pair term (real + reciprocal + self +
    // background + Gaussian background, B2) at the host charges, energy in Eh and gradient in Eh/Bohr, the units of the
    // device result. The device skips its pair Coulomb (setCoulombPairOnDevice(false)); its self term (TERM 2+3) and
    // TERM 1b (chi(CN) through the CN chain rule) stay there, so nothing is counted twice or not at all: the CPU
    // workspace splits the same way (calcCoulombEwald | postProcess). The P1 geometry cache built by the EEQ solve of
    // this step is reused (same positions, widths, parameters). Charges are fixed here (Hellmann-Feynman, B3).
    m_host_ewald_energy = 0.0;
    m_host_ewald_virial_ok = false;
    if (m_periodic_hybrid) {
        FFWorkspace* ws = m_gfnff->getWorkspace();
        m_host_ewald_energy = ws->evaluateEwaldCoulomb(geom_bohr, charges, gradient,
                                                       gradient ? &m_host_ewald_grad : nullptr, &m_host_ewald_terms);
        // A1: evaluateEwaldCoulomb filled coulomb / coulomb_bg of the workspace virial (with the request on); kept
        // here because the rev host part below runs FFWorkspace::calculate on the same workspace (merge Nov 24, 2026)
        m_host_ewald_virial_ok = gradient && m_gfnff->wantVirial();
        if (m_host_ewald_virial_ok)
            m_host_ewald_vc = ws->virialComponents();
    }
    auto t_ewald_end = std::chrono::high_resolution_clock::now();

    // Claude Generated (Nov 2026, revgfnff GPU hybrid): the host part at the device CN of this step. The host workspace
    // holds the current bonded and repulsion lists and the host-detected HB list (setSkipHost*WorkspaceUpdate false,
    // host HB detection); it skips every device term (FFWorkspace::setHostHybridTerms). Its gradient is Eh/Bohr like the
    // device gradient; its bond dE/dCN joins the device CN chain rule in launchChargeDependentAndFinish().
    m_host_rev_energy = 0.0;
    m_host_rev_virial_ok = false;
    // Nov 2026 (M3): wall times of the host part (whole, CN download wait, FFWorkspace::calculate), STEPPHASE line only
    double t_host_rev_ms = 0.0, t_host_cnwait_ms = 0.0, t_host_calc_ms = 0.0;
    const auto t_host_rev0 = std::chrono::high_resolution_clock::now();
    if (m_rev_hybrid) {
        FFWorkspace* ws = m_gfnff->getWorkspace();
        m_gpu_workspace->finalizeCNForCPU(m_gpu_cn_final);
        const auto t_host_cn1 = std::chrono::high_resolution_clock::now();
        t_host_cnwait_ms = std::chrono::duration<double, std::milli>(t_host_cn1 - t_host_rev0).count();
        ws->setGeometry(geom_bohr);
        ws->setD3CN(m_gpu_cn_final);
        ws->setCN(m_gpu_cn_final);
        if (charges.size() == N)
            ws->setEEQCharges(charges);
        m_host_rev_energy = ws->calculate(gradient);
        t_host_calc_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_host_cn1).count();
        m_host_rev_comp = ws->energyComponents();
        // gpu_box S1: the host terms' virial (the workspace computed it with the request on; m_host_hybrid keeps the
        // backgrounds, the tail and the CN chain rule out, and virialValid() false until assembleHybridVirial())
        m_host_rev_virial_ok = gradient && ws->wantVirial();
        if (m_host_rev_virial_ok)
            m_host_rev_virial = ws->virialComponents();
        if (gradient)
            m_host_rev_grad = ws->gradient();
        if constexpr (Backend::has_rev_hybrid) {
            if (gradient)
                m_gpu_workspace->setHostDEdcn(ws->dEdcnTotal().size() == N ? ws->dEdcnTotal() : Vector(Vector::Zero(N)));
            else
                m_gpu_workspace->setHostDEdcn(Vector::Zero(N));
        }
        t_host_rev_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_host_rev0).count();
    }

    // === Finish: Coulomb + postprocess + download ===
    // Note: setEEQCharges / setEEQDeviceCharges already called above per path.
    m_last_energy = m_gpu_workspace->launchChargeDependentAndFinish(gradient);
    if (m_rev_hybrid)
        m_last_energy += m_host_rev_energy;
    if (m_periodic_hybrid)
        m_last_energy += m_host_ewald_energy;
    // TODO #35 GPU addendum (Nov 2026): host cation induction + Born-Mayer wall at the current geometry
    m_host_cation_energy = m_host_cation_ind = m_host_cation_wall = 0.0;
    if (m_cation_hybrid) {
        m_host_cation_energy = m_gfnff->getWorkspace()->evaluateCationTermsHost(
            geom_bohr, gradient, gradient ? &m_host_cation_grad : nullptr, &m_host_cation_ind, &m_host_cation_wall);
        m_last_energy += m_host_cation_energy;
    }
    // Claude Generated (Nov 29, 2026, GPU parity, docs/REV_GFNFF_GPU.md section 10): host terms of C14, SOFT and CSR at
    // the Phase-2 charges of this step (the host EEQ route above produced them for C14/SOFT). Eh and Eh/Bohr.
    m_host_charge_terms_energy = m_host_c14_energy = 0.0;
    if (m_c14_host || m_soft_host || m_csr_host) {
        if (gradient)
            m_host_charge_terms_grad.setZero();
        if (m_c14_host) {
            FFWorkspace* ws = m_gfnff->getWorkspace();
            m_host_c14_energy = ws->evaluateCoulombPairScaleCorrection(geom_bohr, m_gfnff->getLastCharges(), gradient,
                                                                       gradient ? &m_host_charge_terms_grad : nullptr);
            m_host_charge_terms_energy += m_host_c14_energy;
        }
        if (m_soft_host) {
            m_host_charge_terms_energy += m_gfnff->fragSoftTransferEnergy();
            if (gradient) {
                const Matrix gs = m_gfnff->fragSoftTransferGradient();
                if (gs.rows() == m_host_charge_terms_grad.rows())
                    for (int i = 0; i < gs.rows(); ++i)
                        for (int d = 0; d < 3; ++d)
                            m_host_charge_terms_grad(i, d) += gs(i, d);
            }
        }
        if (m_csr_host)
            m_host_charge_terms_energy += m_gfnff->chargeStateRefHybridOffset();
        m_last_energy += m_host_charge_terms_energy;
    }
    if (m_periodic_hybrid && gradient && m_gfnff->wantVirial())
        assembleHybridVirial();   // A1 (Nov 2026); a no-op on a backend without the device virial (B1)

    // Claude Generated (Sep 2026): say once which parts of the multi-GPU split ran (or why not).
    if constexpr (Backend::has_multi_gpu_split || Backend::has_multi_gpu_split_opt_in) {
        if (m_split_configured && !m_split_reported && m_calc_count >= 1) {
            m_split_reported = true;
            if constexpr (!Backend::has_multi_gpu_split)   // Nov 2026 (ROCM_PARITY_A6): the opt-in path
                CurcumaLogger::warn(std::string("GFN-FF multi-GPU split on ") + Backend::name
                                    + " (-gfnff.rocm_multi_gpu_split true): unverified, never run with more than one "
                                      "device (EEQ, Coulomb tiles and D4 dispersion)");
            const std::string c = m_gpu_workspace->coulombSplitStatus();
            const std::string e = m_eeq_gpu ? m_eeq_gpu->splitStatus() : std::string();
            // Nov 2026 (ROCM_PARITY_SPL): the opt-in backend also reports its D4 split (CUDA output unchanged).
            std::string d;
            if constexpr (!Backend::has_multi_gpu_split) d = m_gpu_workspace->dispSplitStatus();
            for (const std::string& st : { c, e, d }) {
                if (st.rfind("unavailable", 0) == 0) {
                    CurcumaLogger::warn("GFN-FF multi-GPU: " + st);
                    curcuma::reportGpuFallback("GFN-FF multi-GPU split unavailable", st);
                } else if (!st.empty() && CurcumaLogger::get_verbosity() >= 2) {
                    CurcumaLogger::info("GFN-FF multi-GPU: " + st);
                }
            }
        }
    }

    // Claude Generated (June 2026): OPT-IN device-resident HB charges (default OFF).
    // The reference (Fortran) and CPU both freeze the H-bond charges at topology build,
    // so the GPU's frozen HB charges already match; refreshing to live charges makes MD
    // diverge (verified). No-op unless -gfnff.dev_gpu_resident_hbq=1. See
    // GpuWorkspace::refreshHBChargesFromDevice().
    m_gpu_workspace->refreshHBChargesFromDevice();
    auto t4 = std::chrono::high_resolution_clock::now();

    // Claude Generated (Sep 2026): store the per-phase breakdown for getLastPrepTiming()
    // (WP-P1 MD diagnostics). These are the SAME std::chrono timestamps the verbosity>=2
    // printout below already computed durations from on every step — storing them here is
    // a handful of subtractions, not a new measurement, and costs nothing beyond what this
    // function already paid. "eeq_solve" is the actual EEQ Phase 2 solve, wherever it ran
    // (GPU Schur/PCG in the normal case, CPU PCG/Cholesky fallback for the high-fragment or
    // skip_phase2 branches above) — this is what m_gfnff->getLastPrepTiming().eeq_solve
    // cannot report on this path (prepareCNAndEEQ is only ever called here with
    // skip_eeq=true, so its own eeq_solve timer never fires).
    m_last_gpu_prep_timing.cn        = std::chrono::duration<double, std::milli>(t_cn_end - t_cn_start).count();
    m_last_gpu_prep_timing.dlogdcn   = std::chrono::duration<double, std::milli>(t_dlogdcn_end - t_cn_end).count();
    m_last_gpu_prep_timing.hb_cn     = std::chrono::duration<double, std::milli>(t_hb_cn_end - t_hb_cn_start).count();
    m_last_gpu_prep_timing.hbxb      = std::chrono::duration<double, std::milli>(t_hbxb_end - t_hbxb_start).count();
    m_last_gpu_prep_timing.launch    = std::chrono::duration<double, std::milli>(t_launch_end - t_prep_end).count();
    m_last_gpu_prep_timing.eeq_solve = std::chrono::duration<double, std::milli>(t_eeq_end - t_launch_end).count();
    m_last_gpu_prep_timing.host_ewald = std::chrono::duration<double, std::milli>(t_ewald_end - t_eeq_end).count();
    m_last_gpu_prep_timing.coulomb_postprocess = std::chrono::duration<double, std::milli>(t4 - t_ewald_end).count();
    m_last_gpu_prep_timing.total     = std::chrono::duration<double, std::milli>(t4 - t0).count();

    ++m_calc_count;

    // Claude Generated (Oct 2026): -gfnff.dev_stepphase=1 prints one line per calculator call
    // (ms): cn, dlogdcn, hb_cn, hbxb (fired flag), launch, eeq_solve, coulomb+postprocess, total.
    {
        static const bool phase_log = [] {
            const char* e = curcuma::gfnff::devopt("dev_stepphase");
            return e && *e && std::string(e) != "0";
        }();
        if (phase_log) {
            const auto& T = m_last_gpu_prep_timing;
            fmt::print(stderr, "STEPPHASE {} grad={} cn={:.2f} dlogdcn={:.2f} hb_cn={:.2f} hbxb={:.2f}{} launch={:.2f} eeq={:.2f} ewald={:.2f} coul={:.2f} host_rev={:.2f} host_cnwait={:.2f} host_calc={:.2f} total={:.2f}\n",
                       m_calc_count, gradient ? 1 : 0, T.cn, T.dlogdcn, T.hb_cn, T.hbxb, hbxb_updated ? "[F]" : "",
                       T.launch, T.eeq_solve, T.host_ewald, T.coulomb_postprocess, t_host_rev_ms, t_host_cnwait_ms, t_host_calc_ms, T.total);
            // A2/S3 (Nov 2026): split of the periodic pcg (operator set-up, preconditioner, operator calls) in the hybrid
            if (m_periodic_hybrid && m_gfnff->eeqSolver()) {
                const EEQSolver* es = m_gfnff->eeqSolver();
                const auto& pr = es->lastPeriodicProfile();
                const auto& rt = m_eeq_route_timing;
                fmt::print(stderr, "STEPPHASE_EEQ {} path={}{} it={} solve={:.2f} setup={:.2f} precond={:.2f} apply={:.2f} applies={} "
                    "cn_down={:.2f} prep_total={:.2f} prep_cn={:.2f} topo={:.2f} cnf={:.2f} eeq_solve={:.2f} dist={:.2f}\n",
                    m_calc_count, es->lastPeriodicPath(), es->lastPeriodicOnDevice() ? "[dev]" : "", es->lastPeriodicIterations(),
                    es->lastPeriodicSolveMs(), pr.setup_ms, pr.precond_ms, pr.apply_wall_ms, pr.applies, m_eeq_route_cn_ms, rt.total,
                    rt.cn, rt.eeq_topo, rt.cnf, rt.eeq_solve, rt.charge_dist);
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        // Claude Generated (Apr 2026): Granular GPU timing + wallclock-normalized breakdown
        // Fix (May 2026): t_hbxb now measures actual updateHBXBIfNeeded duration (was ≈0).
        double t_gpu_cn    = std::chrono::duration<double, std::milli>(t_cn_end - t_cn_start).count();
        double t_dlogdcn   = std::chrono::duration<double, std::milli>(t_dlogdcn_end - t_cn_end).count();
        double t_hb_cn     = std::chrono::duration<double, std::milli>(t_hb_cn_end - t_hb_cn_start).count();
        double t_hbxb      = std::chrono::duration<double, std::milli>(t_hbxb_end - t_hbxb_start).count();
        double t_launch    = std::chrono::duration<double, std::milli>(t_launch_end - t_prep_end).count();
        double t_cpu_eeq   = std::chrono::duration<double, std::milli>(t_eeq_end - t_launch_end).count();
        double t_coulomb   = std::chrono::duration<double, std::milli>(t4 - t_ewald_end).count();
        double t_calc      = std::chrono::duration<double, std::milli>(t4 - t0).count();
        double t_init      = m_gfnff->getTopologyTimeMs() + m_gfnff->getParamGenTimeMs();
        double t_wall      = t_calc + t_init;

        auto pct = [&](double t) { return t_wall > 0 ? 100.0 * t / t_wall : 0.0; };

        CurcumaLogger::result("\n[RESULT] GFN-FF (GPU) Timing Breakdown:");
        CurcumaLogger::result("  Phase                          Time (ms)   %Wall");
        CurcumaLogger::result("  --------------------------------------------------");
        CurcumaLogger::result(fmt::format("  GPU CN compute                 {:>10.1f}  {:>5.1f}%", t_gpu_cn, pct(t_gpu_cn)));
        if (gradient)
            CurcumaLogger::result(fmt::format("  dlogdcn compute                {:>10.1f}  {:>5.1f}%", t_dlogdcn, pct(t_dlogdcn)));
        CurcumaLogger::result(fmt::format("  HB CN per-bond loop            {:>10.1f}  {:>5.1f}%", t_hb_cn, pct(t_hb_cn)));
        CurcumaLogger::result(fmt::format("  HB/XB detection{}               {:>10.1f}  {:>5.1f}%",
            hbxb_updated ? "[fired]" : "       ", t_hbxb, pct(t_hbxb)));
        CurcumaLogger::result(fmt::format("  GPU kernel launch overhead     {:>10.1f}  {:>5.1f}%", t_launch, pct(t_launch)));
        CurcumaLogger::result(fmt::format("  CPU EEQ (parallel to GPU)      {:>10.1f}  {:>5.1f}%", t_cpu_eeq, pct(t_cpu_eeq)));
        if (m_periodic_hybrid)
            CurcumaLogger::result(fmt::format("  Host Ewald Coulomb (S2)        {:>10.1f}  {:>5.1f}%", m_last_gpu_prep_timing.host_ewald,
                                              pct(m_last_gpu_prep_timing.host_ewald)));
        CurcumaLogger::result(fmt::format("  Coulomb + postprocess + DMA    {:>10.1f}  {:>5.1f}%", t_coulomb, pct(t_coulomb)));
        CurcumaLogger::result("  --------------------------------------------------");
        CurcumaLogger::result(fmt::format("  Calculation Total              {:>10.1f}  {:>5.1f}%", t_calc, pct(t_calc)));

        double seq_time = t_cpu_eeq + t_coulomb;
        double overlap_time = std::max(0.0, t_cpu_eeq - t_launch);
        CurcumaLogger::result("\n[RESULT] GPU Pipeline Analysis:");
        CurcumaLogger::result(fmt::format(
            "  Sequential work (EEQ + finish):             {:.1f} ms ({:.1f}% of calc)",
            seq_time, t_calc > 0 ? 100.0 * seq_time / t_calc : 0.0));
        CurcumaLogger::result(fmt::format(
            "  CPU/GPU overlap (EEQ || charge-indep):    {:.1f} ms ({:.1f}% of calc)",
            overlap_time, t_calc > 0 ? 100.0 * overlap_time / t_calc : 0.0));
    }

    // Claude Generated (May 2026): Unified verbosity-2 GFN-FF report (GPU path).
    // Same struct + format as CPU path. GPU kernel timings come from CUDA events
    // (stream-level grouping — see GpuWorkspace::kernelTimings()).
    if (CurcumaLogger::get_verbosity() >= 2) {
        const auto& comp = m_gpu_workspace->energyComponents();
        GFNFFEnergyReport rep;
        rep.is_gpu = true;

        // Nov 2026 (revgfnff GPU hybrid): the host workspace's components are added (its skipped terms are 0 there)
        const FFEnergyComponents& hc = m_host_rev_comp;
        const bool rh = m_rev_hybrid;
        rep.bond          = comp.bond + (rh ? hc.bond : 0.0);
        rep.angle         = comp.angle + (rh ? hc.angle : 0.0);
        rep.dihedral      = comp.dihedral + (rh ? hc.dihedral : 0.0);
        rep.inversion     = comp.inversion + (rh ? hc.inversion : 0.0);
        rep.stors         = comp.stors + (rh ? hc.stors : 0.0);
        rep.dispersion    = comp.dispersion;
        rep.bonded_rep    = comp.bonded_rep + (rh ? hc.bonded_rep : 0.0);
        rep.nonbonded_rep = comp.nonbonded_rep + m_host_cation_wall + (rh ? hc.nonbonded_rep : 0.0);   // TODO #35: host Born-Mayer wall, as on the CPU
        rep.coulomb       = comp.coulomb + m_host_ewald_energy + m_host_cation_ind + m_host_c14_energy + (rh ? hc.coulomb : 0.0);   // S2: device self term + host Ewald pair term; TODO #35: host induction
        rep.cation_ind    = m_host_cation_ind + (rh ? hc.cation_ind : 0.0);
        rep.cation_wall   = m_host_cation_wall + (rh ? hc.cation_wall : 0.0);
        if (rh) {
            rep.over_coord   = comp.over_coord + hc.over_coord;   // M2: device E_over (0 when it runs on the host)
            rep.sqe_hardness = hc.sqe_hardness;
            rep.hbcoop       = hc.hbcoop + comp.hbcoop;   // M4 (Nov 17, 2026): one of the two is 0 (rev_gpu_hb)
            rep.hbq          = hc.hbq + comp.hbq;
            rep.ionq2        = hc.ionq2;
        }
        rep.hbond         = comp.hbond;
        rep.xbond         = comp.xbond;
        rep.atm           = comp.atm;
        rep.batm          = comp.batm;
        rep.total         = m_last_energy;

        // Per-component GPU timings (stream-level: components in same stream share the time).
        // Stream A: dispersion + repulsion;  Stream B: bonded;  Stream C: 3-body;  P2: coulomb
        const auto& kt = m_gpu_workspace->kernelTimings();
        rep.t_bond.gpu          = kt.bonds;
        rep.t_angle.gpu         = kt.angles;
        rep.t_dihedral.gpu      = kt.dihedrals;
        rep.t_inversion.gpu     = kt.inversions;
        rep.t_stors.gpu         = kt.stors;
        rep.t_dispersion.gpu    = kt.dispersion;
        rep.t_bonded_rep.gpu    = kt.bonded_rep;
        rep.t_nonbonded_rep.gpu = kt.nonbonded_rep;
        rep.t_coulomb.gpu       = kt.coulomb;
        rep.t_hbond.gpu         = kt.hbond;
        rep.t_xbond.gpu         = kt.xbond;
        rep.t_atm.gpu           = kt.atm;
        rep.t_batm.gpu          = kt.batm;

        // Phase summary — repurpose the locally-measured GPU phase wall-clocks
        double t_gpu_cn_ms   = std::chrono::duration<double, std::milli>(t_cn_end - t_cn_start).count();
        double t_cpu_eeq_ms  = std::chrono::duration<double, std::milli>(t_eeq_end - t_launch_end).count();
        double t_phase2_ms   = std::chrono::duration<double, std::milli>(t4 - t_ewald_end).count();
        double t_calc_ms     = std::chrono::duration<double, std::milli>(t4 - t0).count();

        rep.t_gpu_cn           = t_gpu_cn_ms;
        rep.t_cpu_eeq_gpu_path = t_cpu_eeq_ms;
        rep.t_gpu_phase2       = t_phase2_ms;
        rep.t_wall             = t_calc_ms;
        rep.t_topology         = m_gfnff->getTopologyTimeMs();
        rep.t_param_gen        = m_gfnff->getParamGenTimeMs();
        rep.t_gpu_upload       = m_gpu_upload_time_ms;

        // Gradient. The gradient Matrix is allocated in the device TU; its Eigen allocator
        // is pinned to the same EIGEN_MAX_ALIGN_BYTES as this host build (CMakeLists), so
        // the aligned packet loads in .norm() are safe (a 16-vs-64 alignment ABI mismatch
        // used to crash here on heap addresses that were only 16-byte aligned).
        if (gradient && m_gpu_workspace) {
            const Matrix& gpu_grad = m_gpu_workspace->gradient();
            if (gpu_grad.size() > 0) {
                rep.gradient_norm = gpu_grad.norm();
                rep.t_gradient.gpu = kt.coulomb;  // gradient mostly computed in Phase 2
            }
        }

        printGFNFFEnergyReport(rep);
    }

    // Cache gradient immediately — use raw memcpy into pre-allocated buffer
    // to avoid Eigen heap allocation (CUDA corrupts adjacent heap metadata)
    if (gradient && m_gpu_workspace) {
        const Matrix& gpu_grad = m_gpu_workspace->gradient();
        if (gpu_grad.rows() == m_cached_gradient.rows() &&
            gpu_grad.cols() == m_cached_gradient.cols()) {
            std::memcpy(m_cached_gradient.data(), gpu_grad.data(),
                        gpu_grad.rows() * gpu_grad.cols() * sizeof(double));
        }
        // S2: host Ewald pair gradient (Eh/Bohr, like the device gradient) on top; both accessors convert to Eh/A
        if (m_periodic_hybrid && m_host_ewald_grad.rows() == m_cached_gradient.rows())
            m_cached_gradient += m_host_ewald_grad;
        // TODO #35 GPU addendum: host cation-term gradient (Eh/Bohr)
        if (m_cation_hybrid && m_host_cation_grad.rows() == m_cached_gradient.rows())
            m_cached_gradient += m_host_cation_grad;
        // revgfnff GPU hybrid (Nov 2026): host bonded/repulsion/rev-term gradient (Eh/Bohr)
        if (m_rev_hybrid && m_host_rev_grad.rows() == m_cached_gradient.rows())
            m_cached_gradient += m_host_rev_grad;
        // Nov 29, 2026 (GPU parity): C14 pair correction + soft transfer gradient (Eh/Bohr)
        if ((m_c14_host || m_soft_host) && m_host_charge_terms_grad.rows() == m_cached_gradient.rows())
            m_cached_gradient += m_host_charge_terms_grad;
    }

    // Claude Generated (Dec 20, 2026): static_cn without a CPU pass. The first completed device step has computed CN, the
    // Gaussian weights and dC6/dCN; hand its CN to the GFNFF object so that the next step's setStaticFlags freezes them
    // (the CPU captures at the end of prepareCNAndEEQ, which this path never calls). Once; see GFNFF::captureStaticCNFromDevice.
    if (m_gpu_workspace && m_gfnff->staticCNRequested() && !m_gfnff->staticCNFrozen()) {
        m_gpu_workspace->finalizeCNForCPU(m_gpu_cn_final);
        m_gfnff->captureStaticCNFromDevice(m_gpu_cn_final);
    }

    return m_last_energy;

    } catch (const std::exception& e) {
        CurcumaLogger::error(fmt::format(
            "GFNFFGPU calculateEnergy EXCEPTION: {} - rethrowing", e.what()));
        throw;
    } catch (...) {
        CurcumaLogger::error("GFNFFGPU calculateEnergy: unknown exception - rethrowing");
        throw;
    }
}

// ---------------------------------------------------------------------------
// Remaining ComputationalMethod interface — all delegate to m_gfnff
// ---------------------------------------------------------------------------

// Claude Generated (Oct 2026): host build + upload of the local-inverse preconditioner (see
// LocalInversePreconditioner in eeq_solver.h). The block entries are recomputed from the device
// alpha/gam with the formula of k_eeq_build_matrix; a preconditioner only has to be close to A^-1,
// so rounding differences against the device matrix do not matter (the CG still converges to the
// same tolerance on the true device matrix).
template <class Backend>
void GFNFFGpuMethodImpl<Backend>::prepareLocalInverseGPU(int N, double cutoff_sq)
{
    if constexpr (!Backend::has_localinv_upload) {
        (void)N; (void)cutoff_sq;   // backend without an upload entry point
    } else {
        if (!m_eeq_localinv) return;
        const int nfrag = m_eeq_nfrag;
        // Oct 2026: the default is the device build (CUDA, and ROCm since Oct 2026); the host build
        // stays for the CUDA multi-GPU split and as comparison (-gfnff.dev_localinv_host_build=1).
        const bool device_build = localInverseDeviceBuildSelected(N);
        if (!device_build && nfrag > kLocalInvMaxNfrag) {
            if (!m_eeq_li) {
                CurcumaLogger::warn(fmt::format("EEQ GPU ppcg localinv: nfrag = {} > {} (dense S^-1 on the device), "
                                                "using diagonal Jacobi", nfrag, kLocalInvMaxNfrag));
                m_eeq_li = std::make_shared<LocalInversePreconditioner>();
                m_eeq_li->natoms = N;
                m_eeq_li->nfrag = nfrag;
            }
            return;
        }
        const GeoGradMatrix& g = m_gfnff->getGeometryBohr();
        Matrix X(N, 3);
        for (int i = 0; i < N; ++i)
            for (int d = 0; d < 3; ++d) X(i, d) = g(i, d);
        std::vector<int> frag(N, 0);
        for (int i = 0; i < N && i < static_cast<int>(m_eeq_fraglist.size()); ++i) frag[i] = m_eeq_fraglist[i] - 1;

        // A device-side breakdown dropped the uploaded M: treat it like a rejected build.
        if (m_eeq_li && m_eeq_li->ok && !m_eeq_gpu->localInversePreconditionerActive()) {
            m_eeq_li->ok = false;
            m_eeq_li->why = "indefinite in the GPU CG";
        }
        bool rebuild = !m_eeq_li || m_eeq_li->natoms != N || m_eeq_li->nfrag != nfrag || m_eeq_li->frag != frag
                    || m_eeq_localinv_rebuild <= 0.0;
        if (!rebuild) {
            const double max_dr = (X - m_eeq_li->geometry).rowwise().norm().maxCoeff();
            rebuild = !(max_dr <= m_eeq_localinv_rebuild);
        }
        if (!rebuild) return;

        if constexpr (Backend::has_localinv_device_build) {
            if (device_build) {
                // The device builds G inside the next WP7-E solve, from the matrix assembled there; this
                // record keeps the geometry for the rebuild rule, finishLocalInverseGPU books the result.
                auto rec = std::make_shared<LocalInversePreconditioner>();
                rec->natoms = N;
                rec->nfrag = nfrag;
                rec->frag = frag;
                rec->geometry = X;
                rec->ok = true;
                m_eeq_li = rec;
                if constexpr (Backend::has_localinv_device_clamp) m_eeq_gpu->setLocalInverseClamp(m_eeq_localinv_clamp);
                m_eeq_gpu->requestLocalInverseDeviceBuild(m_eeq_localinv_radius, m_eeq_localinv_ext);
                return;
            }
        }

        std::vector<double> alpha(N), gam(N);
        Backend::downloadDoubles(alpha.data(), m_gpu_workspace->getDeviceAlphaPtr(), N);
        Backend::downloadDoubles(gam.data(), m_gpu_workspace->getDeviceGamPtr(), N);
        constexpr double tsqrt2pi = 0.797884560802866;   // as in k_eeq_build_matrix
        auto fill = [&](const std::vector<int>& idx, double* out) {
            const int n = static_cast<int>(idx.size());
            for (int c = 0; c < n; ++c) {
                const int j = idx[c];
                for (int rr = c; rr < n; ++rr) {
                    const int i = idx[rr];
                    double v;
                    if (i == j) v = gam[i] + tsqrt2pi / std::sqrt(alpha[i]);
                    else {
                        const double dx = X(i, 0) - X(j, 0), dy = X(i, 1) - X(j, 1), dz = X(i, 2) - X(j, 2);
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        if (cutoff_sq > 0.0 && r2 > cutoff_sq) v = 0.0;
                        else { const double r = std::sqrt(r2); v = std::erf(r / std::sqrt(alpha[i] + alpha[j])) / r; }
                    }
                    out[static_cast<size_t>(c) * n + rr] = v;
                }
            }
        };
        // Dec 2026: clamp_mode 1 repairs a G rejected by the host checks (sparse Cholesky of G, S), 2 after one repair.
        m_eeq_li = EEQSolver::buildLocalInverse(X, frag, nfrag, fill, m_eeq_localinv_radius, m_eeq_localinv_ext,
                                                nullptr, m_eeq_localinv_threads, /*want_dense_S_inverse=*/true,
                                                /*check_definite=*/true,
                                                m_eeq_localinv_clamp ? (m_eeq_li_clamp_sticky ? 2 : 1) : 0);
        m_eeq_li_build_ms += m_eeq_li->build_ms;
        if (m_eeq_li->ok && m_eeq_li->clamped) {
            m_eeq_li_clamp_sticky = true;
            ++m_eeq_li_clamps;
            CurcumaLogger::info(fmt::format("EEQ GPU ppcg localinv: negative row sums of G compensated in {} of {} rows (host build)",
                                            m_eeq_li->clamped_rows, N));
        }
        bool uploaded = false;
        double upload_ms = 0.0;
        if (m_eeq_li->ok) {
            const auto tu = std::chrono::steady_clock::now();
            auto& G = m_eeq_li->G;
            auto& H = m_eeq_li->H;
            G.makeCompressed();
            H.makeCompressed();
            auto csr = [](const Eigen::SparseMatrix<double, Eigen::RowMajor>& M, std::vector<int>& rp,
                          std::vector<int>& col, std::vector<double>& val) {
                rp.assign(M.outerIndexPtr(), M.outerIndexPtr() + M.rows() + 1);
                col.assign(M.innerIndexPtr(), M.innerIndexPtr() + M.nonZeros());
                val.assign(M.valuePtr(), M.valuePtr() + M.nonZeros());
            };
            std::vector<int> grp, gcol, hrp, hcol;
            std::vector<double> gval, hval;
            csr(G, grp, gcol, gval);
            csr(H, hrp, hcol, hval);
            std::vector<double> sinv(m_eeq_li->S_inv.data(), m_eeq_li->S_inv.data() + m_eeq_li->S_inv.size());
            uploaded = m_eeq_gpu->setLocalInversePreconditioner(N, nfrag, grp, gcol, gval, hrp, hcol, hval, sinv);
            upload_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tu).count();
            if (!uploaded) { m_eeq_li->ok = false; m_eeq_li->why = "device upload failed"; }
        }
        if (m_eeq_li->ok) {
            ++m_eeq_li_builds;
        } else {
            m_eeq_gpu->clearLocalInversePreconditioner();
            ++m_eeq_li_failures;
            CurcumaLogger::warn(fmt::format("EEQ GPU ppcg localinv: preconditioner rejected ({}), using diagonal Jacobi "
                                            "until the next rebuild (failures so far: {})", m_eeq_li->why, m_eeq_li_failures));
        }
        static const bool print_iters = [] { const char* e = curcuma::gfnff::devopt("dev_ppcg_iters"); return e && *e && *e != '0'; }();
        if (print_iters)
            fprintf(stderr, "LOCALINV GPU build ok=%d build_ms=%.1f blocks_ms=%.1f check_ms=%.1f sinv_ms=%.1f upload_ms=%.1f nnz_row=%.1f\n",
                    m_eeq_li->ok ? 1 : 0, m_eeq_li->build_ms, m_eeq_li->blocks_ms, m_eeq_li->check_ms, m_eeq_li->sinv_ms, upload_ms,
                    m_eeq_li->nnz_per_row);
    }
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::finishLocalInverseGPU()
{
    if constexpr (Backend::has_localinv_device_build) {
        if (!m_eeq_localinv) return;
        const auto st = m_eeq_gpu->localInverseDeviceStats();
        if constexpr (Backend::has_localinv_device_clamp) {
            // Repairs by the device clamp are exact solves (no GPU fallback), reported once.
            if (st.clamps > m_eeq_li_seen_clamps)
                CurcumaLogger::info(fmt::format("EEQ GPU ppcg localinv: device clamp of the negative row sums repaired {} solve(s) "
                                                "(total {})", st.clamps - m_eeq_li_seen_clamps, st.clamps));
            m_eeq_li_seen_clamps = st.clamps;
        }
        if (st.builds > m_eeq_li_seen_dev_builds) {
            m_eeq_li_builds += st.builds - m_eeq_li_seen_dev_builds;
            m_eeq_li_build_ms += st.last_build_ms;
        }
        if (st.build_failures > m_eeq_li_seen_dev_failures) {
            // A rejected build runs Jacobi until the next rebuild (as on the host): exact charges, so
            // it is a warning, not a GPU fallback.
            m_eeq_li_failures += st.build_failures - m_eeq_li_seen_dev_failures;
            if (m_eeq_li) { m_eeq_li->ok = false; m_eeq_li->why = st.last_why; }
            CurcumaLogger::warn(fmt::format("EEQ GPU ppcg localinv: preconditioner rejected ({}), using diagonal Jacobi "
                                            "until the next rebuild (failures so far: {})", st.last_why, m_eeq_li_failures));
        }
        for (long k = m_eeq_li_seen_runtime; k < st.runtime_fallbacks; ++k)
            curcuma::reportGpuFallback("GFN-FF EEQ: localinv re-solve with Jacobi", st.last_why);
        m_eeq_li_seen_dev_builds = st.builds;
        m_eeq_li_seen_dev_failures = st.build_failures;
        m_eeq_li_seen_runtime = st.runtime_fallbacks;
    } else if constexpr (Backend::has_localinv_upload) {
        // ROCm (Claude Generated, Oct 2026): host build only, so builds and rejections are booked in
        // prepareLocalInverseGPU; here only the Jacobi re-solves, as GPU fallbacks like on CUDA.
        if (!m_eeq_localinv) return;
        const long rt = m_eeq_gpu->localInverseRuntimeFallbacks();
        for (long k = m_eeq_li_seen_runtime; k < rt; ++k)
            curcuma::reportGpuFallback("GFN-FF EEQ: localinv re-solve with Jacobi",
                                       "breakdown (rz <= 0 / pAp <= 0) or stall");
        m_eeq_li_seen_runtime = rt;
    }
}

template <class Backend>
bool GFNFFGpuMethodImpl<Backend>::updateGeometry(const Matrix& geometry)
{
    bindDevice();
    if (!m_gfnff) return false;
    // Nov 2026: the reference-rule planner of the frag-charge placement follows the geometry (same Angstrom input)
    if (m_frag_plan_master)
        m_frag_plan_master->UpdateMolecule(geometry);
    return m_gfnff->UpdateMolecule(geometry);
}

template <class Backend>
Matrix GFNFFGpuMethodImpl<Backend>::getGradient() const
{
    // Return cached gradient (copied immediately after calculate() to avoid
    // heap corruption issues when copying from GPU workspace later).
    //
    // Claude Generated (Sep 2026): the ComputationalMethod::getGradient() contract is
    // Eh/Angstrom (Known Issue #28). The CPU GFN-FF wrapper got the Bohr->Angstrom
    // conversion in that fix, this GPU wrapper (CUDA + ROCm) did not: the workspace works in
    // Bohr like the Fortran reference, so GPU MD forces were 1/au = 1.89x too small and every
    // gfnff_gpu_vs_cpu ctest reported a gradient norm ratio of 0.529. m_cached_gradient stays
    // in Eh/Bohr (internal); only the two public accessors convert.
    return m_cached_gradient / au;
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::copyGradientTo(Matrix& target) const
{
    // Claude Generated (March 2026): Direct copy into pre-allocated target.
    // Avoids temporary Matrix creation (heap alloc) that crashes on CUDA-corrupted heap.
    // Sep 2026: converted to Eh/Angstrom in place, same contract as getGradient().
    if (m_cached_gradient.size() > 0 && target.rows() == m_cached_gradient.rows()
        && target.cols() == m_cached_gradient.cols()) {
        const double* src = m_cached_gradient.data();
        double* dst = target.data();
        const Eigen::Index n = m_cached_gradient.size();
        for (Eigen::Index k = 0; k < n; ++k)
            dst[k] = src[k] / au;
    } else {
        target = m_cached_gradient / au;
    }
}

template <class Backend>
Vector GFNFFGpuMethodImpl<Backend>::getCharges() const
{
    return m_gfnff->Charges();
}

template <class Backend>
Vector GFNFFGpuMethodImpl<Backend>::getBondOrders() const
{
    return m_gfnff->BondOrders();
}

template <class Backend>
Position GFNFFGpuMethodImpl<Backend>::getDipole() const
{
    return Position{0.0, 0.0, 0.0};
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::setThreadCount(int threads)
{
    (void)threads;  // GPU path does not use CPU threads for bonded terms
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::setParameters(const json& params)
{
    m_parameters = params;
    if (m_gfnff)
        m_gfnff->setParameters(params);
}

template <class Backend>
json GFNFFGpuMethodImpl<Backend>::getParameters() const
{
    return m_parameters;
}

template <class Backend>
bool GFNFFGpuMethodImpl<Backend>::hasError() const
{
    return m_has_error;
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::clearError()
{
    m_has_error = false;
    m_error_message.clear();
}

template <class Backend>
std::string GFNFFGpuMethodImpl<Backend>::getErrorMessage() const
{
    return m_error_message;
}

template <class Backend>
json GFNFFGpuMethodImpl<Backend>::getEnergyDecomposition() const
{
    json energy_json;
    energy_json["GPU_Total"]  = m_last_energy;
    // Claude Generated (Dec 4, 2026, rev_gpu_react): the per-term split of a react run (same keys as the CPU method).
    // A host-evaluated call reads the host instance; a hybrid call adds device and host components as the
    // verbosity-2 report does (the device part of the split is the fixed-point sum per term).
    if (m_rev_react && m_gfnff) {
        if (m_react_last_host) {
            energy_json["Bond"] = m_gfnff->BondEnergy();
            energy_json["Angle"] = m_gfnff->AngleEnergy();
            energy_json["Torsion"] = m_gfnff->DihedralEnergy();
            energy_json["Inversion"] = m_gfnff->InversionEnergy();
            energy_json["Dispersion"] = m_gfnff->DispersionEnergy();
            energy_json["Coulomb"] = m_gfnff->CoulombEnergy();
            energy_json["HBond"] = m_gfnff->HydrogenBondEnergy();
            energy_json["XBond"] = m_gfnff->HalogenBondEnergy();
            energy_json["BATM"] = m_gfnff->BatmEnergy();
            energy_json["RepulsionBonded"] = m_gfnff->BondedRepulsionEnergy();
            energy_json["RepulsionNonbonded"] = m_gfnff->NonbondedRepulsionEnergy();
            energy_json["OverCoord"] = m_gfnff->OverCoordEnergy();
            energy_json["react_call"] = "host";
        } else if (m_gpu_workspace) {
            const auto& c = m_gpu_workspace->energyComponents();
            const FFEnergyComponents& h = m_host_rev_comp;
            energy_json["Bond"] = c.bond + h.bond;
            energy_json["Angle"] = c.angle + h.angle;
            energy_json["Torsion"] = c.dihedral + h.dihedral;
            energy_json["Inversion"] = c.inversion + h.inversion;
            energy_json["Dispersion"] = c.dispersion;
            energy_json["Coulomb"] = c.coulomb + h.coulomb;
            energy_json["HBond"] = c.hbond;
            energy_json["XBond"] = c.xbond;
            energy_json["BATM"] = c.batm;
            energy_json["RepulsionBonded"] = c.bonded_rep + h.bonded_rep;
            energy_json["RepulsionNonbonded"] = c.nonbonded_rep + h.nonbonded_rep;
            energy_json["OverCoord"] = c.over_coord + h.over_coord;
            energy_json["react_call"] = "device";
        }
    }
    if (m_periodic_hybrid) {   // S2: the host Ewald pair term inside GPU_Total
        energy_json["Coulomb_host_ewald"] = m_host_ewald_energy;
        energy_json["Coulomb_host_ewald_real"] = m_host_ewald_terms.real;
        energy_json["Coulomb_host_ewald_reciprocal"] = m_host_ewald_terms.reciprocal;
    }
    return energy_json;
}

template <class Backend>
const Vector& GFNFFGpuMethodImpl<Backend>::getGPUdEdcn() const
{
    return m_gpu_workspace->dEdcnTotal();
}

// WP-P1 (May 2026): per-phase CPU timings (CN/EEQ on host) for diagnostics
template <class Backend>
json GFNFFGpuMethodImpl<Backend>::getLastPrepTiming() const
{
    if (!m_gfnff) return {};
    // Claude Generated (Sep 2026): the GPU path calls GFNFF::prepareCNAndEEQ ONLY with
    // skip_eeq=true (CN passed in externally too), so m_gfnff's own PrepTiming has real
    // numbers for "eeq_topo" (topology-input caching) and "cnf" (per-atom CNF fill, still
    // done CPU-side for the gradient) but "cn"/"eeq_solve"/"dcn"/"d4_gw" are structurally
    // always 0 there — those steps happen on the GPU (or, for eeq_solve, sometimes on the
    // CPU fallback path) and are measured in m_last_gpu_prep_timing instead. Report the
    // real number for each field regardless of where it was measured.
    const auto& t = m_gfnff->getLastPrepTiming();
    const auto& g = m_last_gpu_prep_timing;
    return {
        {"cn",          g.cn},              // GPU CN kernel (host wall-clock around the launch)
        {"eeq_topo",    t.eeq_topo},         // CPU: topology-input cache (real)
        {"cnf",         t.cnf},              // CPU: per-atom CNF fill (real, gradient only)
        {"dcn",         t.dcn},              // 0 on this path: CN derivatives live GPU-side (WP5-B)
        {"d4_gw",       t.d4_gw},            // 0 on this path: Gaussian weights computed on GPU
        {"eeq_solve",   g.eeq_solve},        // EEQ Phase 2 solve, GPU Schur/PCG or CPU fallback
        {"charge_dist", t.charge_dist},      // 0 on this path: charges set directly on GPU
        {"total",       g.total},            // full calculateEnergy() wall time (GPU step == "prep")
        // GPU-only sub-phases with no CPU-path analogue (additive; harmless for any
        // consumer that only reads the fields above).
        {"gpu_host_ewald",          g.host_ewald},   // S2: host Ewald Coulomb (periodic hybrid), else 0
        {"gpu_dlogdcn",             g.dlogdcn},
        {"gpu_hb_cn",               g.hb_cn},
        {"gpu_hbxb_update",         g.hbxb},
        {"gpu_pre",                 g.pre},
        {"gpu_hb_detect",           g.hb_detect},
        {"gpu_hb_rebuild",          g.hb_rebuild},
        {"gpu_hb_upload",           g.hb_upload},
        {"gpu_rep_update",          g.rep_update},
        {"gpu_rep_upload",          g.rep_upload},
        {"gpu_rep_pairs",           g.rep_pairs},
        {"gpu_disp_update",         g.disp_update},
        {"gpu_coul_update",         g.coul_update},
        {"gpu_kernel_launch",       g.launch},
        {"gpu_coulomb_postprocess", g.coulomb_postprocess},
    };
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::setForcePhaseTiming(bool on)
{
    if (m_gfnff) m_gfnff->setForcePhaseTiming(on);
    m_force_phase_timing = on;
    if (m_gpu_workspace) m_gpu_workspace->setRecordKernelTimings(on);
}

// WP-P1 (May 2026): per-stream / per-kernel-category GPU timings (FFTermTimings)
template <class Backend>
json GFNFFGpuMethodImpl<Backend>::getStreamTimings() const
{
    if (!m_gpu_workspace) return {};
    const auto& kt = m_gpu_workspace->kernelTimings();
    json out;
    auto add = [&](const char* name, double v) { if (v >= 0.0) out[name] = v; };
    add("bonds",          kt.bonds);
    add("angles",         kt.angles);
    add("dihedrals",      kt.dihedrals);
    add("inversions",     kt.inversions);
    add("stors",          kt.stors);
    add("dispersion",     kt.dispersion);
    add("bonded_rep",     kt.bonded_rep);
    add("nonbonded_rep",  kt.nonbonded_rep);
    add("coulomb",        kt.coulomb);
    add("hbond",          kt.hbond);
    add("xbond",          kt.xbond);
    add("atm",            kt.atm);
    add("batm",           kt.batm);
    return out;
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::verifyDeviceHBList(const std::vector<int>& di, const std::vector<int>& dj,
                                                     const std::vector<int>& dk, const std::vector<int>& dcase,
                                                     const std::vector<int>& dparent)
{
    using Entry = std::array<int, 5>;   // A, H, B, case, parent
    auto canon = [](int A, int H, int B, int ct, int par) {
        if (ct == 1 && A > B) std::swap(A, B);   // case 1: the host orientation follows its cell order
        return Entry{A, H, B, ct, par};
    };
    std::vector<Entry> dev, host;
    dev.reserve(di.size());
    for (size_t m = 0; m < di.size(); ++m) dev.push_back(canon(di[m], dj[m], dk[m], dcase[m], dparent[m]));
    const auto hb = m_gfnff->detectHBHostReference();
    host.reserve(hb.size());
    for (const auto& x : hb) host.push_back(canon(x.i, x.j, x.k, x.case_type, x.acceptor_parent_index));
    std::sort(dev.begin(), dev.end());
    std::sort(host.begin(), host.end());
    std::vector<Entry> only_dev, only_host;
    std::set_difference(dev.begin(), dev.end(), host.begin(), host.end(), std::back_inserter(only_dev));
    std::set_difference(host.begin(), host.end(), dev.begin(), dev.end(), std::back_inserter(only_host));
    long long dup_dev = 0;
    for (size_t m = 1; m < dev.size(); ++m) if (dev[m] == dev[m - 1]) ++dup_dev;
    fmt::print(stderr, "HBVERIFY device {} host {} only-device {} only-host {} duplicates-device {}\n",
               dev.size(), host.size(), only_dev.size(), only_host.size(), dup_dev);
    auto show = [](const char* tag, const std::vector<Entry>& v) {
        for (size_t m = 0; m < v.size() && m < 5; ++m)
            fmt::print(stderr, "HBVERIFY   {} A={} H={} B={} case={} parent={}\n", tag, v[m][0], v[m][1], v[m][2], v[m][3], v[m][4]);
    };
    show("only-device", only_dev);
    show("only-host", only_host);
    if (!only_dev.empty() || !only_host.empty())
        CurcumaLogger::warn(fmt::format("GPU H-bond detection differs from the host list: {} only on the device, {} only on the host",
                                         only_dev.size(), only_host.size()));
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::buildDispersionPairsOnDevice()
{
    // WP-A (Jun 2026) device build, moved here unchanged from initGPUWorkspace() (Sep 2026).
    D4ParameterGenerator* d4 = m_gfnff->getD4Generator();
    if (!d4) return;
    // Oct 2026: the setup-time call comes from initGPUWorkspace() before the first setGeometry(): the device
    // coordinates were zero, every pair counted as "within 60 Bohr" and the list held all N(N-1)/2 pairs
    // (polymer_2x: 26.8 instead of 9.4 M; energies unaffected since k_dispersion skips pairs beyond r_cut,
    // but dc6dcn and dispersion ran 1.9x / 1.6x slower until the first rebuild). Upload the geometry first.
    m_gpu_workspace->setGeometry(m_gfnff->getGeometryBohr());
    const int Nd = static_cast<int>(m_atom_types.size());
    // Host Gaussian weights (same as getChargeWeightedC6 uses) -> flat [N*MAX_REF].
    const auto& hgw = d4->getGaussianWeights();
    std::vector<double> gw_flat(static_cast<size_t>(Nd) * D4ParameterGenerator::MAX_REF, 0.0);
    for (int a = 0; a < Nd && a < static_cast<int>(hgw.size()); ++a) {
        int nref = std::min<int>(static_cast<int>(hgw[a].size()), D4ParameterGenerator::MAX_REF);
        for (int r = 0; r < nref; ++r) gw_flat[static_cast<size_t>(a) * D4ParameterGenerator::MAX_REF + r] = hgw[a][r];
    }
    std::vector<double> sqrtzr4r2(118, 0.0);
    for (int z = 1; z <= 118; ++z) sqrtzr4r2[z - 1] = d4->getSqrtZr4r2(z);
    const Vector& tc = m_gfnff->getTopologyInfo().topology_charges;
    std::vector<double> topo_q(tc.data(), tc.data() + tc.size());
    // GFN-FF D4: a1=0.58, a2=4.80; build and evaluation radii from the one source GFNFF::dispersionRadiiBohr()
    // (60 / 50 Bohr without a cell and without a user cutoff; capped below L_min/2 with a cell, A3b/S1).
    const auto rad = m_gfnff->dispersionRadiiBohr();
    if constexpr (Backend::has_periodic_local_terms)
        m_gpu_workspace->generateDispersionPairListOnGPU(gw_flat, sqrtzr4r2, topo_q, 0.58, 4.80, rad.build, rad.eval);
    else
        m_gpu_workspace->generateDispersionPairListOnGPU(gw_flat, sqrtzr4r2, topo_q, 0.58, 4.80, rad.build);
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::reportDeviceMemory(const std::string& phase)
{
    if constexpr (gfnffBackendVramReport<Backend>::value) {
        std::size_t fr = 0, tot = 0;
        if (!GPUUtils::getGPUMemoryInfo(fr, tot)) return;
        const std::size_t used = tot - fr;
        m_vram_max_used = std::max(m_vram_max_used, used);
        std::vector<std::pair<std::string, std::size_t>> rows;
        if (m_gpu_workspace) m_gpu_workspace->deviceMemoryReport(rows);
        if (m_eeq_gpu) m_eeq_gpu->deviceMemoryReport(rows);
        constexpr double MiB = 1048576.0;
        std::size_t listed = 0, small = 0, remote = 0;
        for (const auto& r : rows) {
            if (r.first.find("helper devices") != std::string::npos) { remote += r.second; continue; }
            listed += r.second;
        }
        const std::size_t own = used > m_vram_baseline_used ? used - m_vram_baseline_used : 0;
        fmt::print("GFNFF-VRAM {} N={}: device used {:.1f} MiB of {:.1f} MiB; before set-up {:.1f} MiB; "
                   "this method {:.1f} MiB = listed buffers {:.1f} MiB + not itemised {:.1f} MiB "
                   "(cuBLAS/cuSOLVER/thrust workspaces, kernel images, allocation granularity)\n",
                   phase, m_atom_types.size(), used / MiB, tot / MiB, m_vram_baseline_used / MiB, own / MiB,
                   listed / MiB, own > listed ? (own - listed) / MiB : 0.0);
        for (const auto& r : rows) {
            if (r.second < (1u << 20)) { small += r.second; continue; }
            fmt::print("GFNFF-VRAM   {:>10.1f} MiB  {}\n", r.second / MiB, r.first);
        }
        fmt::print("GFNFF-VRAM   {:>10.1f} MiB  rows below 1 MiB together\n", small / MiB);
        if (remote > 0)
            fmt::print("GFNFF-VRAM   ({:.1f} MiB on helper devices, not counted above)\n", remote / MiB);
    } else {
        (void)phase;
    }
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::reportDeviceMemoryAfterCall() noexcept
{
    if constexpr (gfnffBackendVramReport<Backend>::value) {
        try {
            if (!gfnffVramReportEnabled()) return;
            ++m_vram_calls;
            std::size_t fr = 0, tot = 0;
            if (!GPUUtils::getGPUMemoryInfo(fr, tot)) return;
            const std::size_t used = tot - fr;
            if (m_vram_calls <= 2)
                reportDeviceMemory(fmt::format("after call {}", m_vram_calls));
            else if (used > m_vram_max_used)
                reportDeviceMemory(fmt::format("after call {} (new maximum)", m_vram_calls));
        } catch (...) {
        }
    }
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::uploadDispersionTailToDevice()
{
    if constexpr (Backend::has_periodic_local_terms) {
        D4ParameterGenerator* d4 = m_gfnff->getD4Generator();
        if (!d4 || !m_gpu_workspace)
            return;
        const bool tail = m_gfnff->dispersionTailActive();
        std::vector<double> zeta = d4->atomZeta();
        if (tail && static_cast<int>(zeta.size()) != static_cast<int>(m_atom_types.size())) {
            // the generator skipped its pair loop before zeta was recorded: the same rule from the topology charges
            const Vector& tq = m_gfnff->getTopologyInfo().topology_charges;
            zeta.assign(m_atom_types.size(), 1.0);
            for (size_t i = 0; i < m_atom_types.size(); ++i)
                zeta[i] = GFNFFParameters::zetaChargeScale(m_atom_types[i],
                                                           i < static_cast<size_t>(tq.size()) ? tq(i) : 0.0);
        }
        std::vector<double> sqz(118, 0.0);
        for (int z = 1; z <= 118; ++z) sqz[z - 1] = d4->getSqrtZr4r2(z);
        const Eigen::Matrix3d cell = m_gfnff->getUnitCellBohr();
        // Dec 2026 (triclinic stage 4): the volume of a skewed (or reduced) engine cell is |det A| (GFNFF::cellVolumeBohr3(),
        // the CPU tail's volume); a cell taken as given keeps the former product (bitwise).
        const PBCUtils::CellGeometry& cg = m_gfnff->engineCellBohr();
        const double V = !tail ? 0.0 : (cg.ortho && !cg.reduced) ? cell(0, 0) * cell(1, 1) * cell(2, 2) : m_gfnff->cellVolumeBohr3();
        m_seen_tail_rc = m_gfnff->dispersionRadiiBohr().eval;
        m_gpu_workspace->setDispersionTail(tail, m_seen_tail_rc, V, zeta, m_atom_types, sqz, d4->getRefN());
    }
}

// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): the host GFNFF changed its cell (updateCell, N2) or froze its
// radii (freezeCutoffsForCellChanges); both set the host's list-rebuild flag, which the host decisions of this step
// (HB/XB refresh, repulsion and D4 list updates) obey and the device rebuilds follow. Here: the device tail (its
// prefactors carry 1/V and r_c), the CN-derivative pair list (built for the old lattice) and the graphs. The cell
// symbols themselves were just uploaded by uploadCellToDevice().
template <class Backend>
void GFNFFGpuMethodImpl<Backend>::followHostCellChanges()
{
    const int cu = m_gfnff->cellUpdateCount();
    const double rc = m_gfnff->dispersionRadiiBohr().eval;
    if (cu == m_seen_cell_updates && rc == m_seen_tail_rc)
        return;
    m_seen_cell_updates = cu;
    uploadDispersionTailToDevice();
    m_cn_pairs_generated = false;
    m_eeq_has_ref_geom = false;
    m_gpu_workspace->invalidateGraph();
}

// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): atomic virial of the hybrid step, the N1 definition
// (FFVirialComponents). Device: every local term and both chain rules (gfnff_kernels.cuh slots); the CN chain rule
// comes as one tensor and is stored in cn_bond (cn_dispersion and cn_coulomb stay zero: the device has one dE/dCN).
// Host: the Ewald real/reciprocal pair virial and the background terms (evaluateEwaldCoulomb of this step). D4 tail
// at fixed r_c: E_tail * I; V-LRC: (3 E6 + 5 E8)/3 * I with E8 from the C8-only tail pass.
// revgfnff (gpu_box S1 of the revgfnff branch, carried over by the merge of Nov 24, 2026): the device E_over slot
// (VIR_OVER), the device hbcoop/hbq block (revHBVirial) and the host rev part (FFWorkspace::calculate of the host
// hybrid: bonded terms, share, host-side E_over / hbcoop / hbq; no backgrounds, tail or CN chain rule) are added.
// Left invalid (SimpleMD stops with "no atomic virial") without the host parts and with the plain-gfnff cation host
// terms, which have no virial path.
template <class Backend>
void GFNFFGpuMethodImpl<Backend>::assembleHybridVirial()
{
  if constexpr (Backend::has_periodic_virial) {   // CUDA only (ROCm: hybrid without the device virial, B1/B2)
    FFWorkspace* ws = m_gfnff->getWorkspace();
    std::vector<double> buf;
    if (!ws || !m_host_ewald_virial_ok || m_cation_hybrid || (m_rev_hybrid && !m_host_rev_virial_ok)
        || !m_gpu_workspace->downloadVirial(buf))
        return;   // virialValid() stays false: SimpleMD reports it
    FFVirialComponents vc = m_host_ewald_vc;   // coulomb, coulomb_bg from the host Ewald part (evaluateEwaldCoulomb)
    auto T = [&](int slot) {
        Eigen::Matrix3d m;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                m(a, b) = buf[9 * slot + 3 * a + b];
        return m;
    };
    vc.bond = T(VIR_BOND);
    vc.angle = T(VIR_ANGLE);
    vc.dihedral = T(VIR_DIHED);
    vc.inversion = T(VIR_INV);
    vc.stors = T(VIR_STORS);
    vc.dispersion = T(VIR_DISP);
    vc.repulsion = T(VIR_REP);
    vc.hbond = T(VIR_HBOND);
    vc.xbond = T(VIR_XBOND);
    vc.batm = T(VIR_BATM);
    vc.atm.setZero();
    vc.cn_bond = T(VIR_CN);
    vc.hb_crossing = m_gfnff->pressureHBCrossing() ? T(VIR_HB_CROSS) : Eigen::Matrix3d::Zero();   // HB-X
    vc.xb_crossing = m_gfnff->pressureHBCrossing() ? T(VIR_XB_CROSS) : Eigen::Matrix3d::Zero();
    vc.cn_dispersion.setZero();
    vc.cn_coulomb.setZero();
    const double e_tail = m_gpu_workspace->energyComponents().disp_tail;
    const double e8 = buf[GFNFF_VIR_TAIL_E8];
    vc.disp_tail = e_tail * Eigen::Matrix3d::Identity();
    vc.tail_lrc.setZero();
    if (m_gfnff->pressureLrc() && e_tail != 0.0)
        vc.tail_lrc = ((3.0 * (e_tail - e8) + 5.0 * e8) / 3.0) * Eigen::Matrix3d::Identity();
    // Merge of Nov 30, 2026: since devel/methods ROCm has the device virial (has_periodic_virial true), so this block is
    // instantiated for HIP too; revHBVirial has no HIP definition and m_rev_hybrid is never set there (has_rev_hybrid
    // false), hence the compile-time gate (Claude Generated).
    if constexpr (Backend::has_rev_hybrid) {
    if (m_rev_hybrid) {   // merge Nov 24, 2026 (revgfnff gpu_box S1): device rev terms, then the host rev part
        if (m_gpu_workspace->overCoordOnDevice())
            vc.over_coord = T(VIR_OVER);
        double c9[9], q9[9];
        if (m_gpu_workspace->revHBVirial(c9, q9))
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    vc.hbcoop(a, b) = c9[3 * a + b];
                    vc.hbq(a, b) = q9[3 * a + b];
                }
        vc += m_host_rev_virial;
    }
    }
    ws->setHybridVirial(vc);
  }
}

template <class Backend>
void GFNFFGpuMethodImpl<Backend>::uploadCellToDevice()
{
    // Claude Generated (Nov 2026, S1): the cell (Bohr, column-major) and its Eigen inverse, as the CPU
    // PBCUtils::makeOrthoCell() derives inv_L (A1); has_pbc false clears a state left by another workspace.
    if (!m_gpu_workspace) return;
    const PBCUtils::CellGeometry& cg = m_gfnff->engineCellBohr();
    if (m_gfnff->hasPBC() && cg.active && (!cg.ortho || cg.reduced)) {
        // Dec 2026 (triclinic stage 4): a skewed or reduced engine cell differs from the user cell; the device works in
        // the reduced basis A_red = A_user M with the host's own inverse (the CPU minimumImageKernel uses the same Ainv).
        // A non-diagonal lattice switches the float pre-filters and the cell lists off (FFWorkspaceGPU::setUnitCell).
        m_gpu_workspace->setUnitCell(cg.A, cg.Ainv, true);
    } else if (m_gfnff->hasPBC()) {
        const Eigen::Matrix3d cell_bohr = m_gfnff->getUnitCellBohr();
        const Eigen::Matrix3d cell_bohr_inv = cell_bohr.inverse();
        m_gpu_workspace->setUnitCell(cell_bohr.data(), cell_bohr_inv.data(), true);
    } else {
        const Eigen::Matrix3d id = Eigen::Matrix3d::Identity();
        m_gpu_workspace->setUnitCell(id.data(), id.data(), false);
    }
}

#endif // USE_CUDA || USE_ROCM
