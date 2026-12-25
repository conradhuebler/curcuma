/*
 * <FFWorkspaceGPU - CUDA-Accelerated GFN-FF Workspace>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): GPU counterpart to FFWorkspace.
 * Accepts a GFNFFParameterSet, uploads interaction lists as SoA to GPU
 * once at construction, then for each step: uploads geometry/charges/CN,
 * launches all CUDA kernels, downloads results.
 *
 * All gradient contributions (including CN chain-rule and dispersion dEdcn)
 * are computed entirely on GPU.  No CPU postprocessing needed.
 *
 * Interface is deliberately CUDA-agnostic so it can be forward-declared
 * from non-CUDA translation units.  All CUDA types are hidden in the Pimpl
 * (FFWorkspaceGPUImpl, defined in ff_workspace_gpu.cu).
 *
 * Claude Generated (Sep 2026): SHARED by the CUDA and the ROCm backend - the Pimpl
 * keeps every runtime type out of this file, so the two copies differed only in the
 * class name.  The ROCm build gets this exact declaration under its hipified names via
 * rocm/ff_workspace_hip.h (FFWorkspaceGPU -> FFWorkspaceHip); the names stay distinct
 * because libcurcuma_cuda.so and libcurcuma_rocm.so are dlopen'd with RTLD_GLOBAL and
 * must not export colliding symbols.  Device implementations: ff_workspace_gpu.cu (nvcc)
 * resp. rocm/gfnff_rocm.hip (hipcc).
 *
 * Minimum compute capability: 6.0 (Pascal) — native double atomicAdd.
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF)
 */

#pragma once

#if defined(USE_CUDA) || defined(USE_ROCM)

#include "src/core/global.h"
#include "../ff_workspace.h"           // FFEnergyComponents, Matrix, Vector, SpMatrix
#include "../gfnff_parameters.h"       // GFNFFParameterSet
#include "../gfnff.h"                  // GFNFF::EEQGPUParams (WP2)

#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// ---------------------------------------------------------------------------
// Forward declaration of CUDA-internal implementation (defined in .cu)
// ---------------------------------------------------------------------------
struct FFWorkspaceGPUImpl;

// ---------------------------------------------------------------------------
// FFWorkspaceGPU — GPU-accelerated GFN-FF energy and gradient
// ---------------------------------------------------------------------------
/**
 * @brief GPU-accelerated drop-in replacement for FFWorkspace (GFN-FF only).
 *
 * Claude Generated (March 2026): GPU version of FFWorkspace for GFN-FF GPU path.
 * All energy terms and gradient contributions run on GPU.
 *
 * Usage:
 *   FFWorkspaceGPU gpu_ws(params, natoms, atom_types);
 *   // Per optimisation step:
 *   gpu_ws.setGeometry(geom);           // Bohr row-major N×3
 *   gpu_ws.setEEQCharges(q);            // N EEQ charges
 *   gpu_ws.setD3CN(cn);                 // N D3 coordination numbers
 *   gpu_ws.computeDC6DCNOnGPU(gw, dgw);  // per-pair dc6/dcn on the device
 *   double E = gpu_ws.calculate(true);
 *   Matrix G = gpu_ws.gradient();       // N×3 Hartree/Bohr
 */
class FFWorkspaceGPU {
public:
    /**
     * @brief Upload GFN-FF parameters to GPU.
     * @param params    Complete GFNFFParameterSet from GFNFF::generateGFNFFParameterSet()
     * @param natoms    Number of atoms
     * @param atom_types Element numbers (1-based, size natoms) for angle/dihedral damping
     * @throws std::runtime_error on CUDA allocation failure or if no CUDA device is available
     */
    explicit FFWorkspaceGPU(const GFNFFParameterSet& params,
                             int natoms,
                             const std::vector<int>& atom_types);

    ~FFWorkspaceGPU();

    // Non-copyable (owns GPU resources)
    FFWorkspaceGPU(const FFWorkspaceGPU&)             = delete;
    FFWorkspaceGPU& operator=(const FFWorkspaceGPU&)  = delete;

    // =========================================================================
    // Per-step state updates
    // =========================================================================

    /// Set current geometry (Bohr, N×3 row-major Eigen matrix)
    /// WP-G (May 2026): explicit GeoGradMatrix (RowMajor) — matches CPU m_geometry_bohr layout
    void setGeometry(const GeoGradMatrix& geom);

    /// Set dynamic EEQ charges (geometry-dependent, size N)
    void setEEQCharges(const Vector& q);
    /// Build the k_coulomb_tiles tile-pair list for the current atom count (Claude Generated, Sep 2026).
    void ensureCoulombTiles();

    /**
     * @brief Split the implicit Coulomb term of ONE molecule over several GPUs (Claude Generated,
     * Sep 2026, docs/MULTI_GPU_GAPS.md F-3). The tile-pair list of k_coulomb_tiles is divided into
     * equal ranges; each helper evaluates its range on its own copy of coordinates/charges and
     * the partial gradient/energy is added on this device. Off for periodic systems.
     * @param helper_devices other devices (not this one); empty = off
     * @param min_atoms      use it only from this many atoms on
     */
    void setCoulombSplitDevices(const std::vector<int>& helper_devices, int min_atoms, bool split_dispersion = true);
    std::string coulombSplitStatus() const;
    bool prepareCoulombSplit();
    void launchCoulombSplit();

    /**
     * @brief Split the D4 dispersion pair list (k_dc6dcn_per_pair + k_dispersion) of ONE molecule
     * over the helper devices of setCoulombSplitDevices() (Claude Generated, Oct 2026). Contiguous
     * pair ranges; every helper keeps its own copy of the pair data, C6 and dC6/dCN of its range
     * (rebuilt when the pair list changes) and returns partial gradient, dE/dCN and energy.
     * Off for periodic systems, below the Coulomb split's atom threshold, and with
     * -gfnff.dev_disp_split=0.
     */
    bool prepareDispSplit();
    void launchDispSplitHelpers(bool gradient);
    void appendDispSplitParts(void* stream);
#ifdef USE_SYCL
    /// Dec 2026 (Claude Generated): start the helper devices on their part of the compact D4 list. Call after computeCN() and
    /// before prepareAndLaunchChargeIndependent(): their input copies would wait for the kernels launched there.
    void launchDispersionHelpersEarly(bool gradient);
#endif
    std::string dispSplitStatus() const;

    /// WP5-A: D2D path — charges already on GPU after GPU Schur complement.
    /// Enqueues a D2D copy on the main workspace stream; no H2D upload happens
    /// in launchChargeDependentAndFinish() for this step.
    /// Caller must ensure d_src is valid (EEQ stream fully synced) before calling.
    void setEEQDeviceCharges(const double* d_src);

    /// Set topology charges (size N — used for BATM kernel)
    void setTopologyCharges(const Vector& q);

    /// Set D3 coordination numbers (size N, for CN-dependent bond r0)
    void setD3CN(const Vector& cn);

    /**
     * @brief Set CN factors needed for Coulomb TERM 1b gradient.
     * @param cn   D3 CN (size N) — stored for k_subtract_qtmp
     * @param cnf  CNF factors for Coulomb TERM 1b (size N)
     */
    void setCNDerivatives(const Vector& cn, const Vector& cnf,
                          const std::vector<SpMatrix>& dcn);

    // =========================================================================
    // GPU CN Computation (Phase 1: GPU migration)
    // Claude Generated (March 2026): Compute CN on GPU
    // =========================================================================

    /**
     * @brief Compute GFN-FF coordination numbers on GPU.
     *
     * Computes CN_raw and CN_final from current geometry and atom types.
     * Replaces CPU CNCalculator::calculateGFNFFCN().
     * Results are downloaded to pinned buffer — use getCNPinnedBuffer()
     * to access the data.  No Eigen allocations (heap-corruption safe).
     *
     * @param atom_types  Atomic numbers (1-based, size N)
     */
    void computeCN(const std::vector<int>& atom_types);

    /**
     * @brief Claude Generated (Nov 2026, TODO #35 GPU addendum): atom numbers the CN kernels read (k_cn_compute,
     * CN pair-list build). Default: the real atom numbers. -gfnff.rev_cation_nonbonded masks its cations to Z 0
     * (GFNFF::cnAtomTypes()), which every CN kernel already skips (no radius, CN 0, no pair). Every other kernel
     * (D4, repulsion, HB) keeps the real atom numbers. Call before the first computeCN().
     */
    void setCNAtomTypes(const std::vector<int>& cn_atom_types);

    /**
     * @brief Finalize deferred CN download after Phase 4 launch (G-P1, Apr 2026).
     * Syncs the main CUDA stream and copies CN_final from pinned buffer to out_cn.
     * Call after prepareAndLaunchChargeIndependent() so the GPU finishes CN during
     * the Phase 4 launch overhead (~0.3ms), eliminating the 4ms sleep penalty.
     * @param out_cn Output vector resized to N doubles (log-transformed CN)
     */
    void finalizeCNForCPU(Vector& out_cn);

    /**
     * @brief Get pointer to pinned CN_final buffer (valid after computeCN()).
     * Caller copies into their pre-allocated Vector via memcpy.
     * @return Pointer to N doubles (log-transformed CN values)
     */
    const double* getCNPinnedBuffer() const { return m_h_cn_final; }

    /**
     * @brief Get pointer to pinned CN_raw buffer (valid after computeCN()).
     * Raw (un-squashed) CN values needed for dlogdcn computation.
     * @return Pointer to N doubles (raw erf-sum CN values)
     */
    const double* getCNRawPinnedBuffer() const { return m_h_cn_raw; }

    /**
     * @brief Get pointer to pinned dlogdcn buffer (valid after computeCN() with gradient=true).
     * dlogdcn is computed on GPU by k_dlogdcn kernel (Apr 2026).
     * @return Pointer to N doubles (logistic derivative)
     */
    const double* getDlogdcnPinnedBuffer() const { return m_h_dlogdcn; }

    /**
     * @brief Check if GPU CN has been computed this step.
     */
    bool hasComputedCN() const { return m_cn_computed; }

    /**
     * @brief Reset CN computed flag (call before new geometry step).
     */
    void resetCNComputed() { m_cn_computed = false; }

    // =========================================================================
    // GPU-only CN chain-rule data (replaces sparse dcn matrices)
    // Claude Generated (March 2026): Full GPU gradient consistency
    // =========================================================================

    /**
     * @brief Set per-atom dlogdcn (logistic squashing factor for CN chain-rule).
     * dlogdcn[i] = exp(cnmax) / (exp(cnmax) + exp(cn_raw[i]))
     * Must be called every step after CN computation.
     * @param dlogdcn  Per-atom squashing factor (size N)
     */
    void setDlogDCN(const Vector& dlogdcn);

    /**
     * @brief Generate CN pair list entirely on GPU (Apr 2026).
     *
     * Two-pass kernel: count valid pairs, allocate buffers, write (i,j,rcov_sum).
     * Replaced the former host O(N^2) pair loop (removed Oct 2026).
     * Coordinates and atom types must already be on GPU.
     */
    void generateCNPairListOnGPU();

    /// Set baseline energy (e0 from parameter set, added to total)
    void setE0(double e0);

    /// Update per-bond HB coordination numbers (for egbond_hb alpha modulation)
    void updateBondHBCN(const std::vector<double>& hb_cn_values);

    /**
     * @brief Re-upload HB alpha (H,B) pair list after dynamic HB re-detection.
     *
     * Claude Generated (Apr 2026): Replaces the HBAlphaSoA built at construction time
     * with updated (H,B) pairs from the new HB list.  Must be called after
     * updateHBonds() when consumeHBXBUpdate() returns true.
     *
     * @param bond_hb_data  New flat BondHBEntry list (from GFNFF::rebuildBondHBData)
     * @param atom_types    Atomic numbers (1-based, size N) for covalent radius lookup
     */
    void updateHBAlphaPairs(const std::vector<BondHBEntry>& bond_hb_data,
                             const std::vector<int>& atom_types);

    /**
     * @brief Re-upload per-bond nr_hb and hb_H_atom arrays after dynamic HB re-detection.
     *
     * Claude Generated (Apr 2026): Overwrites the BondSoA nr_hb and hb_H_atom buffers
     * on the GPU so the k_bonds kernel uses updated HB participation counts.
     * Must be called after updateHBAlphaPairs() when consumeHBXBUpdate() returns true.
     *
     * @param nr_hb       Per-bond HB count (size = bond count)
     * @param hb_H_atom   Per-bond H atom index, -1 if not an HB bond (size = bond count)
     */
    void updateBondHBMetadata(const std::vector<int>& nr_hb,
                               const std::vector<int>& hb_H_atom);

    /// Compute HB CN per-bond entirely on GPU (Apr 2026).
    /// Uses HBAlphaSoA + BondSoA; no CPU loop or H2D upload.
    void computeBondHBCN();

    /**
     * @brief Device-side H-bond detection (Claude Generated, Oct 2026, -gfnff.gpu_hb_detect_on_device)
     *
     * Enumerates the (A, H, B) triples of GFNFF::detectHydrogenBondsNative() on the device from the flat
     * per-atom inputs (GFNFF::prepareHBDetectInputs()), sorts them by key (A*N+H)*N+B and writes the H-bond SoA
     * directly (what updateHBonds() uploads). Case 1 triples have A < B by atom index. The caller must
     * invalidateGraph() afterwards (hbonds.n changed). Needs the current geometry on the device.
     * @param hb_i,hb_j,hb_k  host copies of the triples in list order (rebuildBondHBDataFromTriples())
     * @param hb_case,hb_parent  optional host copies of case type and acceptor parent (verification)
     * @return number of triples
     */
    int detectHBondsOnDevice(const GFNFFHBDetectInputs& in, std::vector<int>& hb_i, std::vector<int>& hb_j,
                             std::vector<int>& hb_k, std::vector<int>* hb_case = nullptr,
                             std::vector<int>* hb_parent = nullptr);

    /// Search route of detectHBondsOnDevice() (Claude Generated, Dec 23, 2026): read-only diagnostics for tests.
    /// Counts since construction; the `last_*` fields describe the most recent call (cells 0: all-pairs search).
    /// Defined in the CUDA build only (ff_workspace_gpu.cu); the ROCm build shares this header and does not define it.
    struct HbSearchStats {
        long calls = 0;                 ///< detectHBondsOnDevice() calls
        long skew_calls = 0;            ///< calls with a skewed cell (fractional cell lists possible)
        long ab_cell_calls = 0;         ///< AB pair search through a cell list (box or skewed)
        long hnb_cell_calls = 0;        ///< hydrogen-neighbour lists through a cell list (box or skewed)
        long hnb_calls = 0;             ///< hydrogen-neighbour lists built at all (periodic fast route)
        int last_ab_cells[3] = { 0, 0, 0 };
        int last_hnb_cells[3] = { 0, 0, 0 };
        int last_n_ab = 0;              ///< AB pairs of the last call
        int last_entries = 0;           ///< triples emitted by the last call
    };
    HbSearchStats hbSearchStats() const;

    /// Re-upload HBond SoA after dynamic re-detection (called after updateHBXBIfNeeded)
    void updateHBonds(const std::vector<GFNFFHydrogenBond>& hbonds,
                      const std::vector<int>& atom_types);

    /// Re-upload XBond SoA after dynamic re-detection
    void updateXBonds(const std::vector<GFNFFHalogenBond>& xbonds,
                      const std::vector<int>& atom_types);

    /**
     * @brief Re-upload the bonded/non-bonded repulsion SoA after a periodic rebuild.
     *
     * Claude Generated (Sep 2026): counterpart to updateHBonds()/updateXBonds() for the
     * repulsion pair lists (see GFNFF::updateNonbondedRepulsionIfNeeded()). RepulsionSoA::n
     * is set from the passed vector's size on every call, so this is resize-aware in both
     * directions (growing or shrinking pair count) without any extra bookkeeping — the
     * underlying CudaBuffer reallocates only when the new count exceeds its current
     * capacity, and the SoA's own `n` (used for every kernel launch bound) always reflects
     * the just-uploaded count.
     */
    void updateRepulsion(const std::vector<GFNFFRepulsion>& bonded_reps,
                          const std::vector<GFNFFRepulsion>& nonbonded_reps);

    /// Claude Generated (Oct 2026): rebuild the NON-bonded repulsion list on the device from the current
    /// device coordinates (replaces updateRepulsion() for that list; the bonded list is unchanged). The
    /// coordinates must be uploaded; the caller invalidates the graph.
    void generateNonbondedRepulsionOnGPU(const GFNFF::RepulsionDeviceInputs& inputs);

    /**
     * @brief Re-upload the D4 dispersion SoA after a skin-triggered rebuild.
     *
     * Claude Generated (Sep 2026): counterpart to updateRepulsion() for the D4 pair list (see
     * GFNFF::updateDispersionPairsIfNeeded()). Besides the pair SoA itself, three pieces of state
     * are sized by the pair count and must follow it: the per-pair dc6dcn device buffers written
     * by k_dc6dcn_per_pair (no host mirror since Oct 2026). The caller must invalidateGraph()
     * afterwards (disp.n changed).
     */
    void updateDispersion(const std::vector<GFNFFDispersion>& pairs);

    /// Claude Generated (Oct 2026): staged upload of rebuilt pair lists (updateDispersion(),
    /// updateRepulsion()): chunked conversion by `threads` host threads into a pinned double
    /// buffer, asynchronous copies. Same device content as the serial upload (enabled = false).
    /// ROCm (Oct 2026): updateRepulsion() only, one pinned block kept across refreshes; `threads`
    /// also sets the host threads of the ROCm HB list pack.
    void setStagedListUpload(bool enabled, int threads)
    {
        m_staged_list_upload = enabled;
        m_host_threads = std::max(1, threads);
    }

    /**
     * @brief Re-upload the explicit Coulomb pair SoA (eeq_distance_cutoff > 0 only).
     *
     * Claude Generated (Sep 2026): see GFNFF::updateCoulombPairsIfNeeded(). The per-atom
     * self-energy parameters are topology-only and are not touched. The caller must
     * invalidateGraph() afterwards (coulomb.n changed).
     */
    void updateCoulombPairs(const std::vector<GFNFFCoulomb>& pairs);

    /**
     * @brief Let k_hbonds store the energy of every hydrogen-bond triple (Claude Generated, Oct 2026).
     *
     * GPU counterpart of FFWorkspace::setRecordHBondEnergies(). On: a device array of one double per
     * triple, written by k_hbonds at each evaluation. Off (default): the kernel gets nullptr and makes
     * no extra memory access. Either switch drops a captured Phase-1 graph, which holds the argument.
     */
    void setRecordHBondEnergies(bool on);
    bool recordsHBondEnergies() const { return m_record_hb_energies; }

    /**
     * @brief Download the per-triple energies of the last evaluation (blocking, only when called).
     *
     * Claude Generated (Oct 2026). Entries are in the order of the list last given to the workspace
     * (constructor or updateHBonds(), i.e. GFNFF::getLastHBonds()); atom indices and case type are
     * read back from the device arrays the kernel used. Returns false and leaves @p out empty when
     * recording is off, nothing was evaluated since it was switched on or since the list changed,
     * the HB term is disabled, or the list is empty.
     */
    bool downloadHBondEnergies(std::vector<GFNFFHBondEnergy>& out);

    /// Get last uploaded HBond list (for CPU vs GPU comparison debugging)
    const std::vector<GFNFFHydrogenBond>& getLastHBonds() const { return m_last_hbonds; }

    /// Get last uploaded XBond list (for CPU vs GPU comparison debugging)
    const std::vector<GFNFFHalogenBond>& getLastXBonds() const { return m_last_xbonds; }

    /**
     * @brief Provide Coulomb self-energy parameters (size N each).
     *
     * Called automatically from constructor if GFNFFParameterSet contains
     * Coulomb data.  Can be overridden by GFNFF::Calculation().
     */
    void setCoulombSelfEnergyParams(const Vector& chi_base, const Vector& gam,
                                     const Vector& alp,
                                     const Vector& chi_static);

    // =========================================================================
    // Phase 2: GPU dc6dcn per-pair computation (Claude Generated March 2026)
    // =========================================================================

    /**
     * @brief Upload C6 reference table and element refn counts (one-time at init).
     * @param c6_flat  Flat C6 reference array [MAX_ELEM² × MAX_REF²]
     * @param refn     Number of reference states per element [MAX_ELEM]
     */
    void uploadC6ReferenceTable(const std::vector<double>& c6_flat,
                                 const std::vector<int>& refn);

    /**
     * @brief Upload Gaussian weights + derivatives and compute dc6dcn per pair on GPU.
     * Replaces the CPU computeDC6DCN() O(N²) matrix and its per-pair host extraction.
     * @param gw   Nested [N][nref] Gaussian weights (will be flattened to [N×MAX_REF])
     * @param dgw  Nested [N][nref] weight derivatives
     */
    void computeDC6DCNOnGPU(const std::vector<std::vector<double>>& gw,
                             const std::vector<std::vector<double>>& dgw);

    /**
     * @brief Upload reference CN values (one-time at init).
     * @param refcn  Nested [MAX_ELEM][nref] reference CN values
     */
    void uploadRefCN(const std::vector<std::vector<double>>& refcn);

    /**
     * @brief Compute Gaussian weights + dc6dcn entirely on GPU (Phase 6).
     * Replaces: CPU precomputeGaussianWeights() + computeGaussianWeightDerivatives()
     * + computeDC6DCNOnGPU(). CN values must be on GPU (from computeCN() or setD3CN()).
     * @param use_cn_final If true, read CN from d_cn_final (current step, written by computeCN).
     *                     If false (default), read from d_cn (updated in prepareAndLaunch).
     *                     Set use_cn_final=true to call BEFORE prepareAndLaunchChargeIndependent()
     *                     so dc6dcn is ready for Phase 1 dispersion overlap with EEQ.
     */
    void computeGaussianWeightsOnGPU(bool use_cn_final = false);

    /**
     * @brief WP-A (Jun 2026): build the D4 dispersion pair list on the device.
     *
     * Two-pass (count + build) replacement for the host
     * D4ParameterGenerator::GenerateDispersionPairsNative O(N²) loop and the
     * per-build H2D upload of the pair arrays. Enumerates i<j within
     * cutoff_bohr, then fills the DispersionSoA (idx + C6 contraction + r4r2ij
     * + R0² + zetac6 + r_cut) entirely on the GPU. Requires CN + gw already on
     * the device (the caller runs computeCN + computeGaussianWeightsOnGPU first)
     * and the C6 reference table uploaded (uploadC6ReferenceTable).
     *
     * Opt-in (gated by -gfnff.gpu_disp_pairs_on_device); the host build path
     * stays the default. Bit-identical to the host list up to the FP-order of
     * the device gw vs host gw (~1e-14 per pair).
     *
     * @param gw_flat      [N*D4_MAX_REF] host Gaussian weights (D4ParameterGenerator::
     *                     getGaussianWeights, flattened atom*MAX_REF+ref, zero-padded)
     * @param sqrtzr4r2    [118] sqrt(Z·r4/r2) per element (D4ParameterGenerator::getSqrtZr4r2)
     * @param topo_charges [N]   Phase-1 topology charges (for zetac6)
     * @param a1,a2        GFN-FF D4 BJ damping params (0.58 / 4.80)
     * @param cutoff_bohr  pair distance cutoff (60.0, matching the host)
     */
    void generateDispersionPairListOnGPU(const std::vector<double>& gw_flat,
                                         const std::vector<double>& sqrtzr4r2,
                                         const std::vector<double>& topo_charges,
                                         double a1, double a2, double cutoff_bohr,
                                         double r_cut_eval_bohr = 50.0);   ///< S1: per-pair evaluation radius (GFNFF::dispersionRadiiBohr().eval)

    /**
     * @brief Device buffers of the workspace as (name, bytes) pairs, for the VRAM report of the GPU wrapper.
     *
     * Claude Generated (Dec 2026): bookkeeping only (CudaBuffer element counts times element size). The per-pair
     * D4 arrays are listed one by one (64 B per pair together), the other lists as groups.
     * @param out appended to; one entry per buffer or group
     */
    void deviceMemoryReport(std::vector<std::pair<std::string, std::size_t>>& out) const;

    /**
     * @brief Claude Generated (Nov 2026, S1): homogeneous long-range D4 tail beyond the evaluation radius
     * (WP-PERIODIC-NONBONDED A3c, D4ParameterGenerator::homogeneousDispersionTail()) evaluated on the device from the
     * current Gaussian weights; energy into FFEnergyComponents::disp_tail, dE/dCN into the CN chain rule.
     * @param active     false clears the tail (no kernel, disp_tail 0)
     * @param rc_bohr    evaluation radius of the pair term (< L_min/2)
     * @param volume_bohr3 cell volume
     * @param zeta_atom  [N] charge scaling zeta_i of the pair-list build (D4ParameterGenerator::atomZeta())
     * @param atom_types [N] element numbers
     * @param sqrtzr4r2  [118] sqrt(Z r4/r2) per element (D4ParameterGenerator::getSqrtZr4r2)
     * @param refn       per element number of references (D4ParameterGenerator::getRefN())
     */
    void setDispersionTail(bool active, double rc_bohr, double volume_bohr3,
                           const std::vector<double>& zeta_atom, const std::vector<int>& atom_types,
                           const std::vector<double>& sqrtzr4r2, const std::vector<int>& refn);

    // =========================================================================
    // Term enable flags (match FFWorkspace API)
    // =========================================================================

    void setDispersionEnabled(bool v);
    /// Claude Generated (Sep 2026): let k_dc6dcn_per_pair also rewrite the per-pair C6 from the
    /// current-step Gaussian weights (GFN-FF `dispersion_c6_update`, see the CPU 'Stale-CN fix B' block in GFNFF prepareCNAndEEQ).
    void setDispersionC6Update(bool v) { m_disp_c6_update = v; }
    void setHBondEnabled(bool v);
    void setRepulsionEnabled(bool v);
    void setCoulombEnabled(bool v);
    /// Claude Generated (Nov 2026, S2): false = skip the device Coulomb PAIR kernels (k_coulomb_tiles / _implicit /
    /// k_coulomb) only; the self term and TERM 1b (k_coulomb_postprocess) stay. The GPU hybrid with a cell then adds
    /// the host Ewald pair energy and gradient (FFWorkspace::evaluateEwaldCoulomb). Default true.
    void setCoulombPairOnDevice(bool v) { m_coulomb_pair_on_device = v; }

    /// Claude Generated (Nov 2026, revgfnff GPU hybrid, docs/REV_GFNFF_GPU.md): false = the five bonded kernels (bonds,
    /// angles, dihedrals, inversions, sTors) and the HB-alpha chain rule are not launched; the host workspace adds them
    /// (FFWorkspace::setHostHybridTerms). Set before the first step (the phase-1 graph is captured with it).
    void setBondedOnDevice(bool v) { m_bonded_on_device = v; }
    bool bondedOnDevice() const { return m_bonded_on_device; }
    /// Claude Generated (Nov 2026, revgfnff GPU hybrid): per-atom dE/dCN [N] (Eh) of the host-evaluated bond term, uploaded
    /// on the main stream now and added to the device dE/dCN of the next launchChargeDependentAndFinish() right after its
    /// fixed-point conversion, i.e. before the Coulomb TERM 1b post-process and the CN chain rule read it. Active only
    /// with bondedOnDevice() false; pass zeros for an energy-only step.
    void setHostDEdcn(const Vector& dEdcn);
    /// Claude Generated (Nov 2026, revgfnff GPU hybrid M3, docs/REV_GFNFF_GPU.md section 6): evaluate the repulsion blend
    /// of the rev-gfnff pairs on the device (k_repulsion_blend). rcov/fat [N] are RevSettings::rcov/fat, the switch
    /// centres/widths bo4_* (bonded list) and bo5_* (non-bonded list). The pair flags and second parameter sets come with
    /// the repulsion lists (GFNFFRepulsion::blend). Call once before the first step (phase-1 graph). CUDA only: the HIP
    /// workspace shares this header but has no definition (the call sits behind Backend::has_rev_hybrid).
    void setRepulsionBlend(const std::vector<double>& rcov, const std::vector<double>& fat,
                           double bo4_center, double bo4_width, double bo5_center, double bo5_width);
    bool repulsionBlendOnDevice() const { return m_rep_blend_on; }
    /// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M4, docs/REV_GFNFF_GPU.md section 9): evaluate hb_coop_term and
    /// hb_qassist on the device (k_rev_hb_triples, k_rev_hbcoop_pairs; components hbcoop/hbq of energyComponents() and
    /// deviceVirial()). Parameters as the host workspace's; call once before the first step, then upload the candidates
    /// of every host H-bond list (uploadRevHBCandidates) before the step that uses it. CUDA only (Backend::has_rev_hybrid).
    void setRevHBTerms(const FFWorkspace::HBCoopParams& coop, const FFWorkspace::HBQAssistParams& hbq);
    void uploadRevHBCandidates(const FFWorkspace::RevHBCandidates& c);
    bool revHBTermsOnDevice() const { return m_rev_hb_on; }
    /// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M2, docs/REV_GFNFF_GPU.md section 9): evaluate the
    /// over-coordination energy E_over = sum_i p_i sp(s_i - val_i - shift)^2 on the device (k_rev_over_*), statement for
    /// statement FFWorkspace::calcOverCoordination: bond-order sums over the blend pairs of both repulsion lists (b2
    /// switch, R = bo2_center (rcov_i + rcov_j) fat_i fat_j, times GFNFFRepulsion::bo_mult), per-atom softplus, pair
    /// gradient and virial (group VG_OVER); with partner_weight the rev_over_partner_weight chain (g_j, A_m). Needs
    /// setRepulsionBlend() first (rcov/fat on the device); over_p [N] in Eh. No CN dependence, so nothing crosses the
    /// dE/dCN seam. Call once before the first step. CUDA only (behind Backend::has_rev_hybrid, as setRepulsionBlend).
    void setOverCoordination(const std::vector<double>& over_p, double bo2_center, double bo2_width,
                             double over_k, double over_shift, bool partner_weight, double share_min_width);
    /// Claude Generated (Nov 17, 2026, M2): the valence val_i [N] of this step (FFWorkspace::overCoordinationValence);
    /// uploaded only when it differs from the last upload. Call before prepareAndLaunchChargeIndependent().
    void setOverCoordValence(const std::vector<double>& val_i);
    bool overCoordOnDevice() const { return m_over_on; }
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): atomic virial of the device terms with a cell. On: the
    /// gradient calls launch the VIR instantiations of the multi-atom kernels and the *_virial pair kernels into
    /// GFNFF_VIR_BUFFER fixed-point slots (gfnff_kernels.cuh); the CUDA graphs are not used. Off (default): the
    /// launches and every kernel are those of before. Toggling invalidates the captured graphs.
    void setWantVirial(bool v);
    /// After a gradient step with the virial on: the GFNFF_VIR_BUFFER values in Eh (synchronous copy). False when
    /// the last step carried no virial.
    bool downloadVirial(std::vector<double>& out);
    /// Claude Generated (merge of devel/methods into revgfnff, Nov 24, 2026): virial of the revgfnff M4 device terms
    /// hbcoop and hbq (row-major Xi_ab, Eh) from their own slot block, as downloaded with the last step; false when the
    /// terms are not on the device. Valid only after a gradient step with the virial and a cell (else zeros).
    bool revHBVirial(double* hbcoop9, double* hbq9) const;
    /// HB-X (Claude Generated, Nov 2026): crossing estimator of the HB/XB search radii into the slots VIR_HB_CROSS /
    /// VIR_XB_CROSS (same estimator as FFWorkspace::setHBCrossing, derivation there). Only with the virial and a cell;
    /// off: the VIR kernels get a null slot and add nothing.
    void setHBCrossing(bool on, double shell, double hb_thr1, double hb_thr2, double xb_thr2)
    {
        m_hb_cross_on = on && shell > 0.0 && shell < 1.0;
        m_hb_cross_h0 = (1.0 - shell) * (1.0 - shell);
        m_hb_cross_thr1 = hb_thr1;
        m_hb_cross_thr2 = hb_thr2;
        m_xb_cross_thr2 = xb_thr2;
    }

    /// Claude Generated (April 2026): Set unit cell for PBC minimum image convention.
    /// cell_bohr: 3×3 matrix (column-major, in Bohr). Uploads to GPU constant memory.
    /// S1 (Nov 2026): the constant symbols are per device and process-wide, so the call is made before every
    /// use (set-up and each step, also with has_pbc false); unchanged values are not re-uploaded.
    void setUnitCell(const double* cell_bohr_9, const double* cell_bohr_inv_9, bool has_pbc);

    /// Set verbosity for diagnostic snapshot downloads (only >= 3 triggers snapshot D2H)
    void setVerbosity(int v) { m_verbosity = v; }

    /// Enable/disable FP32 mixed precision for repulsion, BATM, and XBonds kernels. Default: off (FP64).
    /// INACTIVE (2026-12-05): no caller in src/, the *_mixed kernels never run; switch: none (K15, TODO.md section 7).
    void setMixedPrecision(bool enable);

    /// G3a (Apr 2026): Set fixed GPU kernel block size (0 = adaptive default).
    /// Valid: 0, 32, 64, 128, 256, 512. 0 uses adaptive logic (32/128/256/512).
    /// 512 maximizes occupancy but may be slower for small systems.
    void setBlockSize(int block_size) { m_block_size = block_size; }
    int getBlockSize() const { return m_block_size; }

    /// Task #10 (Jun 2026): cutoff factor for the CN-derivative pair list
    /// (cutoff = factor * (rcov_i + rcov_j)). Default 2.5; larger widens toward the
    /// CPU 40 Bohr reach. Read from the gpu_cn_pair_cutoff_factor PARAM.
    void setCNPairCutoffFactor(double f) { m_cn_pair_cutoff_factor = f; }
    double getCNPairCutoffFactor() const { return m_cn_pair_cutoff_factor; }

    /// K1 (Oct 2026, Claude Generated): Verlet skin of the CN pair list in Bohr. The list
    /// holds pairs with r < factor*(rcov_i+rcov_j) + 2*skin; 0 reproduces the legacy list.
    void setCNPairSkin(double skin_bohr) { m_cn_pair_skin_bohr = skin_bohr > 0.0 ? skin_bohr : 0.0; }
    double getCNPairSkin() const { return m_cn_pair_skin_bohr; }

    /// A16 (Nov 2026, Claude Generated): CN range of the CPU reference model. Pairs with
    /// r^2 > r2_max are left out of the device CN, its chain rule and its virial (CUDA only;
    /// ROCm does not read it). The caller passes nextafter(cn_cutoff_bohr^2, 0), the strict
    /// r^2 < rc^2 test of CNCalculator::calculateGFNFFCNWithNeighbors, or with
    /// cn_cutoff_bohr = 0 the threshold cnthr(cn_accuracy) of CNCalculator::calculateGFNFFCN.
    void setCNCutoffR2Max(double r2_max) { m_cn_r2_max = r2_max; }

    /// L1 (Nov 2026, Claude Generated): periodic list rebuilds by the faster routes with identical lists
    /// (gfnff list_fast_rebuild; false = the former kernels). CUDA and ROCm (ROCm since Nov 24, 2026).
    void setListFastRebuild(bool on) { m_list_fast_rebuild = on; }
    /// Dec 2026: FP32 per-pair arithmetic of the compact D4 kernel (gfnff gpu_d4_fp32). CUDA only.
    void setD4PairFP32(bool on);
    double cnCutoffR2Max() const { return m_cn_r2_max; }

    /// K1 (Oct 2026, Claude Generated): true when an atom moved more than max_disp_bohr since
    /// the last generateCNPairListOnGPU() (own reference geometry, set by every build).
    bool cnPairListStale(double max_disp_bohr);

    /// Number of CN pair-list builds since construction (diagnostics).
    long cnPairListBuilds() const { return m_cn_pair_builds; }

    // =========================================================================
    // GPU Topology Displacement Check (Claude Generated March 2026)
    // =========================================================================

    /**
     * @brief Check if any atom moved more than threshold (Bohr) from reference geometry.
     *
     * Uses flag-based GPU kernel: each thread checks one atom, atomicOr sets flag
     * if any atom exceeds squared threshold. Single int D2H transfer.
     *
     * @param threshold  Maximum allowed displacement in Bohr (0.5 for topology)
     * @return true if any atom exceeded the threshold
     */
    bool checkDisplacement(double threshold);

    /// Copy current coords SoA to ref_coords SoA (device-to-device, call after topology update)
    void updateReferenceGeometry();

    // =========================================================================
    // Main calculation
    // =========================================================================

    /**
     * @brief Run all GPU kernels and return total energy (Hartree).
     *
     * Execution order:
     *   1. Zero d_energy / d_grad / d_dEdcn on GPU
     *   2. Upload: charges, CN, topology charges
     *   3. k_dispersion (energy + gradient + dEdcn), k_repulsion (×2), k_coulomb
     *   4. k_bonds (energy + gradient + dEdcn), k_angles, k_dihedrals, k_inversions
     *   5. k_storsions, k_batm, k_atm, k_xbonds, k_hbonds
     *   6. k_coulomb_self (energy only)
     *   7. k_subtract_qtmp + k_cn_chainrule (gradient postprocess)
     *   8. Download energy scalars + gradient matrix
     *   9. Return E_total + e0
     *
     * @param gradient  If true compute gradient (N×3 Hartree/Bohr)
     * @return Total GFN-FF energy in Hartree
     */
    double calculate(bool gradient);

    // =========================================================================
    // Phase 3: Split calculation for CPU/GPU overlap (Claude Generated March 2026)
    //
    // Architecture: Allows the O(N³) EEQ solver on CPU to run in parallel with
    // charge-independent GPU kernels. Only k_coulomb, k_coulomb_self, and
    // k_subtract_qtmp require EEQ charges — everything else can fire immediately.
    //
    // Usage (in gfnff_gpu_method.cpp):
    //   gpu->setGeometry(geom);
    //   gpu->computeCN(atom_types);
    //   gpu->setD3CN(cn);
    //   gpu->prepareAndLaunchChargeIndependent(gradient);  // fire-and-forget
    //   // ... CPU EEQ runs here in parallel ...
    //   gpu->setEEQCharges(charges);
    //   energy = gpu->launchChargeDependentAndFinish(gradient);
    // =========================================================================

    /**
     * @brief Zero accumulators, upload CN/geometry, launch all charge-independent kernels.
     *
     * Launches on 3 streams: dispersion+repulsion (sA), bonds+angles+dihedrals+
     * inversions+storsions+hb_alpha (sB), batm+atm+xbonds+hbonds (sC).
     * Does NOT upload or use EEQ charges. Returns immediately (non-blocking).
     *
     * @param gradient  If true, kernels compute gradient contributions
     */
    void prepareAndLaunchChargeIndependent(bool gradient);

    /**
     * @brief Upload EEQ charges, launch charge-dependent kernels, download results.
     *
     * Waits for charge-independent kernels to complete (via stream events),
     * then launches k_coulomb, k_coulomb_self, k_subtract_qtmp, k_cn_chainrule.
     * Downloads energy and gradient. Blocking call.
     *
     * @param gradient  If true, compute and download gradient
     * @return Total GFN-FF energy in Hartree
     */
    double launchChargeDependentAndFinish(bool gradient);

    /// Claude Generated (June 2026): OPT-IN device-resident HB charges (default OFF —
    /// enable with -gfnff.dev_gpu_resident_hbq=1). Gathers the live per-atom EEQ charges
    /// into the HB SoA q arrays for the NEXT step's HB term. Default-off because the
    /// reference + CPU freeze the HB charges at topology build, so the GPU's frozen HB
    /// charges already match and live charges make MD diverge (verified). Call post-step
    /// (impl.stream idle, d_charges final) → no graph/stream hazard.
    void refreshHBChargesFromDevice();

    // =========================================================================
    // Results
    // =========================================================================

    const Matrix&             gradient()         const;
    const FFEnergyComponents& energyComponents() const;

    // Claude Generated (May 2026): Per-kernel GPU timing in ms (collected via CUDA events).
    // -1 = not measured this step (e.g., timing disabled). All times are individual-kernel
    // execution times measured between cudaEventRecord pairs on the same stream.
    const FFTermTimings& kernelTimings() const { return m_kernel_timings; }
    void setRecordKernelTimings(bool v) { m_record_kernel_timings = v; }

    // dEdcn totals (for external CN chain-rule, if needed)
    const Vector& dEdcnTotal() const;

    /// Gradient before CN chain-rule (for diagnostic comparison)
    const Matrix& gradientBeforeCN() const { return m_grad_before_cn; }

    // =========================================================================
    // Diagnostics
    // =========================================================================

    /// Number of dispersion pairs uploaded to GPU
    int dispersionCount() const;

    /// Number of bond pairs uploaded to GPU
    int bondCount() const;
    /// Claude Generated (Nov 2026, S1): number of H-bond triples currently on the device (host or device detection).
    int hbondCount() const;

    /// DEPRECATED: use getDeviceXPtr/YPtr/ZPtr() instead.
    /// Returns nullptr — coords are now in SoA layout (Phase 10, March 2026).
    const double* getDeviceCoordsPtr() const;

    /// Device pointer to x-coordinate array [N] (Bohr, SoA).
    /// Claude Generated (Phase 10, March 2026): SoA for coalesced warp reads.
    const double* getDeviceXPtr() const;
    const double* getDeviceYPtr() const;
    const double* getDeviceZPtr() const;

    /// Synchronize main stream to ensure all prior uploads (coords, CN) are visible.
    /// Claude Generated (March 2026): Required before cross-stream reads (e.g. EEQSolverGPU).
    void synchronizeMainStream();

    /**
     * K3 (Oct 2026, Claude Generated): record an event on the main stream once the inputs of the
     * device EEQ solve are written (coordinates from setGeometry(), rhs_atoms from k_build_eeq_rhs
     * in Phase 1). Call after prepareAndLaunchChargeIndependent() and BEFORE the D4 Gaussian weights
     * / dc6dcn are enqueued, so a solver stream that waits on eeqInputsReadyEvent() runs in parallel
     * to dc6dcn and the Phase-1 worker streams instead of behind them (the solver's legacy-stream
     * barrier waits for every blocking stream).
     */
    void recordEEQInputsReady();
    /// cudaEvent_t of recordEEQInputsReady() as void* (keeps CUDA types out of host headers).
    void* eeqInputsReadyEvent() const;

    /**
     * K2 (Oct 2026, Claude Generated): launch the gradient-mode k_dispersion on the pairwise stream
     * right after dc6dcn instead of in Phase 2. k_dispersion reads only geometry, the dispersion SoA
     * (C6 refreshed by k_dc6dcn_per_pair, zetac6 from the Phase-1 topology charges baked in at
     * pair-list build) and dc6dcn; it never reads the Phase-2 EEQ charges. It accumulates into
     * d_grad, d_dEdcn and the E_DISP slot with atomicAdd, as before. Call after
     * computeGaussianWeightsOnGPU(false). Returns false (and Phase 2 launches it as before) in the
     * single-stream debug mode or when dispersion is off.
     */
    bool launchDispersionGradientEarly();

    // =========================================================================
    // WP2: GPU-side EEQ topology parameters (Claude Generated May 2026)
    // =========================================================================

    /// Upload topology-constant EEQ parameters to GPU (once per topology build).
    /// Enables k_build_eeq_rhs to construct rhs_atoms[i] entirely on GPU each step.
    /// Call after InitialiseMolecule() and after each full topology recalculation.
    void uploadEEQTopologyParams(const GFNFF::EEQGPUParams& params);

    /// Returns true if uploadEEQTopologyParams() has been called at least once.
    bool isEEQTopoValid() const;

    /// Device pointer to EEQ RHS vector [N] (valid after k_build_eeq_rhs ran).
    const double* getDeviceRHSPtr() const;
    /// Device pointer to EEQ fragment target charges [nfrag] (topology-constant).
    const double* getDeviceRHSConstraintsPtr() const;
    /// Device pointer to alpha_corrected [N] (topology-constant).
    const double* getDeviceAlphaPtr() const;
    /// Device pointer to gam_corrected [N] (topology-constant).
    const double* getDeviceGamPtr() const;

    /// Invalidate the CUDA Graph — call whenever any SoA topology changes
    /// (full topology recalculation, HB/XB re-detection, or any n-value change).
    /// The next prepareAndLaunchChargeIndependent() call will re-capture the graph.
    /// Claude Generated (Phase 8, March 2026).
    /// INACTIVE (2026-12-05): capture is gated off on both backends (F6), so this only resets null handles.
    void invalidateGraph();

    /// WP5-C (May 2026): Return the GPU-side dc6dcn skip flag from the previous step.
    /// True if max|ΔCN| < 0.01 between the last two steps, meaning dc6dcn recomputation
    /// can be skipped. Always false on the first step or after topology invalidation.
    /// WP-S1 (May 2026): also true when m_frozen_cn is set by the static-mode override.
    bool shouldSkipDc6dcn() const { return m_frozen_cn || m_dc6dcn_skip_pending; }

    /// Static-Mode (WP-S1, May 2026): freeze CN / charge recomputation across MD steps.
    /// Device buffers (d_cn_final, gw, dgw, dc6dcn_ij/ji, d_charges) remain valid from the
    /// previous step; kernel launches that would overwrite them are skipped.
    void setStaticFlags(bool frozen_cn, bool frozen_charges) {
        m_frozen_cn = frozen_cn;
        m_frozen_charges = frozen_charges;
    }
    /// `-gfnff.farfield_shortcut` for the Coulomb kernels (device constant of gfnff_kernels.cu, process-wide per device).
    /// Claude Generated (Dec 19, 2026).
    void setFarfieldShortcut(bool on);
    bool frozenCN() const { return m_frozen_cn; }
    bool frozenCharges() const { return m_frozen_charges; }

    /// Claude Generated (Oct 2026): gfnff.cn_zero_guard on the device - k_coulomb_postprocess sets the TERM 1b
    /// chain-rule term to 0 for CN_i == 0.0 exactly, like FFWorkspace::setCnZeroGuard on the CPU. Set before the
    /// first step (a captured CUDA graph keeps the value it was captured with).
    void setCnZeroGuard(bool v) { m_cn_zero_guard = v; }
    bool cnZeroGuard() const { return m_cn_zero_guard; }

private:
    std::unique_ptr<FFWorkspaceGPUImpl> m_impl;

    // CPU-side per-step state
    int     m_natoms = 0;
    double  m_e0     = 0.0;

    // Coulomb self-energy parameters (O(N), extracted at init)
    Vector  m_coul_chi_base, m_coul_gam, m_coul_alp, m_coul_chi_static;

    // CN state for GPU upload and k_subtract_qtmp (Coulomb TERM 1b)
    // WP5-B (May 2026): m_cnf removed — CNF lives on GPU as impl.d_coul_cnf
    // (topology-constant). m_cn kept for legacy setD3CN() compatibility.
    Vector  m_cn;

    // GPU CN computation state
    // NOTE: No Eigen Vectors here — heap-corruption-safe.  CN data lives in pinned buffer only.
    double* m_h_cn_final = nullptr; ///< [N] pinned staging buffer for CN_final download
    double* m_h_cn_raw   = nullptr; ///< [N] pinned staging buffer for CN_raw download
    double* m_h_dlogdcn  = nullptr; ///< [N] pinned staging buffer for dlogdcn download (Apr 2026)
    bool    m_cn_computed = false; ///< GPU CN computed this step?
    std::vector<int> m_atom_types_cached; ///< Cached atom types for GPU CN

    // GPU CN chain-rule state (replaces sparse dcn matrices)
    Vector m_dlogdcn;                       ///< [N] logistic squashing factor
    bool                m_cn_pairs_on_gpu = false; ///< Whether CN pairs uploaded to GPU
    double              m_kn = -7.5;        ///< CN exponential decay constant

    // Dynamic per-step state
    Vector  m_eeq_charges;
    Vector  m_topology_charges;
    bool    m_device_charges_ready = false;  ///< WP5-A: set by setEEQDeviceCharges(), skips H2D upload
    int     m_sm_count             = 0;      ///< K2 (Oct 2026): SMs of the device, grid of the early dispersion
    bool    m_disp_grad_launched   = false;  ///< K2 (Oct 2026): k_dispersion already enqueued this step

    // WP5-C (May 2026): GPU-side D4 dc6dcn skip-check state
    bool    m_dc6dcn_skip_pending = false;   ///< skip flag from previous step (read in current step)

    // WP-S1 (May 2026): static-mode overrides — when set, GPU kernels for CN/dgw/dc6dcn
    // and EEQ-charge upload are skipped (device buffers retain previous-step values).
    bool    m_frozen_cn = false;
    bool    m_frozen_charges = false;
    bool    m_cn_zero_guard = false;   ///< gfnff.cn_zero_guard (Oct 2026), default = reference TERM 1b

    // Last uploaded HB/XB bond lists (for CPU vs GPU comparison debugging)
    std::vector<GFNFFHydrogenBond> m_last_hbonds;
    std::vector<GFNFFHalogenBond> m_last_xbonds;

    // Per-triple HB energies (setRecordHBondEnergies(), Claude Generated Oct 2026)
    bool m_record_hb_energies = false;  ///< k_hbonds gets the device array instead of nullptr
    bool m_hb_energy_valid    = false;  ///< the array holds the current list's values (set at each launch)

    // Staged pair-list upload (setStagedListUpload(), Oct 2026)
    bool m_staged_list_upload = false;
    int  m_host_threads = 1;

    // ROCm only (rocm/gfnff_rocm.hip; the CUDA source does not touch them since Oct 2026):
    // host D4 pair indices for the ROCm gather-CSR rebuild, and the ROCm dc6dcn staging
    // vectors, still filled there. Kept because the HIP source cannot be compiled here.
    std::vector<int> m_disp_idx_i_host;
    std::vector<int> m_disp_idx_j_host;
    std::vector<double> m_h_dc6dcn_ij;
    std::vector<double> m_h_dc6dcn_ji;

    // Phase 2: GPU dc6dcn staging buffers (pre-allocated, reused per step)
    std::vector<double> m_h_gw_flat;   ///< [N * MAX_REF] flattened Gaussian weights
    std::vector<double> m_h_dgw_flat;  ///< [N * MAX_REF] flattened weight derivatives
    static constexpr int D4_MAX_REF = 7;

    // Term enable flags
    bool m_dispersion_enabled = true;
    bool m_disp_helpers_launched = false;  ///< Oct 2026: helper devices hold this step's dispersion pairs (launchDispSplitHelpers)
    bool m_disp_c6_update = true;   ///< Claude Generated (Sep 2026): per-step C6 refresh in k_dc6dcn_per_pair
    bool m_hbond_enabled      = true;
    bool m_repulsion_enabled  = true;
    bool m_coulomb_enabled    = true;
    bool m_want_virial = false;             ///< A1 (Nov 2026): device virial requested (setWantVirial)
    bool m_hb_cross_on = false;             ///< HB-X (Nov 2026): setHBCrossing
    double m_hb_cross_h0 = 1.0, m_hb_cross_thr1 = 0.0, m_hb_cross_thr2 = 0.0, m_xb_cross_thr2 = 0.0;
    bool m_virial_ready = false;            ///< A1: the last launchChargeDependentAndFinish(true) filled d_virial
    bool m_coulomb_pair_on_device = true;   ///< S2 (Nov 2026): device pair Coulomb; false in the periodic hybrid (host Ewald)
    bool m_bonded_on_device   = true;   ///< Nov 2026: false in the revgfnff hybrid (host bonded terms, setBondedOnDevice)
    bool m_rep_blend_on       = false;  ///< Nov 2026 (M3): rev-gfnff repulsion blend on the device (setRepulsionBlend)
    bool m_rev_hb_on          = false;  ///< Nov 17, 2026 (M4): hbcoop/hbq on the device (setRevHBTerms)
    double m_rep_bo4_center = 0.0, m_rep_bo4_width = 0.0, m_rep_bo5_center = 0.0, m_rep_bo5_width = 0.0;
    // Nov 17, 2026 (M2): rev-gfnff E_over on the device (setOverCoordination)
    bool   m_over_on = false;
    bool   m_over_pw = false;   ///< rev_over_partner_weight
    double m_over_center = 0.0, m_over_width = 0.0, m_over_k = 0.0, m_over_shift = 0.0, m_over_a = 1e-6;
    std::vector<double> m_over_val_host;   ///< last uploaded val_i (setOverCoordValence)
    /// Nov 17, 2026 (M2): enqueue the E_over kernels on stream s (prepareAndLaunchChargeIndependent)
    void launchOverCoordination(bool gradient, void* stream, double* vir_over);   ///< vir_over: VIR_OVER slot or nullptr
    int  m_verbosity          = 0;

    // G3a (Apr 2026): GPU kernel block size override (0 = adaptive default)
    int  m_block_size         = 0;

    // Task #10 (Jun 2026): CN-derivative pair-list cutoff factor (× rcov sum)
    double m_cn_pair_cutoff_factor = 2.5;
    double m_cn_pair_skin_bohr = 0.0;   ///< K1 (Oct 2026): pair-list skin, 0 = legacy
    bool m_list_fast_rebuild = true;     ///< L1 (Nov 2026): see setListFastRebuild
    double m_cn_r2_max = 900.0;          ///< A16 (Nov 2026): CN range r^2 (Bohr^2), set by setCNCutoffR2Max
    long   m_cn_pair_builds = 0;        ///< K1 (Oct 2026): build counter

    // Pre-allocated pinned staging buffers for async DMA transfers.
    // Claude Generated (March 2026): Pinned memory enables true async H2D/D2H via
    // cudaMemcpyAsync without CPU page-fault overhead. This is the primary per-step
    // performance optimization for iterative MD/Opt workloads.
    // Allocated via cudaMallocHost in constructor, freed via cudaFreeHost in destructor.
    double* m_h_x = nullptr;   ///< [N] pinned staging x-coords for geometry upload
    double* m_h_y = nullptr;   ///< [N] pinned staging y-coords for geometry upload
    double* m_h_z = nullptr;   ///< [N] pinned staging z-coords for geometry upload
    double* m_h_grad   = nullptr;   ///< [3*N] pinned staging for gradient download
    double* m_h_dEdcn_snap = nullptr; ///< [N] pinned staging for dEdcn snapshot download
    double* m_h_grad_snap  = nullptr; ///< [3*N] pinned staging for pre-CN grad snapshot
    // Per-kernel diagnostic pinned buffers (Claude Generated April 2026)
    double* m_h_grad_after_sA     = nullptr; ///< [3*N] grad after stream A (repulsion)
    double* m_h_grad_after_bonds  = nullptr; ///< [3*N] grad after k_bonds
    double* m_h_grad_after_angles = nullptr; ///< [3*N] grad after k_angles
    double* m_h_grad_after_sB     = nullptr; ///< [3*N] grad after all stream B
    double* m_h_grad_after_sC     = nullptr; ///< [3*N] grad after stream C (3-body)
    double* m_h_energies   = nullptr; ///< [14] pinned staging for per-term energy download

    // Results
    Matrix             m_result_gradient;
    Matrix             m_grad_before_cn;  ///< Gradient before CN chain-rule (diagnostic)
    FFEnergyComponents m_result_energy;
    Vector             m_dEdcn_total;

    // Claude Generated (May 2026): Per-kernel GPU timing infrastructure
    bool          m_record_kernel_timings = false;
    FFTermTimings m_kernel_timings;
};

#endif // USE_CUDA || USE_ROCM
