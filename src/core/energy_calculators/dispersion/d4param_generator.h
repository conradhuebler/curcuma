/*
 * DFT-D4 Parameter Generator for Curcuma
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated 2025 - Native D4 parameter generation from GFN-FF Fortran reference
 */

#pragma once

#include "src/core/global.h"
#include "src/core/parameter_macros.h"
#include "src/core/config_manager.h"
#include "src/core/energy_calculators/ff_methods/eeq_solver.h"  // EEQ charge calculation for D4
#include "src/core/energy_calculators/ff_methods/gfnff_parameters.h"  // GFNFFDispersion struct
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"  // CN calculation for D4
#include "d4_charge_model.h"  // single-shot EEQ + analytical dq/dx (q-response)
#include "src/tools/cell_geometry.h"  // CellGeometry, minimum image (Nov 2026 A3b; any cell shape Dec 2026)

#include <Eigen/Dense>
#include <memory>
#include <algorithm>
#include <array>
#include <utility>

#include "json.hpp"
using json = nlohmann::json;

class CxxThreadPool;  // Forward declaration for pool-based parallelisation

BEGIN_PARAMETER_DEFINITION(d4param)
    // D4 reference selection and scaling
    PARAM(d4_refq, Int, 2, "D4 reference charges (0=gfn2xtb, 1=gasteiger, 2=hirshfeld).", "Reference", {})
    PARAM(d4_s6, Double, 1.0, "D4 global scaling factor for C6 term.", "Scaling", {})
    PARAM(d4_s8, Double, 2.0, "D4 global scaling factor for C8 term.", "Scaling", {})
    PARAM(d4_s10, Double, 1.0, "D4 global scaling factor for C10 term.", "Scaling", {})
    PARAM(d4_s12, Double, 1.0, "D4 global scaling factor for C12 term.", "Scaling", {})
    PARAM(d4_s9, Double, 1.0, "D4 scaling for three-body ATM term (default: enabled).", "Scaling", {})
    PARAM(d4_a1, Double, 0.58, "D4 damping parameter a1 (GFN-FF: 0.58, GFN2-xTB: 0.63).", "Damping", {})
    PARAM(d4_a2, Double, 4.80, "D4 damping parameter a2 (Bohr) - GFN-FF: 4.80, GFN2-xTB: 5.0.", "Damping", {})
    PARAM(d4_alp, Double, 14.0, "D4 alpha damping parameter.", "Damping", {})

    // D4 atomic polarizability data
    PARAM(d4_r4r2_model, Int, 1, "D4 r4/r2 model (0=static, 1=dynamic).", "Model", {})

    // Claude Generated (Apr 2026): P1a — CN-change threshold for Gaussian weight caching
    PARAM(d4_cn_cache_threshold, Double, 0.01, "CN change threshold for skipping Gaussian weight recomputation (MD optimization). Set to 0.0 to disable caching.", "Advanced", {})
END_PARAMETER_DEFINITION

class D4ParameterGenerator {
public:
    D4ParameterGenerator(const ConfigManager& config);
    ~D4ParameterGenerator() = default;

    // Main parameter generation interface
    /// Claude Generated (Oct 2026): use this covalent CN (one atom each) in the next GenerateParameters() instead of
    /// the host O(N^2) loop; consumed once. Only honoured with setD4CovalentCN(true).
    void setPrecomputedCovalentCN(std::vector<double> cn) { m_precomputed_cn = std::move(cn); }
    void GenerateParameters(const std::vector<int>& atoms, const Matrix& geometry_bohr);
    json getParameters() const { return m_parameters; }

    /**
     * @brief Generate dispersion pairs as native structs (bypasses JSON entirely)
     *
     * Claude Generated (March 2026): Performance optimization for large systems.
     * For 1410 atoms (993345 pairs), JSON overhead was ~10 seconds.
     * Native struct generation reduces this to ~1 second.
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param pool, num_threads  workers for the per-atom/per-pair helpers (Gaussian weights,
     *        their derivatives, half-contraction, dC6/dCN); results do not depend on them
     *        (Claude Generated, Oct 2026). The two O(N^2) loops use the caller's OpenMP setting.
     * @return Vector of GFNFFDispersion structs
     */
    std::vector<GFNFFDispersion> GenerateDispersionPairsNative(
        const std::vector<int>& atoms, const Matrix& geometry_bohr,
        CxxThreadPool* pool = nullptr, int num_threads = 1);

    /**
     * @brief Same list, built into the storage of a previous list (L1, Nov 2026, Claude Generated).
     * @param storage  a former list (moved from, left empty); its elements are reused, so the build
     *        does not value-initialise and first-touch the whole list again (270 ms of a 9.5 M pair
     *        rebuild at 3456 H2O). Every field of every returned element is written by the pair pass,
     *        so the result equals the four-argument call bit for bit. nullptr = the four-argument call.
     * @param compact_out Claude Generated (Dec 2026, H18): if set (and storage is null), the pairs go into it in
     *        compact form (i, j, C6 + element-pair tables, D4CompactPairList) and the returned list is empty;
     *        the values are those the full list would hold (same expressions), the full list never exists.
     */
    std::vector<GFNFFDispersion> GenerateDispersionPairsNative(
        const std::vector<int>& atoms, const Matrix& geometry_bohr,
        CxxThreadPool* pool, int num_threads, std::vector<GFNFFDispersion>* storage,
        D4CompactPairList* compact_out = nullptr);

    // Individual parameter accessors
    double getC6(int atom_i, int atom_j, int ref_i = 0, int ref_j = 0) const;
    double getSqrtZr4r2(int atom) const;

    // Claude Generated (Jan 31, 2026): Set topology charges for zeta scaling
    // Reference: Fortran gfnff_ini.f90:789 - f1 = zeta(ati, topo%qa(i))
    // GFN-FF computes zetac6 ONCE during initialization using topology charges (topo%qa),
    // which are calculated with INTEGER neighbor counts, NOT fractional CN from geometry.
    void setTopologyCharges(const Vector& charges) { m_topology_charges = charges; }

    // WP-A (Jun 2026): when the GPU builds the D4 pair list on device
    // (gpu_disp_pairs_on_device), GenerateDispersionPairsNative computes only the
    // O(N) CN + Gaussian weights the device reuses and skips the O(N^2) pair loop
    // + host dc6dcn (the GPU recomputes dc6dcn on device). Returns an empty list.
    void setSkipPairLoop(bool v) { m_skip_pair_loop = v; }

    /**
     * @brief Periodic cell for the GFN-FF pair list (WP-PERIODIC-NONBONDED A3b) - Claude Generated (Nov 2026)
     *
     * Active cell: GenerateDispersionPairsNative() computes its CN with the minimum image and keeps
     * every pair (i < j) whose minimum-image distance is <= pair_build_cutoff_bohr, once per pair (not
     * per image). Inactive cell (default): the non-periodic list built at PAIR_BUILD_CUTOFF_BOHR, bit
     * for bit as before; pair_build_cutoff_bohr is then ignored.
     */
    void setPeriodicCell(const PBCUtils::CellGeometry& cell, double pair_build_cutoff_bohr)
    {
        m_cell = cell;
        m_pair_build_cutoff_bohr = pair_build_cutoff_bohr;
    }

    /**
     * @brief Long-range tail of the GFN-FF D4 pair term for homogeneous density beyond r_c
     *        (WP-PERIODIC-NONBONDED A3c) - Claude Generated (Nov 2026)
     *
     * E_tail = -(2 pi / V) [ S6 / (3 r_c^3) + 2 S8 / (5 r_c^5) ],
     *   S6 = sum_i sum_j zeta_i zeta_j C6_ij,  S8 = sum_i sum_j zeta_i zeta_j r4r2ij C6_ij,
     * both sums over ALL ordered atom pairs of the cell including i = j (derivation in the .cpp).
     * C6_ij from the CURRENT Gaussian CN weights (the state the pair term uses), zeta_i the
     * per-atom factor of the last pair-list build (topology charges, fixed). Factorised over the
     * partner element: O(N K 49), no pair loop. Large-r form (damping R0 dropped), see .cpp.
     *
     * @param rc_bohr        evaluation radius of the pair term (GFNFF::dispersionRadiiBohr().eval)
     * @param volume_bohr3   cell volume
     * @param dEdcn          if non-null (size N): dE_tail/dCN_i is ADDED, from the stored
     *                       Gaussian-weight derivatives (valid after updateCNValuesForGradient)
     * @param s6_out,s8_out  optional: the two sums (tests, report)
     * @return E_tail in Eh; 0 if the per-atom data is not complete (then dEdcn is untouched)
     */
    double homogeneousDispersionTail(double rc_bohr, double volume_bohr3, Vector* dEdcn = nullptr,
                                     double* s6_out = nullptr, double* s8_out = nullptr) const;
    /// E_tail from the two sums (the prefactor of homogeneousDispersionTail), public for tests.
    static double homogeneousTailFromSums(double s6, double s8, double rc_bohr, double volume_bohr3);
    /// Per-atom zeta of the last pair-list build (zetac6_ij = zeta_i zeta_j), empty before.
    const std::vector<double>& atomZeta() const { return m_zeta_atom; }

    // Claude Generated (Feb 15, 2026): dc6dcn computation for dispersion CN gradient
    // Reference: Fortran gfnff_gdisp0.f90:174-210, 262-305
    // @param skip_dc6dcn  If true, skip O(N²) dc6dcn matrix (GPU computes per-pair)
    // @return true if the Gaussian weights (and, unless skip_dc6dcn, half-contraction and dc6dcn) were
    //         rebuilt for `cn`; false if the P1a CN-change threshold skipped the update.
    bool updateCNValuesForGradient(const std::vector<double>& cn, CxxThreadPool* pool = nullptr,
                                    int num_threads = 1, bool skip_dc6dcn = false);

    /**
     * @brief Refresh Gaussian CN-weights and the C6 half-contraction at new CN values, energy-only.
     *
     * Claude Generated (Sep 2026, Known Issue #32 / stale-CN package): GFN-FF's pair C6 used to be
     * baked once at topology build and never refreshed, while the gradient already carried the
     * dC6/dCN chain rule (Fortran gfnff_engrad.F90:323 evaluates C6(CN) every call). Weights +
     * half-contraction only; dgw/dc6dcn (gradient-only) stay owned by updateCNValuesForGradient.
     * Lets a reused calculator's energy-only call see the current CN in getChargeWeightedC6()
     * without paying for gradient derivatives it doesn't need. Exact - no CN-change threshold
     * (the P1a skip in updateCNValuesForGradient only governs the dc6dcn DERIVATIVE, which this
     * does not touch).
     */
    void refreshC6WeightsForCN(const std::vector<double>& cn, CxxThreadPool* pool = nullptr, int num_threads = 1);
    /// Per-pair dC6/dCN of the current pair list (Claude Generated, Oct 2026; replaces the dense
    /// N x N matrix). Readers look a pair up with D4DC6DCNPairs::lookup().
    const D4DC6DCNPairs& getDC6DCN() const { return m_dc6dcn; }

    /**
     * @brief Fused per-pair C6 (Claude Generated, Oct 2026): let the CPU energy loop evaluate
     *        C6 and dC6/dCN per pair (d4_pair_c6.h) instead of storing them per pair.
     *
     * One-way switch. It takes effect at the next derivative rebuild (updateCNValuesForGradient
     * or GenerateDispersionPairsNative): from then on computeDC6DCN() is not run, getDC6DCN()
     * is empty, and the caller must not rely on GFNFFDispersion::C6 written by itself (the
     * generator still writes C6 when it builds a new pair list). Requires the half-contraction
     * (disp_half_contraction) and Gaussian weights for every atom; otherwise it stays off.
     */
    void requestFusedPairC6() { m_fused_requested = true; }
    /// View for FFWorkspace::setD4FusedC6View(); nullptr while the fused mode is not active.
    const D4FusedC6View* fusedPairC6View() const { return m_fused_active ? &m_fused_view : nullptr; }

    /// Claude Generated (Dec 2026, large-system profiling): allocated bytes of the per-pair and
    /// per-atom caches (vector capacities), for the GFN-FF verbosity-3 memory balance.
    std::vector<std::pair<std::string, size_t>> memoryReport() const
    {
        auto v = [](const auto& x) { return x.capacity() * sizeof(typename std::decay_t<decltype(x)>::value_type); };
        auto vv = [&](const std::vector<std::vector<double>>& x) {
            size_t s = v(x);
            for (const auto& e : x) s += v(e);
            return s;
        };
        std::vector<std::pair<std::string, size_t>> r;
        r.emplace_back("D4gen m_dc6dcn.pairs (index pairs, " + std::to_string(m_dc6dcn.pairs.size()) + ")", v(m_dc6dcn.pairs));
        r.emplace_back("D4gen m_dc6dcn.dc6_di + dc6_dj", v(m_dc6dcn.dc6_di) + v(m_dc6dcn.dc6_dj));
        r.emplace_back("D4gen per-atom caches (weights, dW, half-contraction, fused, C6 ref table)",
                       vv(m_gaussian_weights) + vv(m_gaussian_weight_derivatives) + v(m_c6_half_g) + v(m_c6_half_dg)
                       + v(m_fused_w) + v(m_fused_dw) + v(m_fused_w_d) + v(m_fused_dw_d) + v(m_fused_g_d) + v(m_fused_dg_d)
                       + v(m_c6_flat_cache) + v(m_cn_values) + v(m_prev_cn_values));
        return r;
    }

    // Claude Generated (March 2026): GPU dc6dcn Phase 2 — expose weight arrays
    const std::vector<std::vector<double>>& getGaussianWeights() const { return m_gaussian_weights; }
    const std::vector<double>& getC6FlatCache() const { return m_c6_flat_cache; }
    const std::vector<int>& getRefN() const { return m_refn; }
    const std::vector<std::vector<double>>& getRefCN() const { return m_refcn; }

    // Claude Generated: Made public for native D4 fallback in GFN2 (Dec 2025) and ATM triples (Mar 2026)
    double getChargeWeightedC6(int Zi, int Zj, size_t atom_i, size_t atom_j) const;
    double calculateTripleScale(int i, int j, int k) const;

    // Claude Generated (2026): D4 q-response chain rule (AP ∂q/∂x)
    // Per-atom zeta scaling and its closed-form charge derivative, used by
    // D4Evaluator to assemble dE_D4/dq. Both forward to GFNFFParameters.
    double getZeta(int Z, double q) const;
    double getZetaDerivative(int Z, double q) const;

    // Claude Generated (AP6b exact D4 port, 2026): tblite/dftd4-exact charge-weighted
    // C6 for native GFN2. Unlike getChargeWeightedC6 (CN-only, single per-atom zeta
    // prefactor — the GFN-FF approximation), this applies the charge-dependent zeta
    // PER REFERENCE STATE with the dftd4 weighting (wf=6, ngw multi-gaussian, gi=eta·gc,
    // gc=2, qref=refq[ref]+zeff). Mirrors dftd4 model.f90 weight_references+get_atomic_c6.
    //   C6  = ΣΣ (gw_i^ri·ζ_i^ri)(gw_j^rj·ζ_j^rj)·c6ref
    // Optional outputs (pass nullptr to skip): dC6/dq, dC6/dCN, and the second
    // charge derivative ∂²C6/∂q² (diagonal) for the self-consistent CPSCF kernel.
    // qi/qj are the SCF Mulliken atomic charges; cni/cnj the D4 coordination numbers.
    struct C6Gfn2 {
        double c6 = 0.0;
        double dc6dqi = 0.0, dc6dqj = 0.0;     // ∂C6/∂q
        double dc6dcni = 0.0, dc6dcnj = 0.0;   // ∂C6/∂CN
        double d2c6dqi2 = 0.0, d2c6dqj2 = 0.0; // ∂²C6/∂q² (diagonal, for CPSCF kernel)
    };
    // Per-atom CN is read internally from m_cn_values (same CN that drives the
    // existing CN-gaussian weights), so call after GenerateParameters().
    C6Gfn2 weightedC6Gfn2(int Zi, int Zj, size_t atom_i, size_t atom_j,
                          double qi, double qj,
                          bool want_grad = false, bool want_hess = false) const;

    // Dimensions of the 118-element / 7-reference C6 tables (public so the RefW
    // struct below — and external callers — can size against MAX_REF).
    static constexpr int MAX_ELEM = 118;
    static constexpr int MAX_REF = 7;

    // Claude Generated (Sep 2026): the two radii of the GFN-FF D4 pair list, named so the
    // caller can derive the list's skin. GenerateDispersionPairsNative() keeps every pair
    // closer than PAIR_BUILD_CUTOFF_BOHR and stamps r_cut = PAIR_EVAL_CUTOFF_BOHR on it; the
    // kernel skips pairs beyond r_cut. The 10 Bohr difference is a Verlet skin: a pair absent
    // from the list needs >= 10 Bohr of relative motion before it can contribute
    // (see GFNFF::updateDispersionPairsIfNeeded()). Values unchanged from the former literals.
    static constexpr double PAIR_BUILD_CUTOFF_BOHR = 60.0;
    static constexpr double PAIR_EVAL_CUTOFF_BOHR  = 50.0;

    // Claude Generated (AP2 perf, 2026-06): split weightedC6Gfn2 into a per-atom
    // weight build + a per-pair contraction so the O(N) atom weights are computed
    // ONCE instead of ~N times inside the O(N²) D4 pair loop (mirror of the D3
    // refC6Block hoist, commit 4b41562). buildAtomRefW depends only on the atom's
    // element/charge/CN, not on its partner; contractC6Gfn2 reuses two cached RefW.
    // The numbers are bit-identical to weightedC6Gfn2 (same weights, same 7×7 order).
    struct RefW {
        double W[MAX_REF]    = { 0 };  // gwk(CN)·zeta(q) per reference state
        double dWq[MAX_REF]  = { 0 };  // ∂W/∂q
        double dWc[MAX_REF]  = { 0 };  // ∂W/∂CN
        double d2Wq[MAX_REF] = { 0 };  // ∂²W/∂q² (CPSCF kernel)
        int    nref = 0;
    };
    // Build the per-atom reference weights (CN read from m_cn_values[atom_idx]).
    RefW buildAtomRefW(int Z, size_t atom_idx, double q,
                       bool want_grad = false, bool want_hess = false) const;
    // Contract two per-atom RefW with the cached 7×7 reference-C6 block into the
    // charge-weighted C6 (+ q/CN derivatives) — the inner loop of weightedC6Gfn2.
    C6Gfn2 contractC6Gfn2(const RefW& ri, const RefW& rj, int Zi, int Zj,
                          bool want_grad = false, bool want_hess = false) const;

    // Stage 5 (Part B2, Claude Generated 2026-06): flattened per-atom reference
    // weights for the GPU in-SCF D4 potential. W_out[a·MAX_REF+ref] = gwk(CN)·ζ(q),
    // dWq_out[…] = ∂W/∂q (the only per-iteration-varying inputs the device pair
    // loop needs; the CN-Gaussian + reference contraction stay the validated CPU
    // buildAtomRefW). q = current SCF charges (length nat). Requires a prior
    // GenerateParameters (m_cn_values). Both outputs are sized nat·MAX_REF.
    void buildRefWFlat(const std::vector<int>& atoms, const Vector& q,
                       std::vector<double>& W_out, std::vector<double>& dWq_out) const;

    // Stage 5 (Part B2, Claude Generated 2026-06): same as buildRefWFlat but also emits
    // dWc_out[a·MAX_REF+ref] = ∂W/∂CN — the extra per-atom weight derivative the device
    // 2-body D4 *gradient* kernel needs for the CN chain (dc6dcn = Σ dWc_i·W_j·c6ref).
    // The CN-Gaussian + zeta build stays on the validated CPU (buildAtomRefW); the device
    // does only the O(N²) 7×7 contraction + BJ damping. All outputs sized nat·MAX_REF.
    void buildRefWFlat(const std::vector<int>& atoms, const Vector& q,
                       std::vector<double>& W_out, std::vector<double>& dWq_out,
                       std::vector<double>& dWc_out) const;

    // Stage 5 (Part B2, Claude Generated 2026-06): the q=0 reference C6 (+ dC6/dCN) matrices
    // the device ATM 3-body kernel consumes (matches D4Evaluator::computeATM's c6/dc6dcn build
    // at qat=0). c6_out[a·nat+b] = C6(a,b) (symmetric); dc6dcn_out[a·nat+b] = ∂C6(a,b)/∂CN_a
    // (NOT symmetric). Both sized nat·nat. The host does the cheap O(N²·49) contraction; the
    // device does the O(N³) triple loop. Requires a prior GenerateParameters (m_cn_values).
    void buildAtmC6Flat(const std::vector<int>& atoms,
                        std::vector<double>& c6_out, std::vector<double>& dc6dcn_out) const;

    // Stage 6 (S6.2b, Claude Generated 2026-06): the q-INDEPENDENT per-atom
    // reference data the GPU needs to rebuild W/dWq on the device from the
    // resident SCF charges (k_d4_build_refw), so the in-SCF D4 weights need not be
    // host-built + uploaded each iteration. Per atom a (elem = Z−1): cn[a] =
    // m_cn_values[a], gi[a] = zeta_c[elem]·gc, zeff[a] = zeta_zeff[elem], nref[a] =
    // m_refn[elem]; the MAX_REF-strided refcn / refcovcn / refq tables. Requires a
    // prior GenerateParameters (m_cn_values). All outputs sized nat (scalars) or
    // nat·MAX_REF (tables).
    void exportRefWDeviceData(const std::vector<int>& atoms,
                              std::vector<double>& cn, std::vector<double>& gi,
                              std::vector<double>& zeff, std::vector<double>& refcn,
                              std::vector<double>& refcovcn, std::vector<double>& refq,
                              std::vector<int>& nref) const;

    // The charge vector that actually drives zetac6: topology charges if set
    // (GFN-FF path), otherwise the geometry-dependent EEQ charges (GFN2 path).
    // The dE_D4/dq term must use exactly these charges for consistency.
    const Vector& getZetaCharges() const {
        return (m_topology_charges.size() > 0) ? m_topology_charges : m_eeq_charges;
    }

    // Non-owning access to the EEQ solver that produced m_eeq_charges, so the
    // q-response path can reuse its cached factorisation for dq/dx (Phase 2).
    const Vector& getEEQCharges() const { return m_eeq_charges; }

    // Claude Generated (2026): D4 q-response chain rule (AP ∂q/∂x, Phase 2)
    // Enable the canonical single-shot dftd4 EEQ charge model for zetac6. When
    // on (and no GFN-FF topology charges are set), GenerateParameters() fills
    // m_eeq_charges from D4ChargeModel — a single smooth linear system whose
    // dq/dx has a closed form. GFN-FF leaves this off (uses topology charges).
    void setUseD4SingleShotEEQ(bool on) { m_use_d4_single_shot_eeq = on; }

    // Claude Generated (2026): use the dftd4 EN-weighted covalent CN (no log-cap)
    // for the D4 C6 interpolation instead of the GFN-FF erf-CN. GFN2 turns this
    // on to match tblite's get_coordination_number(rcov, en); GFN-FF leaves it
    // off (its Fortran reference uses the log-capped, EN-free CN). See d4_ncoord.h.
    void setD4CovalentCN(bool on) {
        if (m_use_d4_covalent_cn != on) {
            m_use_d4_covalent_cn = on;
            // The α-zeta correction in computeC6Reference is gated by this flag,
            // so the cached C6 reference matrix must be rebuilt on toggle.
            m_c6_reference_cached = false;
        }
    }

    /**
     * @brief Reference-charge variant of the D4 model (dftd4 d4_qmod).
     *
     * Gfn2 (default, unchanged behaviour): reference charges refq and secondary-system charges refh of the
     * GFN2 variant (d4_refq, d4_refh_charges), what native GFN2 and tblite use. Eeq: clsq / clsh, the variant
     * dftd4 uses with its EEQ(2019) charges for DFT-D4 (set_refq_eeq, set_refalpha_eeq; tables in
     * d4_eeq_tables.h, dftd4 4.3.1). Switching invalidates the C6 reference cache (the alpha correction reads
     * refh/clsh). The secondary-system zeta correction is applied only with setD4CovalentCN(true).
     * Claude Generated (Oct 2026, WP12 stage 4).
     */
    enum class ChargeVariant { Gfn2, Eeq };
    void setReferenceChargeVariant(ChargeVariant v);
    ChargeVariant referenceChargeVariant() const { return m_charge_variant; }

    // Accumulate the D4 charge-response gradient Σ_A dEdq(A)·∂q_A/∂R into
    // grad_out (Hartree/Bohr). Valid only when the single-shot EEQ model was
    // used for the current geometry; otherwise a no-op.
    void addChargeResponseGradient(const Vector& dEdq, Matrix& grad_out) const {
        if (m_use_d4_single_shot_eeq && m_d4_charge_model.valid())
            m_d4_charge_model.addChargeResponseGradient(dEdq, grad_out);
    }

    // Claude Generated: native GFN2 reads the C6 reference cache directly through
    // D4Evaluator and never consumes the per-pair JSON list, so it disables that
    // construction — a per-geometry nlohmann::json-per-pair build (12 string-keyed
    // inserts/pair) plus an OpenMP spawn that is pure overhead for it. GFN-FF
    // leaves this on; its ForceFieldThread consumes m_parameters["d4_dispersion_pairs"].
    void setBuildPairLists(bool on) { m_build_pair_lists = on; }
    // Claude Generated (Nov 2026): D4 two-body evaluation cutoff of the non-periodic pair list
    // (Bohr). Default PAIR_EVAL_CUTOFF_BOHR = 50 (tblite disp2). The build radius follows as
    // max(PAIR_BUILD_CUTOFF_BOHR, eval), so the default list is unchanged bit for bit.
    // xtb 6.7.1 evaluates the GFN2 two-body ENERGY with 72 Bohr (dftd4.F90 build_wdispmat rthr).
    void setPairEvalCutoffBohr(double c)
    {
        m_pair_eval_cutoff_bohr = c;
        m_pair_build_cutoff_nonpbc_bohr = std::max(static_cast<double>(PAIR_BUILD_CUTOFF_BOHR), c);
    }

    // Claude Generated (Apr 2026): P1a — CN-change threshold cache for Gaussian weights
    // Skip recomputation of gw/dgw/dc6dcn when CN changes < d4_cn_cache_threshold (MD optimization)
    bool canSkipGaussianWeightsUpdate(const std::vector<double>& new_cn) const;

private:
    void initializeReferenceData();

    // Claude Generated (Dec 27, 2025): Weight caching optimization
    void precomputeGaussianWeights(CxxThreadPool* pool = nullptr, int num_threads = 1);

    // Claude Generated (Dec 27, 2025): C6 reference matrix pre-computation
    void precomputeC6ReferenceMatrix();
    double computeC6Reference(int elem_i, int elem_j, int ref_i, int ref_j) const;

    // getChargeWeightedC6 and calculateTripleScale moved to public section (March 2026)

    // Reference data from GFN-FF Fortran implementation
    // constexpr ensures inline definition (ODR-safe for C++14 and C++17)
    // (MAX_ELEM/MAX_REF moved to the public section so the RefW struct can use MAX_REF.)
    static constexpr int N_FREQ = 23;  // Frequency grid points
    static constexpr int N_REFQ = 17;  // Reference charge states

    // D4 reference data from external/gfnff/src/dftd4param.f90
    std::vector<int> m_refn;    // Number of reference systems per element
    std::vector<std::vector<double>> m_refq, m_refh;  // Reference charges and hydrogen counts (m_refh = dftd4 hcount, integer-valued)
    std::vector<std::vector<double>> m_refh_charges;  // dftd4 refh table: H-atom partial charges in compound reference states (used by GFN2 α-correction)
    std::vector<std::vector<double>> m_refcn;   // Reference CN — dftd4 'refcn', used ONLY for ngw bucketing (set_refgw)
    std::vector<std::vector<double>> m_refcovcn; // dftd4 'refcovcn' — covalent reference CN for the CN-Gaussian weighting (set_refcn -> model%cn -> weight_references). Distinct from m_refcn.

    // Legacy placeholders (deprecated - replaced with real data)
    std::vector<double> m_r4_over_r2;
    std::vector<double> m_sqrt_z_r4_r2;
    std::vector<std::vector<std::vector<double>>> m_alpha_iw;
    std::vector<std::vector<double>> m_integrated_alpha;

    ConfigManager m_config;
    json m_parameters;
    std::vector<int> m_atoms;
    bool m_data_initialized = false;

    // EEQ charge calculation (Dec 2025 - Phase 2 D4 integration)
    std::unique_ptr<EEQSolver> m_eeq_solver;
    Vector m_eeq_charges;  // Cached EEQ charges for current geometry

    // Claude Generated (2026): single-shot EEQ for D4 q-response (Phase 2)
    bool m_use_d4_single_shot_eeq = false;
    mutable curcuma::dispersion::D4ChargeModel m_d4_charge_model;

    // Claude Generated (2026): GFN2 uses the dftd4 EN-weighted covalent CN for
    // the C6 interpolation (see setD4CovalentCN / d4_ncoord.h).
    std::vector<double> m_precomputed_cn;   ///< one-shot CN from the device (setPrecomputedCovalentCN)
    bool m_use_d4_covalent_cn = false;
    ChargeVariant m_charge_variant = ChargeVariant::Gfn2;  ///< WP12 stage 4: refq/refh (Gfn2) or clsq/clsh (Eeq)

    // Claude Generated: build the JSON d4_dispersion_pairs / ATM-triple lists.
    // On by default for GFN-FF; native GFN2 turns it off (setBuildPairLists).
    bool m_build_pair_lists = true;

    // Claude Generated (Jan 31, 2026): Topology charges for zeta scaling
    // Reference: Fortran gfnff_ini.f90:789 - f1 = zeta(ati, topo%qa(i))
    // GFN-FF uses topology-based charges (topo%qa) for zetac6 scaling, NOT geometry-dependent EEQ
    Vector m_topology_charges;  // Phase 1 topology charges from GFNFF::TopologyInfo
    bool m_skip_pair_loop = false;  // WP-A: GPU builds the pair list; skip the host O(N^2) loop
    PBCUtils::CellGeometry m_cell;     // Nov 2026 (A3b): periodic cell of the pair list, inactive = none
    double m_pair_build_cutoff_bohr = PAIR_BUILD_CUTOFF_BOHR;  // build radius with an active cell
    double m_pair_eval_cutoff_bohr = PAIR_EVAL_CUTOFF_BOHR;          // r_cut stamped on every pair (Nov 2026)
    double m_pair_build_cutoff_nonpbc_bohr = PAIR_BUILD_CUTOFF_BOHR; // build radius without a cell (Nov 2026)
    std::vector<double> m_zeta_atom;  // Nov 2026 (A3c): zeta_i of the last native pair-list build

    // Molecular CN calculation (December 2025 Phase 2 - CN+Charge weighting)
    std::vector<double> m_cn_values;  // Cached GFNFFCN values for current geometry

    // Claude Generated (Dec 27, 2025): Cached Gaussian weights for C6 interpolation
    // Performance optimization: Pre-compute CN+charge weights once per atom instead of per pair
    // Expected speedup: 5-10x for molecules with 100+ atoms (same as D3)
    std::vector<std::vector<double>> m_gaussian_weights;  // [atom_idx][ref_idx]
    bool m_weights_cached = false;

    // Claude Generated (Feb 7, 2026): Phase 7a - Dense flat array for C6 reference values
    // Replaces unordered_map to eliminate hash overhead (40-100 cycles per find())
    // Layout: [elem_i * MAX_ELEM * MAX_REF * MAX_REF + elem_j * MAX_REF * MAX_REF + ref_i * MAX_REF + ref_j]
    // Size: 118 * 118 * 7 * 7 = 406,952 doubles = ~3.1 MB
    std::vector<double> m_c6_flat_cache;
    bool m_c6_reference_cached = false;
    // Claude Generated (Jul 2026): the C6 reference matrix is now built only for the elements
    // PRESENT in the molecule (not all 118), cutting a fixed ~9.7 ms to sub-ms. This holds the
    // sorted 0-indexed element set the cache currently covers; c6CacheCoversAtoms() rebuilds
    // when a molecule introduces an element not yet cached (so cross-molecule reuse stays correct).
    std::vector<int> m_c6_present_signature;
    // True if the C6 flat cache already covers every element in m_atoms.
    bool c6CacheCoversAtoms() const;

    // Dense array index for C6 reference lookup (no hash, just arithmetic)
    inline size_t c6FlatIndex(int elem_i, int elem_j, int ref_i, int ref_j) const {
        return static_cast<size_t>(elem_i) * MAX_ELEM * MAX_REF * MAX_REF
             + static_cast<size_t>(elem_j) * MAX_REF * MAX_REF
             + static_cast<size_t>(ref_i) * MAX_REF
             + static_cast<size_t>(ref_j);
    }

    // Claude Generated (Feb 7, 2026): Phase 7b - Dominant reference indices per atom
    // Pre-computed during weight calculation: only refs with weight > threshold
    // Eliminates near-zero weight iterations in inner loop of getChargeWeightedC6()
    std::vector<std::vector<int>> m_dominant_refs;  // [atom_idx] → list of significant ref indices

    // Claude Generated (Feb 15, 2026): dc6dcn computation helpers
    void computeGaussianWeightDerivatives(CxxThreadPool* pool = nullptr, int num_threads = 1);
    void computeDC6DCN(CxxThreadPool* pool = nullptr, int num_threads = 1);

    // Claude Generated (Feb 15, 2026): Gaussian weight derivatives and dc6dcn matrix
    // dgwdcn[atom_idx][ref_idx] = d(normalized_weight(ref))/d(CN(atom))
    std::vector<std::vector<double>> m_gaussian_weight_derivatives;
    // Claude Generated (Oct 2026): per-pair dc6dcn instead of the dense asymmetric N x N matrix
    // dc6dcn(i,j) = dC6(i,j)/dCN(i). m_dc6dcn.pairs is the in-cutoff pair list (below), and
    // dc6_di/dc6_dj hold the former cells (i,j)/(j,i) of each pair; every other cell was 0.
    D4DC6DCNPairs m_dc6dcn;
    bool m_dc6dcn_computed = false;

    // Claude Generated (Lever 3 Opt A, Jun 2026): in-cutoff dispersion pair list.
    // computeDC6DCN historically built the full dense N×N matrix with NO distance
    // cutoff, but the only consumer (ForceFieldThread) reads dc6dcn(i,j)/(j,i) only
    // for pairs in the dispersion list (within the 60 Bohr cutoff, strictly i<j).
    // Storing the in-cutoff pairs lets computeDC6DCN skip the unread beyond-cutoff
    // (and diagonal) cells — exactly bit-identical for every consumed entry.
    // Populated by GenerateDispersionPairsNative; reused by updateCNValuesForGradient
    // (which has no geometry). Oct 2026: the list lives in m_dc6dcn.pairs ((i,j), i<j,
    // |r_ij|<=cutoff, sorted). When invalid (GPU builds the list on device), computeDC6DCN
    // computes nothing: the former full-N^2 fallback had no host reader.
    bool m_dc6dcn_pairs_valid = false;

    // Claude Generated (Lever 3 Opt B, Jun 2026): per-atom half-contraction of the
    // C6 reference block over the FIRST ref index, keyed by PARTNER element.
    //   g_i[e][b]  = Σ_a w_i[a]·c6ref[Zi][e][a][b]    (from m_gaussian_weights[i])
    //   dg_i[e][b] = Σ_a dw_i[a]·c6ref[Zi][e][a][b]   (from m_gaussian_weight_derivatives[i])
    // Then per pair: c6(i,j)=Σ_b g_i[Zj][b]·w_j[b]; dc6_di=Σ_b dg_i[Zj][b]·w_j[b];
    // dc6_dj=Σ_b g_i[Zj][b]·dw_j[b]. Cuts the inner 7×7=49 FMA to 7 in both the
    // energy loop (getChargeWeightedC6) and computeDC6DCN. Reassociates the FP sum
    // (~1e-16) vs the flat loop, so it is gated behind disp_half_contraction (default
    // on); false reproduces the exact flat-loop path. Cost O(N·K·49), K = #present elems.
    bool m_use_half_contraction = true;               // from PARAM disp_half_contraction
    std::vector<int> m_present_elems;                 // distinct Z present (1-based), size K
    std::array<int, MAX_ELEM + 1> m_elem_slot{};      // Z -> slot in m_present_elems, else -1
    int m_c6_half_K = 0;                              // == m_present_elems.size()
    int m_c6_half_natoms = 0;                         // rows actually built
    std::vector<double> m_c6_half_g;                  // [ (i*K + slot)*MAX_REF + b ]
    std::vector<double> m_c6_half_dg;                 // [ (i*K + slot)*MAX_REF + b ]
    bool m_c6_half_valid = false;
    inline size_t c6HalfIndex(int atom_i, int slot) const {
        return (static_cast<size_t>(atom_i) * m_c6_half_K + slot) * MAX_REF;
    }
    void buildPresentElementMap();   // fills m_present_elems / m_elem_slot / m_c6_half_K
    void precomputeC6HalfContraction(CxxThreadPool* pool = nullptr, int num_threads = 1);

    // Claude Generated (Oct 2026): fused per-pair C6 (requestFusedPairC6()). The CPU energy
    // loop evaluates C6 and dC6/dCN from these flat per-atom arrays; computeDC6DCN and the
    // caller's per-pair C6 write are skipped. *_d hold the state of the last derivative
    // rebuild once a weight refresh without derivatives has overwritten the current arrays
    // (m_fused_d_is_current false); while it is true the view points *_d at the current arrays.
    bool m_fused_requested = false;
    bool m_fused_active = false;
    bool m_fused_d_is_current = true;
    std::vector<int> m_fused_slot, m_fused_nb, m_fused_nb_d;
    std::vector<double> m_fused_w, m_fused_dw;                       // [atom*MAX_REF + b]
    std::vector<double> m_fused_w_d, m_fused_dw_d, m_fused_g_d, m_fused_dg_d;
    D4FusedC6View m_fused_view;
    bool fusedPairC6Possible() const;  // half-contraction valid, weights for every atom
    bool fusedTakeDerivativeRebuild(); // at a derivative rebuild: true = skip computeDC6DCN
    void fusedSaveDerivativeState();   // before weights change without derivatives
    void fusedBuildView();             // flat copies of the current weights + view pointers

    // Claude Generated (Apr 2026): P1a — CN-change threshold cache for Gaussian weights
    // Skip recomputation of gw/dgw/dc6dcn when CN changes < threshold (MD optimization)
    std::vector<double> m_prev_cn_values;  // Previous step's CN values
    bool m_cn_cached = false;              // Whether m_prev_cn_values is valid

    // Mathematical constants
    static constexpr double PI = 3.14159265358979323846;
    static constexpr double THREE_OVER_PI = 3.0 / PI;
    static constexpr double HALF_OVER_PI = 0.5 / PI;
};