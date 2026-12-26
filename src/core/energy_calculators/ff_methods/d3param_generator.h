/*
 * DFT-D3 Parameter Generator for Curcuma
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
 * Claude Generated 2025 - Native D3 parameter generation from GFN-FF Fortran reference
 */

#pragma once

#include "src/core/global.h"
#include "src/core/parameter_macros.h"
#include "src/core/config_manager.h"
#include "src/tools/pbc_gather.h"
#include "src/tools/pbc_utils.h"

#include <Eigen/Dense>

#include "json.hpp"
using json = nlohmann::json;

BEGIN_PARAMETER_DEFINITION(d3param)
    // D3 Reference selection and scaling
    PARAM(d3_ref, Int, 0, "D3 reference coordination number set (0=standard).", "Reference", {})
    PARAM(d3_s6, Double, 1.0, "D3 global scaling factor for C6 term.", "Scaling", {})
    PARAM(d3_s8, Double, 2.0, "D3 global scaling factor for C8 term.", "Scaling", {})
    PARAM(d3_rs6, Double, 1.0, "D3 scaling for C6 damping function.", "Scaling", {})
    PARAM(d3_rs8, Double, 1.0, "D3 scaling for C8 damping function.", "Scaling", {})
    PARAM(d3_s9, Double, 1.0, "D3 scaling for three-body ATM term.", "Scaling", {})

    // D3 damping parameters (Becke-Johnson)
    PARAM(d3_a1, Double, 0.58, "D3 BJ damping parameter a1.", "Damping", {})
    PARAM(d3_a2, Double, 4.80, "D3 BJ damping parameter a2 (Bohr).", "Damping", {})
    PARAM(d3_alp, Double, 14.0, "D3 BJ alpha parameter.", "Damping", {})
END_PARAMETER_DEFINITION

class D3ParameterGenerator {
public:
    D3ParameterGenerator(const ConfigManager& config);
    ~D3ParameterGenerator() = default;

    // Factory methods for standard D3 parameter sets (Claude Generated Phase 3.1)
    /**
     * Create D3ParameterGenerator with GFN1-xTB D3(BJ) parameters
     * Parameters: s6=1.0, s8=2.4, a1=0.63, a2=5.0 (Bohr)
     * Reference: Grimme et al. JCTC 2017, 13, 1989 (gfn1-xtb.toml)
     * Claude Generated: Native D3 for GFN1
     */
    static D3ParameterGenerator createForGFN1();

    /**
     * Create D3ParameterGenerator with GFN-FF parameters
     * Parameters: s6=1.0, s8=2.85, a1=0.80, a2=4.60 (Bohr)
     * Reference: Spicher & Grimme, J. Chem. Theory Comput. 2020
     */
    static D3ParameterGenerator createForGFNFF();

    /**
     * Create D3ParameterGenerator with UFF-D3 (PBE0/BJ) parameters
     * Parameters: s6=1.0, s8=1.2177, a1=0.4145, a2=4.8593 (Bohr)
     * Ideal for hybrid UFF bonded + D3 dispersion
     */
    static D3ParameterGenerator createForUFFD3();

    /**
     * Create D3ParameterGenerator with PBE0-D3-BJ parameters
     * Parameters: s6=1.0, s8=1.2177, a1=0.4145, a2=4.8593 (Bohr)
     * Standard PBE0 functional with D3-BJ damping
     */
    static D3ParameterGenerator createForPBE0();

    /**
     * Create D3ParameterGenerator with BLYP-D3-BJ parameters
     * Parameters: s6=1.0, s8=2.6996, a1=0.4298, a2=4.2359 (Bohr)
     * Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010), Table II
     */
    static D3ParameterGenerator createForBLYP();

    /**
     * Create D3ParameterGenerator with B3LYP-D3-BJ parameters
     * Parameters: s6=1.0, s8=1.9889, a1=0.3981, a2=4.4211 (Bohr)
     * Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010), Table II
     */
    static D3ParameterGenerator createForB3LYP();

    /**
     * Create D3ParameterGenerator with TPSS-D3-BJ parameters
     * Parameters: s6=1.0, s8=1.9435, a1=0.4535, a2=4.4752 (Bohr)
     * Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010), Table II
     */
    static D3ParameterGenerator createForTPSS();

    /**
     * Create D3ParameterGenerator with PBE-D3-BJ parameters
     * Parameters: s6=1.0, s8=0.7875, a1=0.4289, a2=4.4407 (Bohr)
     * Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010), Table II
     */
    static D3ParameterGenerator createForPBE();

    /**
     * Create D3ParameterGenerator with BP86-D3-BJ parameters
     * Parameters: s6=1.0, s8=3.2822, a1=0.3946, a2=4.8516 (Bohr)
     * Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010), Table II
     */
    static D3ParameterGenerator createForBP86();

    /**
     * Create D3ParameterGenerator with method-specific parameters
     * Supported methods: "pbe0", "blyp", "b3lyp", "tpss", "pbe", "bp86", "gfnff", "uff-d3"
     * Throws std::invalid_argument if method is unknown
     */
    static D3ParameterGenerator createForMethod(const std::string& method);

    /**
     * Create D3ParameterGenerator with the HF-3c D3(BJ) parameters
     * Parameters: s6=1.0, s8=0.8777, a1=0.4171, a2=2.9149 (Bohr), s9=0 (two-body only)
     * Reference: R. Sure, S. Grimme, J. Comput. Chem. 34, 1672 (2013);
     *            simple-dftd3 assets/parameters.toml [parameter.hf3c]
     * Claude Generated (Sep 2026)
     */
    static D3ParameterGenerator createForHF3C();

    // Main parameter generation interface
    void GenerateParameters(const std::vector<int>& atoms, const Eigen::MatrixXd& geometry);
    json getParameters() const { return m_parameters; }

    /**
     * Lightweight prepare for the analytical energy/gradient path (getEnergyAndGradient):
     * sets geometry, computes the CN-dependent Gaussian weights, and invalidates the
     * cached dC6/dCN — WITHOUT building the O(N²) JSON pair list that GenerateParameters
     * produces for the force-field path. getEnergyAndGradient computes C6/C8/energy/
     * gradient directly from the references, so the JSON is pure overhead for the native
     * GFN1 dispersion (≈0.5 s on complex/231). Claude Generated (2026-06).
     */
    void prepareForEnergyGradient(const std::vector<int>& atoms, const Eigen::MatrixXd& geometry, int threads = 1);

    /**
     * Same as prepareForEnergyGradient but with a caller-supplied coordination number (one per
     * atom), for the periodic GFN1 D3 whose CN is an image sum (WP-PERIODIC-XTB P1).
     * Claude Generated (Nov 2026).
     */
    void prepareForEnergyGradientWithCN(const std::vector<int>& atoms, const Eigen::MatrixXd& geometry,
                                        const std::vector<double>& coordination_numbers);

    /**
     * D3(BJ) two-body energy (and gradient / dE/dCN) with explicit lattice images (WP-PERIODIC-XTB P1,
     * Claude Generated Nov 2026). Mirrors s-dftd3 get_dispersion_energy/derivs with `trans`: atom
     * pairs j <= i, every image within the list's cutoff, the (i, i, T != 0) self images with weight
     * 1/2 per translation (T and -T are both in the list). Geometry in Angstrom (as stored), the
     * image list in Bohr. Requires prepareForEnergyGradient[WithCN]. The non-periodic
     * getEnergyAndGradient is unchanged.
     */
    double getEnergyAndGradientPeriodic(bool need_gradient, Matrix& gradient_out, Vector& dEdcn_out,
                                        const PBCUtils::LatticeImageList& images,
                                        Eigen::Matrix3d* virial_out = nullptr,
                                        const PBCGather::StripeRunner* run = nullptr) const;
    /// virial_out (P4): Xi_ab -= (dE/dd_a) d_b over every image pair incl. the self images (Eh), added into the 3x3.
    /// run (CPU stage 2, Nov 2026): gather form; gradient, dE/dCN and the replayed energy and virial are bitwise
    /// the serial loop for any thread count.

    // Energy calculation
    double getTotalEnergy() const;  // Returns total D3 dispersion energy (Eh)

    /**
     * Compute D3 energy and analytical gradient.
     * Claude Generated (May 2026): Replaces central finite-difference gradient.
     *
     * @param need_gradient If true, compute gradient and dEdcn.
     * @param gradient_out  [N,3] Cartesian gradient in Eh/Bohr (accumulated, NOT zeroed).
     * @param dEdcn_out     [N] dE/dCN for CN chain-rule (accumulated, NOT zeroed).
     * @return D3 dispersion energy in Hartree.
     */
    double getEnergyAndGradient(bool need_gradient, Matrix& gradient_out, Vector& dEdcn_out, int threads = 1) const;

    /**
     * Element-pair tables for a device port of getEnergyAndGradient (Claude Generated, Oct 2026).
     *
     * The pair loop needs, per ordered pair of atom TYPES (distinct elements of the system): the 7x7 reference
     * C6 block with the s-dftd3 index swap and clamp of interpolateC6 already applied (c6tab[(ti*nt+tj)*49+ra*7+rb],
     * ra a reference of the first type, rb of the second), C8/C6 (getR6) per type pair, and per element the
     * number of references and their reference CNs. Built in O(nt^2 * 49), no pair loop.
     */
    struct DeviceTables {
        int nt = 0;
        std::vector<int> type_z;        ///< [nt] atomic numbers, ascending
        std::vector<int> atom_type;     ///< [N] index into type_z, -1 for an element without data
        std::vector<double> c6tab;      ///< [nt*nt*49]
        std::vector<double> r6tab;      ///< [nt*nt] C8/C6
        std::vector<int> nref;          ///< [MAX_ELEM] references per element (index Z-1)
        std::vector<double> refcn;      ///< [MAX_ELEM*7] reference CNs (index (Z-1)*7+ref)
        double s6 = 1.0, s8 = 1.0, a1 = 0.4, a2 = 4.0;   ///< BJ damping of the active configuration
    };
    DeviceTables buildDeviceTables(const std::vector<int>& atoms) const;

    /** Access dc6/dcn matrix (computed on first call, cached). */
    const Eigen::MatrixXd& getDC6DCN() const;

    /** Access cached Gaussian weights [atom][ref]. */
    const std::vector<std::vector<double>>& getGaussianWeights() const { return m_gaussian_weights; }

    // Individual parameter accessors
    // NOTE: Default ref indices use first valid reference (not 0,0 which is empty)
    double getC6(int atom_i, int atom_j, int ref_i = 0, int ref_j = 1) const;
    double getR6(int atom_i, int atom_j) const;

    // Hoisted reference-C6 block: the 7×7 block for an element pair, computed ONCE
    // per pair (vs the triangular-index recompute + nested lookup getC6 does on every
    // ref-pair — the O(N²×49) interpolateC6/computeDC6DCN hot loops). swap_refs carries
    // the s-dftd3 index asymmetry. Returns nullptr if out of range. Claude Generated (perf).
    const std::vector<std::vector<double>>* refC6Block(int atom_i, int atom_j, bool& swap_refs) const;
    double getReferenceCN(int atom, int ref_index) const;
    int getNumberofReferences(int atom) const;

private:
    void initializeReferenceData();
    void copyReferenceData();

    // Geometry-dependent methods (NOT YET IMPLEMENTED)
    // TODO (Consolidation): Consider sharing CN calculation with GFN-FF/EEQ
    // - GFN-FF likely has CN calculation for dispersion terms
    // - EEQSolver may have geometry-dependent CN calculation
    // - Investigate creating shared CNCalculator utility class
    std::vector<double> calculateCoordinationNumbers(const std::vector<int>& atoms, const Eigen::MatrixXd& geometry, int threads = 1) const;

    // Claude Generated (Dec 2025): Weight caching optimization
    void precomputeGaussianWeights(const std::vector<int>& atoms, const std::vector<double>& coordination_numbers);
    double interpolateC6(int elem_i, int elem_j, size_t atom_idx_i, size_t atom_idx_j) const;  // Updated signature: uses atom indices instead of CN values


    // ATM three-body helper (Claude Generated 2025)
    double calculateTripleScale(int i, int j, int k) const;


    // Reference data from s-dftd3 (COMPLETE MAX_REF=7)
    static constexpr int MAX_ELEM = 103;  // Updated to match s-dftd3 (103 vs 94)
    static constexpr int MAX_REF = 7;     // CRITICAL FIX: s-dftd3 uses 7 references

    std::vector<std::vector<std::vector<double>>> m_reference_c6;  // Legacy structure
    std::vector<double> m_reference_c6_flat;  // Flat storage for 2375 extracted values
    std::vector<int> m_number_of_references;
    std::vector<std::vector<double>> m_reference_cn;
    std::vector<double> m_vdw_rad;
    std::vector<double> m_sqrt_z_r4_over_r2;  // Transformed R8/R6 data from simple-dftd3

    ConfigManager m_config;
    json m_parameters;
    std::vector<int> m_atoms;
    Eigen::MatrixXd m_geometry;  // Store geometry for distance calculations
    bool m_data_initialized = false;

    // Claude Generated (Dec 2025): Cached Gaussian weights for C6 interpolation
    // Performance optimization: Pre-compute weights once per atom instead of per pair
    // Expected speedup: 5-10x for molecules with 100+ atoms
    std::vector<std::vector<double>> m_gaussian_weights;  // [atom_idx][ref_idx]
    std::vector<double> m_cached_cn;  // Coordination numbers
    bool m_weights_cached = false;

    // Claude Generated (May 2026): Analytical gradient support
    mutable Eigen::MatrixXd m_dc6dcn;       // dC6(i,j)/dCN(i)  [N x N]
    mutable bool m_dc6dcn_computed = false;

    std::vector<std::vector<double>> weightDerivatives() const;
    void computeDC6DCN() const;             // Build m_dc6dcn from cached weights
};