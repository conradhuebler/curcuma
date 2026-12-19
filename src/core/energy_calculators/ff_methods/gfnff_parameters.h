/*
 * <GFN-FF Parameter Structures for Curcuma>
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
 * Claude Generated (March 2026): Extracted GFN-FF specific parameter structs
 * from the old forcefieldthread.h for clean separation of concerns.
 *
 * This header defines all GFN-FF specific interaction parameter structures
 * and the aggregate GFNFFParameterSet used for native in-memory parameter
 * transfer between GFNFF (generator) and ForceField (calculator).
 *
 * Generic structs (Bond, Angle, Dihedral, Inversion, vdW, EQ) remain in
 * ff_terms.h as they are shared by UFF/QMDFF/GFN-FF.
 */

#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <limits>
#include <utility>
#include <string>
#include <vector>

#include "json.hpp"
using json = nlohmann::json;

// Generic term structs (Bond, Angle, Dihedral, Inversion, vdW, EQ, CNDerivStore)
#include "ff_terms.h"

/**
 * @brief Force field method type for unified parameter set
 *
 * Claude Generated (March 2026): Distinguishes UFF, QMDFF, and GFN-FF within
 * the shared ForceFieldParameterSet / FFWorkspace architecture.
 */
enum class FFMethodType { UFF = 1, QMDFF = 2, GFN_FF = 3, CG = 4 };

/**
 * @brief Bond-HB mapping entry for dncoord_erf calculation
 *
 * Claude Generated (Feb 21, 2026): Stores A-H...B mapping for HB coordination number
 * Reference: Fortran gfnff_data_types.f90:88,118-120 (bond_hb_AH, bond_hb_B, bond_hb_Bn)
 */
struct BondHBEntry {
    int A = 0;                     ///< Donor atom index (bonded to H, must be N or O)
    int H = 0;                     ///< Hydrogen atom index
    std::vector<int> B_atoms;      ///< Acceptor atom indices (N or O atoms)
};

/**
 * @brief HB coordination number gradient entry for egbond_hb chain-rule gradient
 *
 * Claude Generated (Feb 22, 2026): Stores d(hb_cn_H)/dr for each (H, B) pair.
 */
struct HBGradEntry {
    int H_atom = 0;                ///< Hydrogen atom index
    int B_atom = 0;                ///< Acceptor atom index
    Eigen::Vector3d dCN_dH;        ///< d(hb_cn_H)/dr_H for this (H, B) pair
    Eigen::Vector3d dCN_dB;        ///< d(hb_cn_H)/dr_B for this (H, B) pair (= -dCN_dH)
};

/**
 * @brief D3/D4 Dispersion pairwise term (GFN-FF modified formula)
 *
 * Reference: gfnff_gdisp0.f90:365-377
 * GFN-FF uses MODIFIED BJ damping: E = -0.5 * C6 * (t6 + 2*r4r2ij*t8)
 *
 * P1c (Apr 2026): Removed legacy D3 fields (C8, s6, s8, a1, a2).
 * 88 bytes → 48 bytes per pair. D3 uses separate D3DispersionPair struct.
 */
struct GFNFFDispersion {
    int i = 0, j = 0;           ///< Atom pair indices
    double C6 = 0.0;            ///< C6 dispersion coefficient (CN-weighted)
    double r4r2ij = 0.0;        ///< Product: 3 * sqrtZr4r2_i * sqrtZr4r2_j
    double r0_squared = 0.0;    ///< Pre-computed R0^2 = (a1*sqrt(r4r2ij) + a2)^2
    double r_cut = 50.0;        ///< Cutoff radius (Bohr)
    double zetac6 = 1.0;        ///< Zeta charge scaling
};

/**
 * @brief Claude Generated (Dec 2026, H18): one D4 pair of the compact storage, 16 B instead of 48 B.
 * r4r2ij and R0^2 depend only on the element pair, zetac6 = zeta_i * zeta_j and r_cut is one value per list;
 * they live in the tables of D4CompactPairList (the same values GFNFFDispersion would store).
 */
struct D4PairCompact {
    int i = 0, j = 0;
    double C6 = 0.0;
};

/**
 * @brief Claude Generated (Dec 2026, H18): a D4 pair list in compact form, as the generator emits it for the CPU
 * workspace (D4ParameterGenerator::GenerateDispersionPairsNative with a compact sink). The full list never
 * exists, which removes the 48 B/pair set-up peak. Expansion: FFWorkspace::expandD4Pairs() (exact values).
 */
struct D4CompactPairList {
    std::vector<D4PairCompact> pairs;   ///< (i, j, C6), i < j, generator order
    std::vector<int> slot;              ///< [atom] element slot
    int K = 0;                          ///< number of slots
    std::vector<double> r4r2, r0sq;     ///< [slot_i * K + slot_j]
    std::vector<double> zeta;           ///< [atom] zeta charge scale; zetac6 = zeta[i] * zeta[j]
    double rcut = 0.0;                  ///< evaluation cutoff stamped on every pair (Bohr)
};

/**
 * @brief dC6/dCN of the D4 pair list, one entry per pair (Claude Generated, Oct 2026).
 *
 * Replaces the dense N x N matrix dc6dcn(i,j) = dC6(i,j)/dCN(i), of which only the cells of
 * the pair list were ever filled (429 MB at 7320 atoms, zeroed every gradient step).
 * pairs[p] = (i, j) with i < j, strictly sorted (i, then j) - the order in which
 * D4ParameterGenerator::GenerateDispersionPairsNative() emits them. dc6_di[p] is the former
 * cell (i, j) = dC6(i,j)/dCN(i), dc6_dj[p] the former cell (j, i) = dC6(i,j)/dCN(j).
 * Reference: Fortran gfnff_gdisp0.f90:262-305 (dc6dcn), 382-395 (its use in the gradient).
 */
struct D4DC6DCNPairs {
    std::vector<std::pair<int, int>> pairs;  ///< (i, j), i < j, sorted
    std::vector<double> dc6_di;              ///< dC6(i,j)/dCN(i), aligned with pairs
    std::vector<double> dc6_dj;              ///< dC6(i,j)/dCN(j), aligned with pairs

    /**
     * @brief The two former matrix cells (a, b) and (b, a) for the pair {a, b}.
     * @param hint  index tried first (a caller walking a list in pair-list order passes the
     *              value the previous call left, so the lookup is O(1)); else binary search.
     * @return false if {a, b} is not in the list (the matrix cells were 0 then).
     */
    bool lookup(int a, int b, std::size_t& hint, double& d_a, double& d_b) const
    {
        const std::size_t n = pairs.size();
        if (n == 0 || a == b || dc6_di.size() != n || dc6_dj.size() != n)
            return false;
        const bool swapped = a > b;
        const std::pair<int, int> key = swapped ? std::make_pair(b, a) : std::make_pair(a, b);
        std::size_t p = hint;
        if (p >= n || pairs[p] != key) {
            auto it = std::lower_bound(pairs.begin(), pairs.end(), key);
            if (it == pairs.end() || *it != key)
                return false;
            p = static_cast<std::size_t>(it - pairs.begin());
        }
        hint = p + 1;
        d_a = swapped ? dc6_dj[p] : dc6_di[p];
        d_b = swapped ? dc6_di[p] : dc6_dj[p];
        return true;
    }
};

/**
 * @brief Per-atom D4 data from which the CPU energy loop evaluates each pair's C6 and
 *        dC6/dCN itself (Claude Generated, Oct 2026).
 *
 * Replaces, on the CPU FFWorkspace path, the two per-step passes over the whole D4 pair list
 * (writing GFNFFDispersion::C6 and D4DC6DCNPairs::dc6_di/dc6_dj, ~12.8 M pairs at 5747 atoms)
 * by the formulas of d4_pair_c6.h inside FFWorkspace::calcD4Dispersion. Filled and owned by
 * D4ParameterGenerator (fusedPairC6View()); all pointers stay valid until its next update.
 * Index layout: per-atom rows of MAX_REF = 7 doubles; g/dg rows (atom*K + slot)*7.
 * Two states: C6 uses the CURRENT weights; dC6/dCN uses the weights of the last derivative
 * rebuild (the *_d pointers). They differ only after a weight refresh without derivative
 * rebuild (D4ParameterGenerator::refreshC6WeightsForCN), exactly as the stored arrays did.
 * Not used by the GPU paths (they keep their own C6 / dC6dCN kernels).
 */
struct D4FusedC6View {
    int K = 0;                       ///< element slots per atom row of g/dg
    const int* slot = nullptr;       ///< [atom] slot of the atom's element
    const int* nb = nullptr;         ///< [atom] reference states (<= 7), current weights
    const double* g = nullptr;       ///< half-contraction of the current weights
    const double* w = nullptr;       ///< current Gaussian weights, [atom*7 + b]
    const int* nb_d = nullptr;       ///< as nb, state of the last dC6/dCN rebuild
    const double* g_d = nullptr;     ///< as g, state of the last dC6/dCN rebuild
    const double* dg_d = nullptr;    ///< half-contraction of dw/dCN
    const double* w_d = nullptr;     ///< as w, state of the last dC6/dCN rebuild
    const double* dw_d = nullptr;    ///< dw/dCN, [atom*7 + b]
};

/**
 * @brief D3 Dispersion pairwise term (standard BJ damping)
 *
 * D3 uses standard BJ damping: E = -s6*C6/(r^6+R0^6) - s8*C8/(r^8+R0^8)
 * with R0 = a1*sqrt(C8/C6) + a2
 *
 * Claude Generated (Apr 2026): P1c — Separated from GFNFFDispersion to enable
 * struct size optimization (88 → 48 bytes for GFN-FF/D4 hot path).
 */
struct D3DispersionPair {
    int i = 0, j = 0;
    double C6 = 0.0;
    double C8 = 0.0;
    double s6 = 1.0;
    double s8 = 1.0;
    double a1 = 0.0;
    double a2 = 0.0;
    double r_cut = 50.0;
};

/**
 * @brief GFN-FF Repulsion pairwise term
 *
 * Reference: gfnff_engrad.F90:407-439
 * Formula: E_rep = repab * exp(-alpha*r^1.5) / r
 */
struct GFNFFRepulsion {
    int i = 0, j = 0;
    double alpha = 0.0;
    double repab = 0.0;
    double r_cut = 50.0;
    // rev-gfnff stage 1 (Claude Generated, Sep 2026): with `blend` the pair carries BOTH
    // parameter sets and the kernel evaluates b E(alpha_b, repab_b) + (1-b) E(alpha_n, repab_n)
    // with the continuous bond order b, instead of the bonded/non-bonded list membership.
    bool blend = false;
    double alpha_b = 0.0, repab_b = 0.0;   // bonded set (repa, REPSCALB)
    double alpha_n = 0.0, repab_n = 0.0;   // non-bonded set (repan, REPSCALN, CN/charge scaled)
    double bo_mult = 1.0;                  // bond-order multiplicity of a bonded pair (1 + pi, +1 for sp-sp)
};

/**
 * @brief EEQ-based Coulomb electrostatics pairwise term
 *
 * Reference: Phase 3 EEQ charges
 * Formula: E_coul = q_i * q_j * erf(gamma_ij * r_ij) / r_ij
 */
struct GFNFFCoulomb {
    int i = 0, j = 0;
    double q_i = 0.0, q_j = 0.0;
    double gamma_ij = 0.0;
    double chi_i = 0.0, chi_j = 0.0;
    double chi_base_i = 0.0, chi_base_j = 0.0;
    double cnf_i = 0.0, cnf_j = 0.0;
    double gam_i = 0.0, gam_j = 0.0;
    double alp_i = 0.0, alp_j = 0.0;
    // WP-C (May 2026): default aligned with gfnff_method.cpp:8467 (CPU assignment of c.r_cut = 100.0).
    // Previously 50.0 in struct vs 100.0 at assignment site — could have produced CPU/GPU mismatch
    // if any path skipped the explicit assignment. 100.0 Bohr is effective "no cutoff" for typical
    // chemistry (even polymer.xyz max pair < 100 Bohr).
    double r_cut = 100.0;
};

/**
 * @brief GFN-FF Hydrogen Bond (HB) three-body term
 *
 * Reference: gfnff_engrad.F90 - abhgfnff_eg1() and abhgfnff_eg2new()
 * Structure: A-H...B (donor A, hydrogen H, acceptor B)
 */
struct GFNFFHydrogenBond {
    int i = 0;              ///< Donor atom A
    int j = 0;              ///< Hydrogen atom H
    int k = 0;              ///< Acceptor atom B

    double basicity_A = 0.0, basicity_B = 0.0;
    double acidity_A = 0.0, acidity_B = 0.0;
    double q_H = 0.0, q_A = 0.0, q_B = 0.0;
    double q_frag_A = 0.0;  ///< formal (EEQ constraint) charge of the donor A's fragment / charge group (Claude Generated, Nov 12, 2026; hb_coop_k_dd_q)
    double r_cut = 50.0;

    int case_type = 1;
    std::vector<int> neighbors_A;
    std::vector<int> neighbors_B;
    int acceptor_parent_index = -1;
    std::vector<int> neighbors_C;

    mutable double strength = 1.0;
    double sigmoid_width = 0.5;
};

/**
 * @brief Energy of one hydrogen-bond triple A-H...B, in Eh. Claude Generated (Oct 2026).
 *
 * The same value the workspace adds to the hydrogen-bond energy; indices are 0-based atom
 * numbers of the triple in the list of GFNFF::getLastHBonds(). A triple outside its cut-off
 * contributes 0. See FFWorkspace::hydrogenBondEnergies().
 */
struct GFNFFHBondEnergy {
    int donor = 0;
    int hydrogen = 0;
    int acceptor = 0;
    int case_type = 1;
    double energy = 0.0;
};

/**
 * @brief Per-atom inputs of the H-bond detection in flat arrays (Claude Generated, Oct 2026)
 *
 * Filled by GFNFF::prepareHBDetectInputs() (the O(N) part of detectHydrogenBondsNative()), consumed by the
 * device-side detection (FFWorkspaceGPU::detectHBondsOnDevice(), -gfnff.gpu_hb_detect_on_device).
 */
struct GFNFFHBDetectInputs {
    int natoms = 0;
    std::vector<double> basicity, acidity, charge;  ///< current_basicity / current_acidity / Phase-1 charge
    std::vector<char> is_hb_hyd, ab_ok;             ///< HB-capable hydrogen / atom may be donor or acceptor
    std::vector<int> hb_hyd_list;                   ///< the HB hydrogens, ascending
    std::vector<int> nbr_off, nbr_idx;              ///< topology neighbour lists (neighbors_B / neighbors_C source)
    std::vector<int> bond_off, bond_idx;            ///< bonded partners of each atom (is_bonded)
    std::vector<int> hyd_off, hyd_idx;              ///< HB hydrogens bonded to each atom (hyd_on)
    double hbthr1 = 0.0, hbthr2 = 0.0;              ///< squared-Bohr thresholds of the AB pair and the case-1 criterion
    double min_pair_energy = 0.0;                   ///< hb_min_pair_energy_eh (case-1 pruning, 0 = off)
};

/**
 * @brief GFN-FF Halogen Bond (XB) three-body term
 *
 * Reference: gfnff_engrad.F90 - rbxgfnff_eg()
 * Structure: A-X...B (donor A, halogen X, acceptor B)
 */
struct GFNFFHalogenBond {
    int i = 0;              ///< Donor atom A
    int j = 0;              ///< Halogen atom X
    int k = 0;              ///< Acceptor atom B

    double basicity_B = 0.0;
    double acidity_X = 0.0;
    double q_X = 0.0, q_B = 0.0;
    double r_cut = 50.0;

    mutable double strength = 1.0;
    double sigmoid_width = 0.5;
};

/**
 * @brief GFN-FF Triple Bond Torsion (sTors_eg)
 *
 * Reference: gfnff_engrad.F90:3454
 * Potential: E = erefhalf * (1 - cos(2*phi))
 */
struct GFNFFSTorsion {
    int i = 0, j = 0, k = 0, l = 0;
    double erefhalf = 3.75e-4;
};

/**
 * @brief ATM (Axilrod-Teller-Muto) three-body dispersion term
 *
 * Reference: external/cpp-d4/src/damping/atm.cpp
 * Used by both D3 and D4 (same formula, different C6 sources)
 */
struct ATMTriple {
    int i = 0, j = 0, k = 0;
    double C6_ij = 0.0, C6_ik = 0.0, C6_jk = 0.0;
    double s9 = 1.0, a1 = 0.0, a2 = 0.0, alp = 14.0;
    std::string atm_method = "d3";
    double triple_scale = 1.0;
};

/**
 * @brief GFN-FF Bonded ATM (batm) three-body term
 *
 * Reference: gfnff_ini.f90:745-779, gfnff_engrad.F90:562-603
 * Only for 1,4-pairs (bpair==3)
 */
struct GFNFFBatmTriple {
    int i = 0, j = 0, k = 0;
    double zb3atm_i = 0.0, zb3atm_j = 0.0, zb3atm_k = 0.0;
};

/**
 * @brief Complete GFN-FF parameter set for native in-memory transfer
 *
 * Claude Generated (March 2026): Aggregate of all GFN-FF interaction parameters.
 * Replaces JSON as internal data transfer between GFNFF (generator) and ForceField (calculator).
 * JSON serialization preserved only for file-based parameter caching.
 *
 * Usage:
 *   // In GFNFF: generate native parameter set
 *   GFNFFParameterSet params = generateGFNFFParameterSet();
 *   // In ForceField: consume directly (no JSON round-trip)
 *   m_forcefield->setGFNFFParameters(params);
 */
struct GFNFFParameterSet {
    // Bonded terms (use generic structs from ff_terms.h)
    std::vector<Bond> bonds;
    std::vector<Angle> angles;
    std::vector<Dihedral> dihedrals;
    std::vector<Dihedral> extra_dihedrals;
    std::vector<Inversion> inversions;
    std::vector<GFNFFSTorsion> storsions;

    // Non-bonded pairwise terms
    std::vector<GFNFFDispersion> dispersions;
    D4CompactPairList d4_compact;           ///< Dec 2026 (H18): D4 list in compact form (then dispersions is empty)
    std::vector<GFNFFRepulsion> bonded_repulsions;
    std::vector<GFNFFRepulsion> nonbonded_repulsions;
    std::vector<GFNFFCoulomb> coulombs;

    // Per-atom Coulomb self-energy inputs (Claude Generated Sep 2026), independent
    // of the pair list above — see GFNFF::generateCoulombSelfEnergyNative(). Sized
    // m_atomcount when populated; a single isolated atom still needs a nonzero EEQ
    // self-energy even though `coulombs` is structurally empty for N=1.
    Eigen::VectorXd coul_self_chi_base, coul_self_gam, coul_self_alp,
        coul_self_cnf, coul_self_chi_static;

    // Claude Generated (Sep 2026): the GPU enumerates all Coulomb pairs itself (no `coulombs`
    // list); cutoff for that implicit loop (100 Bohr = the no-cutoff reference value).
    bool   coulomb_implicit = false;
    double coulomb_implicit_rcut = std::numeric_limits<double>::infinity();  // no cutoff, as the reference (Sep 2026)

    // Claude Generated (Nov 2026, coulomb_14_oo_scale): atom pairs (i < j) whose Coulomb pair kernel is multiplied
    // by coulomb_pair_scale in the workspace (the EEQ solver gets the same list through EEQSolver::setScaledPairs).
    // Empty = reference (every pair unscaled).
    std::vector<std::pair<int, int>> coulomb_scaled_pairs;
    double coulomb_pair_scale = 1.0;

    // Three-body terms
    std::vector<GFNFFHydrogenBond> hbonds;
    std::vector<GFNFFHalogenBond> xbonds;
    std::vector<ATMTriple> atm_triples;
    std::vector<GFNFFBatmTriple> batm_triples;

    // Bond-HB mapping data
    std::vector<BondHBEntry> bond_hb_data;

    // UFF/QMDFF specific non-bonded pairs (empty for GFN-FF)
    std::vector<vdW> vdws;

    // Charges
    Eigen::VectorXd eeq_charges;
    Eigen::VectorXd topology_charges;

    // Metadata
    std::string dispersion_method = "d4";
    double e0 = 0.0;

    // Method type (distinguishes UFF, QMDFF, GFN-FF in FFWorkspace)
    FFMethodType method_type = FFMethodType::GFN_FF;

    // Term enable flags
    bool dispersion_enabled = true;
    bool hbond_enabled = true;
    bool repulsion_enabled = true;
    bool coulomb_enabled = true;


    /// Kept for -gfnff.dump_params (rev-gfnff WP1b); devel/methods removed the file-cache JSON path (fromJSON).
    json toJSON() const;
};

/// Alias for backward compatibility — GFNFFParameterSet IS ForceFieldParameterSet
using ForceFieldParameterSet = GFNFFParameterSet;
