/*
 * <GFN-FF Inversion/Out-of-Plane Implementation>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 */

/*
 * ACKNOWLEDGMENT OF ORIGINAL WORK
 * ================================
 *
 * This implementation is based on the GFN-FF force field method developed by:
 *   - Prof. Dr. Stefan Grimme (University of Bonn, Mulliken Center for Theoretical Chemistry)
 *   - Dr. Sebastian Spicher (University of Bonn)
 *
 * Original Publication:
 *   S. Spicher, S. Grimme
 *   "Robust Atomistic Modeling of Materials, Organometallic, and Biochemical Systems"
 *   Angew. Chem. Int. Ed. 59, 15665-15676 (2020)
 *   DOI: 10.1002/anie.202004239
 *
 * Original Fortran Implementation:
 *   Repository: https://github.com/grimme-lab/gfnff
 *   License: LGPL v3
 *   Reference files:
 *     - external/gfnff/src/gfnff_helpers.f90:427-510  (omega, domegadr functions)
 *     - external/gfnff/src/gfnff_engrad.F90:1090-1122 (energy/gradient calculation)
 *
 * This C++ implementation is developed for educational purposes within the Curcuma
 * molecular modeling framework to provide a transparent, native implementation of
 * the GFN-FF inversion/out-of-plane potential.
 *
 * All rights to the original method and its scientific development belong to
 * the Grimme research group at the University of Bonn.
 *
 * Implementation notes:
 *   - This is Phase 1.2 of the GFN-FF native implementation roadmap
 *   - Simplified compared to full Fortran version (no pi-system detection yet)
 *   - Fully documented for educational use by theoretical chemists
 *   - See docs/theory/GFNFF_INVERSION_THEORY.md for scientific background
 *
 * Author: Claude (AI Assistant)
 * Date: 2025-11-10
 * Based on: Fortran code by S. Spicher & S. Grimme
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "gfnff.h"
#include "gfnff_par.h"

#include "src/core/curcuma_logger.h"  // For logging
#include <algorithm>                   // std::sort (inversion_role_rule sorted)
#include <cmath>                       // For sin, cos, asin, etc.
#include <chrono>                      // Claude Generated (February 2026): For inversion generation timing

using json = nlohmann::json;

// =============================================================================
// OUT-OF-PLANE ANGLE CALCULATION (OMEGA)
// =============================================================================

/**
 * @brief Calculate out-of-plane angle (omega) for atom i relative to plane j-k-l
 *
 * SCIENTIFIC BACKGROUND:
 * ----------------------
 * The **out-of-plane angle ω** (omega) measures how far an atom deviates from
 * a planar arrangement. This is crucial for modeling:
 *   - sp² hybridized centers (C in ethene, aromatics, C=O)
 *   - Planarity constraints in conjugated systems
 *   - Pyramidalization in nitrogen (NH₃ umbrella inversion)
 *
 * GEOMETRY:
 * ---------
 *       i   ← Central atom (may be out-of-plane)
 *       |
 *   j--k--l ← Reference plane
 *
 * The out-of-plane angle ω ∈ [-π/2, +π/2] describes:
 *   - ω = 0 → atom i lies IN the plane j-k-l (planar, typical for sp²)
 *   - ω = ±π/2 → atom i is PERPENDICULAR to plane (pyramidal)
 *
 * MATHEMATICAL DEFINITION:
 * ------------------------
 *   ω = arcsin(n · v̂)
 *
 * where:
 *   - n = (r_ij × r_jk) / |r_ij × r_jk|  (unit normal to plane i-j-k)
 *   - v = r_il = r_l - r_i  (vector from i to l)
 *   - v̂ = v / |v|  (unit vector)
 *
 * The dot product n · v̂ gives the sine of the angle between the normal
 * and the vector to the reference atom l.
 *
 * FORTRAN REFERENCE:
 * ------------------
 * This function directly implements the omega function from:
 *   external/gfnff/src/gfnff_helpers.f90:427-448
 *
 * Original Fortran code:
 *   Function omega(nat,xyz,i,j,k,l)
 *     re(ic) = xyz(ic,i)-xyz(ic,j)  ! i→j
 *     rd(ic) = xyz(ic,k)-xyz(ic,j)  ! k→j (note: from j!)
 *     rv(ic) = xyz(ic,l)-xyz(ic,i)  ! l→i (from i!)
 *     call crossprod(re,rd,rn)
 *     rnn = vecnorm(rn,3,1)         ! Normalize normal
 *     rvn = vecnorm(rv,3,1)         ! Normalize vector
 *     rnv = rn(1)*rv(1)+rn(2)*rv(2)+rn(3)*rv(3)
 *     omega = asin(rnv)
 *   End Function
 *
 * PHYSICAL INTERPRETATION:
 * ------------------------
 * Consider ethene (C₂H₄):
 *       H       H
 *        \     /
 *         C=C     Each C is planar with its 3 neighbors
 *        /     \  → ω ≈ 0° for all atoms
 *       H       H
 *
 * Consider ammonia (NH₃):
 *         N      Nitrogen is pyramidal
 *        /|\     → ω ≈ 20-30° out of H-H-H plane
 *       H H H
 *
 * COMPUTATIONAL EFFICIENCY:
 * -------------------------
 * - 2 cross products: ~12 FLOPs
 * - 2 normalizations: ~14 FLOPs
 * - 1 dot product: 3 FLOPs
 * - 1 asin: ~10 FLOPs
 * Total: ~40 FLOPs per call (very fast)
 *
 * NUMERICAL STABILITY:
 * --------------------
 * - If |n| < ε (atoms i, j, k collinear): angle undefined → return 0
 * - If |v| < ε (atoms i, l coincide): angle undefined → return 0
 * - asin is safe for |n · v̂| ≤ 1 (guaranteed by normalization)
 *
 * @param[in] i Index of central atom (out-of-plane)
 * @param[in] j Index of first plane atom
 * @param[in] k Index of second plane atom
 * @param[in] l Index of third plane atom (reference for sign)
 * @return Out-of-plane angle ω in radians [-π/2, +π/2]
 *
 * @note All indices are 0-based (C++ convention)
 * @note Returns 0 for degenerate geometries (collinear atoms)
 *
 * @author Claude (AI Assistant) - Generated 2025-11-10
 *         Based on Fortran implementation by S. Spicher & S. Grimme
 * @copyright Copyright (C) 2019 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
double GFNFF::calculateOutOfPlaneAngle(int i, int j, int k, int l) const
{
    // ==========================================================================
    // STEP 1: Extract atomic positions
    // ==========================================================================
    Eigen::Vector3d r_i = m_geometry.row(i).head<3>();
    Eigen::Vector3d r_j = m_geometry.row(j).head<3>();
    Eigen::Vector3d r_k = m_geometry.row(k).head<3>();
    Eigen::Vector3d r_l = m_geometry.row(l).head<3>();

    // ==========================================================================
    // STEP 2: Compute bond vectors (following Fortran naming convention)
    // ==========================================================================
    // re = r_ij = r_i - r_j  (from j to i)
    // rd = r_kj = r_k - r_j  (from j to k)
    // rv = r_il = r_l - r_i  (from i to l)

    Eigen::Vector3d re = r_i - r_j;
    Eigen::Vector3d rd = r_k - r_j;
    Eigen::Vector3d rv = r_l - r_i;

    // ==========================================================================
    // STEP 3: Compute normal vector to plane i-j-k
    // ==========================================================================
    // n = re × rd = (r_i - r_j) × (r_k - r_j)
    // This gives the normal to the plane formed by atoms i, j, k.

    Eigen::Vector3d rn = re.cross(rd);

    // ==========================================================================
    // STEP 4: Normalize vectors
    // ==========================================================================
    double rnn = rn.norm();  // |normal|
    double rvn = rv.norm();  // |vector to reference|

    // Check for degenerate cases
    constexpr double eps = 1.0e-14;

    if (rnn < eps || rvn < eps) {
        // Degenerate geometry:
        //   - rnn ≈ 0: atoms i, j, k are collinear → no defined plane
        //   - rvn ≈ 0: atoms i and l coincide → no reference direction
        // Physical interpretation: No meaningful out-of-plane angle
        return 0.0;
    }

    // Normalize vectors (modifying in place)
    rn /= rnn;  // Unit normal
    rv /= rvn;  // Unit reference vector

    // ==========================================================================
    // STEP 5: Compute omega via arcsin
    // ==========================================================================
    // ω = arcsin(n · v̂)
    //
    // The dot product gives the sine of the angle between:
    //   - The normal to plane i-j-k
    //   - The vector from i to reference atom l
    //
    // Range: ω ∈ [-π/2, +π/2]

    double rnv = rn.dot(rv);  // n · v̂

    // Clamp to avoid numerical issues with asin (should be unnecessary, but safe)
    rnv = std::max(-1.0, std::min(1.0, rnv));

    double omega = std::asin(rnv);

    return omega;

    // ==========================================================================
    // VALIDATION NOTE
    // ==========================================================================
    // For a strictly planar molecule (e.g., ethene), omega should be ≈ 0.
    // For a pyramidal molecule (e.g., NH₃), omega ≈ 20-30° = 0.35-0.52 rad.
    //
    // Test case: Ethene with perfect sp² geometry
    //   Expected: |ω| < 0.01 rad for all atoms
}

// =============================================================================
// INVERSION ANGLE GRADIENT CALCULATION
// =============================================================================

// =============================================================================
// INVERSION PARAMETER LOOKUP
// =============================================================================

// =============================================================================
// INVERSION PARAMETER GENERATION
// =============================================================================

/**
 * @brief Generate all inversion parameters for the molecule
 *
 * SCIENTIFIC BACKGROUND:
 * ----------------------
 * Inversions in GFN-FF enforce planarity at sp² centers. They are essential for:
 *   - Maintaining correct geometry in aromatics (benzene must be planar)
 *   - Modeling double bonds accurately (ethene planarity)
 *   - Preventing spurious pyramidalization in sp² centers
 *
 * ALGORITHM:
 * ----------
 * For each atom i with 3 neighbors (j, k, l):
 *   1. Determine hybridization (sp, sp², sp³ based on neighbor count)
 *   2. If sp²: Generate inversion terms
 *   3. For each ordered triplet (j,k,l) of neighbors:
 *      - Calculate out-of-plane angle ω
 *      - Assign barrier height based on element
 *      - Store inversion parameters
 *
 * FORTRAN REFERENCE:
 * ------------------
 * This is a SIMPLIFIED implementation based on:
 *   external/gfnff/src/gfnff_ini.f90 (topology setup)
 *
 * The full Fortran implementation includes:
 *   - Ring detection (sp² in small rings have reduced barriers)
 *   - Pi-system detection (conjugated systems have higher barriers)
 *   - Multiple inversion terms per atom (if in multiple pi-systems)
 *   - NCI corrections for weakly bound systems
 *
 * **CURRENT SIMPLIFICATIONS** (Phase 1.2):
 *   - Hybridization from neighbor count only (no geometry analysis)
 *   - Single inversion term per sp² center
 *   - No ring detection → no strain corrections
 *   - No pi-system detection → no conjugation corrections
 *   - Fixed barriers (no environment scaling)
 *
 * **PLANNED IMPROVEMENTS** (Future phases):
 *   - Phase 2: Ring detection → strain corrections
 *   - Phase 2: Pi-system detection → aromatic corrections
 *   - Phase 3: EEQ charges → charge-dependent scaling
 *
 * JSON OUTPUT FORMAT:
 * -------------------
 * Each inversion is stored as:
 *   {
 *     "type": 3,                // GFN-FF inversion type
 *     "i": atom_i,              // Central atom (out-of-plane)
 *     "j": atom_j,              // First plane atom
 *     "k": atom_k,              // Second plane atom
 *     "l": atom_l,              // Third plane atom
 *     "barrier": V,             // Energy barrier in kcal/mol
 *     "omega0": ω₀,             // Reference angle in radians
 *     "potential_type": 0,      // 0: double-well, 1: single-well
 *     "current_angle": ω        // Current out-of-plane angle
 *   }
 *
 * USAGE IN GFN-FF:
 * ----------------
 * Called during force field initialization:
 *   json ff_params = generateGFNFFParameters();
 *   inversions = generateInversionsNative();  // ← This function
 *
 * COMPUTATIONAL COST:
 * -------------------
 * For a molecule with N atoms and sp² centers:
 *   - Typical: O(N) sp² centers
 *   - Each sp² center: 1-6 inversions (depends on ordering)
 *   - Example: Benzene (6 atoms) → 6 inversions (one per C)
 *
 * VALIDATION:
 * -----------
 * Compare with external Fortran GFN-FF:
 *   - Same number of inversions detected
 *   - Similar barrier heights (±20% acceptable in Phase 1)
 *   - Energy at ω = 0: Within ±0.1 kcal/mol
 *   - Energy at ω = 30°: Within ±0.5 kcal/mol
 *
 * @return JSON array of inversion parameters
 *
 * @note This is Phase 1.2 implementation - simplified but functional
 * @note Full topology corrections require Phase 2 (ring/pi detection)
 *
 * @author Claude (AI Assistant) - Generated 2025-11-10
 *         Based on Fortran implementation by S. Spicher & S. Grimme
 * @copyright Copyright (C) 2019 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
std::vector<Inversion> GFNFF::generateInversionsNative() const
{
    // Claude Generated (March 2026): Native struct version of the former JSON generator (removed Nov 2026)
    // Reference: Fortran gfnff_ini.f90:2046-2149, Spicher/Grimme Angew. Chem. Int. Ed. 2020, 59, 15665
    //
    // Qualifying atoms: (1) 3 neighbors + pi character, or (2) saturated nitrogen (3 neighbors, no pi)
    // Two potential types:
    //   potential_type=0  → E = V*(1-cos(omega)) * damp   [planar sp2]
    //   potential_type=-1 → E = V*(cos(omega)-cos(omega0))^2 * damp  [saturated N, omega0=80°]

    auto start_time = std::chrono::high_resolution_clock::now();
    std::vector<Inversion> inversions;

    const auto& topo_info = getCachedTopology();
    using namespace GFNFFParameters;
    const bool inversion_sort_xtb = m_parameters.value("inversion_sort_xtb", true);
    const bool inversion_debug = curcuma::gfnff::devflag("dev_invdbg");

    // Claude Generated (Oct 2026): role assignment of the three neighbours, see the
    // PARAM inversion_role_rule in gfnff.h. "reference" (default) keeps the verbatim
    // ssort port below, bit for bit - this is the GFNFF class's own default and governs
    // plain -method gfnff, which must stay at Fortran-port fidelity. Method "revgfnff"/
    // "gfnff-rev" override this PARAM to "orbit" by default in method_factory.cpp's
    // createNativeGfnff() (unless the caller already set it explicitly), since there the
    // whole point is to deviate from the reference where it has a measured defect - see
    // docs/GFNFF_INVERSION_ROLE_RULE.md.
    enum class RoleRule { Reference, Sorted, Orbit };
    RoleRule role_rule = RoleRule::Reference;
    {
        const std::string rr = m_parameters.value("inversion_role_rule", std::string("reference"));
        if (rr == "sorted") {
            role_rule = RoleRule::Sorted;
        } else if (rr == "orbit") {
            role_rule = RoleRule::Orbit;
        } else if (rr != "reference") {
            CurcumaLogger::warn(fmt::format("GFN-FF: unknown inversion_role_rule '{}', using 'reference'", rr));
        }
    }

    for (int i = 0; i < m_atomcount; ++i) {
        int nb_count = static_cast<int>(topo_info.adjacency_list[i].size());
        if (nb_count != 3) continue;

        int Z_i = m_atoms[i];
        // piadr as the out-of-plane loop sees it (gfnff_ini.f90:1844) is the POST-Hückel
        // array — `piadr = itmp` at :1016 replaced it long before. Claude Generated
        // (Sep 2026, GMTKN55 MB16-43/12): this file kept reading the pre-Hückel candidate
        // list, which the Known Issue #21(h) sweep corrected in the torsion and angle code
        // but not here. The two differ exactly for an atom that is a pi CANDIDATE whose
        // system the Hückel never solves — a one-atom system, skipped by `npi < 2`.
        // MB16-43/12 has such a nitrogen: pre-Hückel it is its own pi system, post-Hückel
        // it is not a pi atom at all. The reference therefore gives it the SATURATED-N
        // inversion (omega0 = 80 deg, fc = sum of 0.60*sqrt(repz) over its neighbours =
        // 2.678, i.e. the ammonia inversion barrier) while curcuma took the planar-pi
        // branch (omega0 = 0, fc ~ 0). The term COUNT is the same either way, which is why
        // this never surfaced as a missing term — 12.5 kcal/mol on that structure.
        const std::vector<int>& inv_piadr =
            (static_cast<int>(topo_info.pi_atoms_final.size()) == m_atomcount)
                ? topo_info.pi_atoms_final : topo_info.pi_fragments;
        bool has_pi = (inv_piadr[i] > 0);
        bool is_saturated_N = (!has_pi && Z_i == 7);

        if (!has_pi && !is_saturated_N) continue;

        std::vector<int> nb_list = topo_info.adjacency_list[i];
        if (role_rule == RoleRule::Sorted) {
            // Claude Generated (Oct 2026), option (a): what the reference comment above its
            // sort states as the intent ("sort atoms according to distance to central atom
            // such that the same inversion angle def. always results") - a FULL ascending
            // sort: jj = nearest (damping hub), ll = farthest (out-of-plane atom). Exact
            // distance ties are broken by atom index; at such a tie the roles may still depend
            // on the numbering, which matters only between non-equivalent atoms at bit-equal
            // distances. Discontinuous where two neighbour distances cross.
            std::vector<double> dist(m_atomcount, 0.0);
            for (int nb : nb_list)
                dist[nb] = (m_geometry.row(i) - m_geometry.row(nb)).norm();
            std::sort(nb_list.begin(), nb_list.end(), [&](int a, int b) {
                if (dist[a] != dist[b]) return dist[a] < dist[b];
                return a < b;
            });
        } else if (role_rule == RoleRule::Reference) {
            // Sort neighbors using exact Fortran ssort algorithm (gfnff_helpers.f90:267-289)
            // Claude Generated (Nov 2026, docs/GFNFF_ORDER_DEPENDENCE.md): pprcht's ssort is a
            // translation of xtb's goto version (gfnff_ini2.F90:1609) in which both
            // `go to 120` / `go to 140` (= next iteration) became `exit`: the inner scan stops at
            // the first larger distance and the outer loop stops as soon as one position needs
            // no swap. Input (r1,r3,r2) therefore stays unsorted, so which neighbour becomes the
            // apex j and which the out-of-plane atom l depends on the atom numbering. Default
            // (since Nov 24, 2026) is xtb's selection sort (continue instead of break), which only
            // depends on the order for exact ties; -gfnff.inversion_sort_xtb false reproduces pprcht.
            const int n = static_cast<int>(nb_list.size());
            std::vector<double> sdum(n);
            for (int m = 0; m < n; ++m) {
                sdum[m] = (m_geometry.row(i) - m_geometry.row(nb_list[m])).norm();
            }
            for (int ii = 1; ii < n; ++ii) {
                int idx = ii - 1;
                int k = idx;
                double pp = sdum[idx];
                for (int j = ii; j < n; ++j) {
                    if (sdum[j] > pp) {
                        if (inversion_sort_xtb) continue;
                        break;
                    }
                    k = j;
                    pp = sdum[j];
                }
                if (k == idx) {
                    if (inversion_sort_xtb) continue;
                    break;
                }
                sdum[k] = sdum[idx];
                sdum[idx] = pp;
                std::swap(nb_list[idx], nb_list[k]);
            }
        }

        int jj = nb_list[0];
        int kk = nb_list[1];
        int ll = nb_list[2];

        Inversion inv;
        inv.type = 3;
        inv.i = i;
        inv.j = jj;
        inv.k = kk;
        inv.l = ll;

        if (is_saturated_N) {
            double ff = 0.60;
            double V = 0.0;
            for (int m = 0; m < 3; ++m) {
                int nb_z = m_atoms[nb_list[m]];
                if (nb_z >= 1 && nb_z <= static_cast<int>(repz.size())) {
                    V += ff * std::sqrt(repz[nb_z - 1]);
                }
            }
            inv.fc = V;
            inv.omega0 = 80.0 * M_PI / 180.0;
            inv.potential_type = -1;
        } else {
            int ncarbo = 0;
            int nf = 0;
            for (int m = 0; m < 3; ++m) {
                int nb_z = m_atoms[nb_list[m]];
                if (nb_z == 8 || nb_z == 16) ncarbo++;
                if (nb_z == 9 || nb_z == 17 || nb_z == 35 || nb_z == 53) nf++;
            }

            double qa_i = 0.0;
            if (topo_info.topology_charges.size() > i) {
                qa_i = topo_info.topology_charges(i);
            }
            double fqq = 1.0 + qa_i * 5.0;

            double sumppi = 0.0;
            if (!topo_info.pi_bond_orders.empty()) {
                sumppi = topo_info.pi_bond_orders[lin(i, jj)]
                       + topo_info.pi_bond_orders[lin(i, kk)]
                       + topo_info.pi_bond_orders[lin(i, ll)];
            }
            double f2 = 1.0 - sumppi * torsf_pi_improper;

            double V = torsf_improper * f2 * fqq;

            if (Z_i == 5 && ncarbo > 0) V *= 38.0;
            if (Z_i == 6 && ncarbo > 0) V *= 38.0;
            if (Z_i == 6 && nf > 0 && ncarbo == 0) V *= 10.0;
            if (Z_i == 7 && ncarbo > 0) V *= 10.0 / f2;

            inv.fc = V;
            inv.omega0 = 0.0;
            inv.potential_type = 0;
        }

        // Diagnostic (env CURCUMA_GFNFF_INVDBG, print only): one line per term, 1-based
        // indices in the layout of the instrumented pprcht 'PPINV' line (centre, j, k, l).
        if (inversion_debug) {
            fmt::print("CURINV {:6d}{:6d}{:6d}{:6d}{:20.12f}{:20.12f}\n", i + 1, jj + 1, kk + 1, ll + 1,
                       inv.omega0, inv.fc);
        }
        if (role_rule == RoleRule::Orbit) {
            // Claude Generated (Oct 2026), option (b): the orbit average over all six role
            // assignments (jj, kk, ll) of the three neighbours. fc, omega0 and the potential
            // type above are symmetric in the neighbours (sums and counts only), so the mean
            // E = 1/6 sum_p fc * f(omega_p) * damp_p is exactly six ordinary terms with fc/6;
            // the workspace kernel and its analytic gradient need no change. No sort, so no
            // distance comparison and no switch: invariant under atom relabelling and as
            // smooth in the geometry as each single term.
            const int a = nb_list[0], b = nb_list[1], c = nb_list[2];
            const int perms[6][3] = { { a, b, c }, { a, c, b }, { b, a, c },
                { b, c, a }, { c, a, b }, { c, b, a } };
            for (const auto& p : perms) {
                Inversion t = inv;
                t.j = p[0];
                t.k = p[1];
                t.l = p[2];
                t.fc = inv.fc / 6.0;
                inversions.push_back(t);
            }
            continue;
        }

        inversions.push_back(inv);
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("GFN-FF inversions: {} terms generated", inversions.size()));
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    if (CurcumaLogger::get_verbosity() >= 1) {
        CurcumaLogger::result_fmt("GFN-FF inversion generation: {} ms", duration.count());
    }

    return inversions;
}
