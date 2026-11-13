/*
 * <GFN-FF Torsion Implementation for Curcuma>
 * Copyright (C) 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * =============================================================================
 * ACKNOWLEDGMENT OF ORIGINAL WORK
 * =============================================================================
 *
 * This implementation is based on the GFN-FF force field method developed by:
 *   - Prof. Stefan Grimme (University of Bonn)
 *   - Dr. Sebastian Spicher (University of Bonn)
 *
 * Original Publication:
 *   S. Spicher, S. Grimme
 *   "Robust Atomistic Modeling of Materials, Organometallic, and Biochemical Systems"
 *   Angew. Chem. Int. Ed. 59, 15665-15676 (2020)
 *   DOI: 10.1002/anie.202004239
 *
 * Original Fortran Implementation:
 *   external/gfnff/src/gfnff_engrad.F90 (lines 1041-1122: egtors subroutine)
 *   external/gfnff/src/gfnff_helpers.f90 (lines 319-358: valijklff function)
 *   Developed by: Grimme Group (Sebastian Ehlert, Sebastian Spicher, Stefan Grimme)
 *   Maintained by: Philipp Pracht (https://github.com/pprcht/gfnff)
 *   License: GNU LGPL v3
 *
 * This C++ port aims to provide:
 *   - Educational clarity for theoretical chemists
 *   - Full integration with Curcuma ecosystem
 *   - Maintainable code without Fortran dependencies
 *   - Scientific accuracy validated against original implementation
 *
 * Scientific Documentation: docs/theory/GFNFF_TORSION_THEORY.md
 *
 * Claude Generated (2025): Educational reimplementation maintaining scientific rigor
 */

#include "gfnff.h"
#include "gfnff_par.h"
#include "src/core/math_compat.h"
#include <cmath>
#include <array>
#include <set>
#include <map>
#include <chrono>  // Claude Generated (February 2026): For torsion generation timing

using namespace GFNFFParameters;

// =============================================================================
// DIHEDRAL ANGLE CALCULATION
// =============================================================================

/**
 * Calculate dihedral angle for four atoms i-j-k-l
 *
 * Scientific Background:
 * ---------------------
 * The dihedral angle φ describes the rotation around the central bond j-k.
 * It is the angle between two planes:
 *   - Plane 1: defined by atoms i-j-k
 *   - Plane 2: defined by atoms j-k-l
 *
 * Physical Interpretation:
 *   φ = 0°:   cis/eclipsed   (i and l on same side)
 *   φ = 180°: trans/anti     (i and l on opposite sides)
 *   φ = ±60°: gauche         (staggered conformations)
 *
 * Mathematical Formula:
 * --------------------
 * Given bond vectors:
 *   v₁ = r_j - r_i  (bond i→j)
 *   v₂ = r_k - r_j  (bond j→k, central bond)
 *   v₃ = r_l - r_k  (bond k→l)
 *
 * The dihedral angle is computed using:
 *   φ = atan2(|v₂|·(v₁ × v₂)·v₃, (v₁ × v₂)·(v₂ × v₃))
 *
 * Why atan2 instead of acos?
 *   - atan2 gives signed angle φ ∈ [-π, π]
 *   - acos only gives φ ∈ [0, π] (loses sign information)
 *   - Sign is crucial for distinguishing clockwise/counterclockwise rotation
 *   - Essential for correct gradient calculation
 *
 * Reference Implementation:
 *   external/gfnff/src/gfnff_helpers.f90:319-358 (valijklff function)
 *
 * Literature:
 *   M.P. Allen, D.J. Tildesley, "Computer Simulation of Liquids" (1987)
 *   Chapter 1.6: "Molecular Dynamics in Different Ensembles"
 *
 * @param i Index of first atom
 * @param j Index of second atom (central bond)
 * @param k Index of third atom (central bond)
 * @param l Index of fourth atom
 * @return Dihedral angle in radians, range [-π, π]
 */
double GFNFF::calculateDihedralAngle(int i, int j, int k, int l) const
{
    // Extract atomic positions from geometry matrix (stored in Angstrom)
    // m_geometry is Eigen::Matrix with shape (m_atomcount, 3)
    Eigen::Vector3d r_i = m_geometry.row(i).head<3>();  // Position of atom i
    Eigen::Vector3d r_j = m_geometry.row(j).head<3>();  // Position of atom j
    Eigen::Vector3d r_k = m_geometry.row(k).head<3>();  // Position of atom k
    Eigen::Vector3d r_l = m_geometry.row(l).head<3>();  // Position of atom l

    // Calculate bond vectors
    // v1: i→j bond vector
    // v2: j→k bond vector (central bond around which rotation occurs)
    // v3: k→l bond vector
    Eigen::Vector3d v1 = r_j - r_i;
    Eigen::Vector3d v2 = r_k - r_j;
    Eigen::Vector3d v3 = r_l - r_k;

    // Calculate cross products
    // n1 = v1 × v2: normal vector to plane i-j-k
    // n2 = v2 × v3: normal vector to plane j-k-l
    // The dihedral angle is the angle between these two planes
    Eigen::Vector3d n1 = v1.cross(v2);
    Eigen::Vector3d n2 = v2.cross(v3);

    // Calculate magnitudes
    double n1_norm = n1.norm();
    double n2_norm = n2.norm();
    double v2_norm = v2.norm();

    // Check for degenerate geometries (colinear atoms)
    // This occurs when three atoms are nearly linear, making the cross product ~0
    const double epsilon = 1.0e-10;
    if (n1_norm < epsilon || n2_norm < epsilon || v2_norm < epsilon) {
        // Colinear atoms → dihedral angle is undefined
        // Return 0.0 (this torsion will have minimal energy contribution)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::warn(fmt::format(
                "Degenerate dihedral angle for atoms {}-{}-{}-{} (colinear geometry)",
                i, j, k, l));
        }
        return 0.0;
    }

    // Normalize the normal vectors
    Vector n1_normalized = n1 / n1_norm;
    Vector n2_normalized = n2 / n2_norm;

    // Calculate dihedral angle using atan2 for proper sign
    // Formula: φ = atan2(|v₂|·(n1·v3), n1·n2)
    //
    // Derivation (from Fortran valijklff):
    //   c1 = n1·n2           (cosine component)
    //   c2 = |v₂|·(n1·v3)    (sine component with correct sign)
    //   φ = atan2(c2, c1)
    //
    // Physical meaning of signs:
    //   - Positive φ: right-handed rotation (looking down v2 axis)
    //   - Negative φ: left-handed rotation
    double cos_phi = n1_normalized.dot(n2_normalized);
    double sin_phi = v2_norm * n1_normalized.dot(v3);

    // Use atan2 for correct quadrant (returns angle in [-π, π])
    double phi = atan2(sin_phi, cos_phi);

    return phi;
}

// =============================================================================
// TORSION DAMPING FUNCTION
// =============================================================================

/**
 * Calculate distance-dependent damping function for torsion potential
 *
 * Scientific Background:
 * ---------------------
 * GFN-FF couples torsional rotation with bond stretching through a damping function.
 * This represents the physical reality that:
 *   - Stretched bonds → easier rotation (lower torsion barrier)
 *   - Compressed bonds → harder rotation (higher torsion barrier)
 *
 * Mathematical Formula:
 * --------------------
 * Damping function (Spicher & Grimme 2020, Supporting Information):
 *
 *   D(r) = 1 / [1 + exp(-α·(r/r₀ - 1))]
 *
 * where:
 *   r: current bond distance
 *   r₀: equilibrium bond distance (from covalent radii)
 *   α: steepness parameter (typically 16-20)
 *
 * Derivative (needed for gradient):
 *   dD/dr = α·D·(1 - D) / r₀
 *
 * Physical Interpretation:
 *   - r = r₀: D = 0.5 (normal damping)
 *   - r > r₀: D → 1 (reduced damping → lower barrier)
 *   - r < r₀: D → 0 (increased damping → higher barrier)
 *
 * Reference Implementation:
 *   external/gfnff/src/gfnff_engrad.F90:1234-1243 (gfnffdampt subroutine)
 *
 * Literature:
 *   S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 59, 15665 (2020)
 *   Supporting Information, Section S2.4: "Damping Functions"
 *
 * @param z1 Atomic number of first atom
 * @param z2 Atomic number of second atom
 * @param r_squared Squared distance r² in Angstrom²
 * @param damp Output: Damping value D(r) ∈ [0, 1]
 * @param damp_deriv Output: Derivative dD/dr in 1/Angstrom
 */
void GFNFF::calculateTorsionDamping(int z1, int z2, double r_squared,
                                     double& damp, double& damp_deriv) const
{
    // Get equilibrium distance from covalent radii table
    // r₀ = rcov(z1) + rcov(z2)
    // Covalent radii from GFN-FF parameter set (Spicher & Grimme 2020)
    double r0 = getCovalentRadius(z1) + getCovalentRadius(z2);

    // Current distance (from squared distance)
    double r = sqrt(r_squared);

    // Steepness parameter α (from Fortran gfnffdampt)
    // Typical value: 16-20 (controls how rapidly damping changes with distance)
    // Higher α → sharper transition
    const double alpha = 16.0;

    // Calculate normalized distance deviation
    // x = r/r₀ - 1
    // Physical meaning:
    //   x = 0:  bond at equilibrium
    //   x > 0:  bond stretched
    //   x < 0:  bond compressed
    double x = (r / r0) - 1.0;

    // Exponential argument: -α·x
    // Capped at ±20 to avoid numerical overflow/underflow
    double exp_arg = -alpha * x;
    if (exp_arg > 20.0) {
        // Very negative x → strongly compressed bond
        // exp(-α·x) → ∞, so D → 0 (maximum damping)
        damp = 0.0;
        damp_deriv = 0.0;
        return;
    }
    if (exp_arg < -20.0) {
        // Very positive x → strongly stretched bond
        // exp(-α·x) → 0, so D → 1 (minimum damping)
        damp = 1.0;
        damp_deriv = 0.0;
        return;
    }

    // Calculate damping function
    // D(r) = 1 / [1 + exp(-α·x)]
    double exp_val = exp(exp_arg);
    damp = 1.0 / (1.0 + exp_val);

    // Calculate derivative dD/dr
    // Using chain rule:
    //   dD/dr = dD/dx · dx/dr
    //   dD/dx = α·exp(-α·x) / [1 + exp(-α·x)]²
    //        = α·D·(1 - D)  (simplified form)
    //   dx/dr = 1/r₀
    //
    // Therefore:
    //   dD/dr = α·D·(1 - D) / r₀
    damp_deriv = alpha * damp * (1.0 - damp) / r0;

    // Numerical stability check
    // If damping is very close to 0 or 1, derivative can be numerically unstable
    if (damp < 1.0e-10 || damp > (1.0 - 1.0e-10)) {
        damp_deriv = 0.0;
    }
}

// =============================================================================
// TOPOLOGY-SPECIFIC HELPER FUNCTIONS (Claude Generated - January 8, 2026)
// =============================================================================

/**
 * @brief Detect C=O alpha carbon configuration
 *
 * Reference: gfnff_ini2.f90:alphaCO
 * Detects if torsion involves C(=O)-C bond (peptide backbone, esters, ketones)
 *
 * Fortran Logic:
 * ```fortran
 * logical function alphaCO(n,at,hyb,nb,pi,a,b)
 *     alphaCO = .false.
 *     if (pi(a) .ne. 0.and.hyb(b) .eq. 3.and.at(a) .eq. 6.and.at(b) .eq. 6) then
 *       no = 0
 *       do i = 1,nb(20,a)
 *         j = nb(i,a)
 *         if (at(j) .eq. 8.and.pi(j) .ne. 0.and.nb(20,j) .eq. 1) no = no+1
 *       end do
 *       if (no .eq. 1) alphaCO = .true.
 *     end if
 * end function
 * ```
 *
 * Physical Meaning:
 * - Detects C=O alpha carbon (e.g., in acetone, esters, peptide bonds)
 * - Atom a (j in torsion): Carbon with pi system (sp or sp2)
 * - Atom b (k in torsion): sp3 carbon
 * - Check: Does atom a have exactly 1 terminal oxygen (pi-bonded, CN=1)?
 * - If yes: This is C=O alpha carbon → multiply fij by 1.3
 *
 * @param atom_idx Atom to check (carbon with pi system)
 * @param other_idx Other atom in central bond (should be sp3 carbon)
 * @param atoms Atomic numbers
 * @param hybridization Hybridization states (1=sp, 2=sp2, 3=sp3)
 * @param bond_list Bond connectivity
 * @return true if C=O alpha carbon detected
 */
// Count topological neighbours of an atom (= Fortran nb(20,a)) from the bond list.
// Claude Generated (Jul 2026)
static int countBonds(int atom_idx, const std::vector<std::pair<int,int>>& bond_list)
{
    int n = 0;
    for (const auto& b : bond_list) {
        if (b.first == atom_idx || b.second == atom_idx) n++;
    }
    return n;
}

// Does carbon `c` bear exactly one terminal pi-bonded oxygen (a carbonyl =O)?
// Mirrors the inner loop of Fortran alphaCO/amide: at(j)==8, pi(j)!=0, nb(20,j)==1.
// Claude Generated (Jul 2026)
static bool hasTerminalCarbonylO(int c,
                                 const std::vector<int>& atoms,
                                 const std::vector<int>& pi_fragments,
                                 const std::vector<std::pair<int,int>>& bond_list)
{
    int no = 0;
    for (const auto& bond : bond_list) {
        int j = -1;
        if (bond.first == c) j = bond.second;
        else if (bond.second == c) j = bond.first;
        else continue;
        if (j < 0 || j >= static_cast<int>(atoms.size())) continue;
        if (atoms[j] == 8 && j < static_cast<int>(pi_fragments.size()) && pi_fragments[j] != 0
            && countBonds(j, bond_list) == 1) {
            no++;
        }
    }
    return no == 1;
}

// Faithful port of Fortran alphaCO(n,at,hyb,nb,pi,a,b) (gfnff_ini2.f90).
// Symmetric: true if one central atom is a pi C bearing a terminal =O and the
// other is an sp3 carbon (peptide/ketone alpha carbon). Uses piadr (pi_fragments),
// NOT hybridization, for the pi-membership test — matching the reference exactly.
// Claude Generated (Jul 2026): was hyb-based + missing the pi(=O) check.
static bool isAlphaCO(int a, int b,
                      const std::vector<int>& atoms,
                      const std::vector<int>& hybridization,
                      const std::vector<int>& pi_fragments,
                      const std::vector<std::pair<int,int>>& bond_list)
{
    const int n = static_cast<int>(atoms.size());
    if (a < 0 || a >= n || b < 0 || b >= n) return false;
    auto pi = [&](int x){ return x < static_cast<int>(pi_fragments.size()) && pi_fragments[x] != 0; };

    // branch 1: a is the pi C(=O), b is sp3 C
    if (pi(a) && hybridization[b] == 3 && atoms[a] == 6 && atoms[b] == 6) {
        if (hasTerminalCarbonylO(a, atoms, pi_fragments, bond_list)) return true;
    }
    // branch 2: b is the pi C(=O), a is sp3 C
    if (pi(b) && hybridization[a] == 3 && atoms[b] == 6 && atoms[a] == 6) {
        if (hasTerminalCarbonylO(b, atoms, pi_fragments, bond_list)) return true;
    }
    return false;
}

/**
 * @brief Detect amide nitrogen configuration
 *
 * Reference: gfnff_ini2.f90:amide
 * Detects sp2 nitrogen bonded to exactly 1 pi-bonded carbon (peptide bond)
 *
 * Fortran Logic:
 * ```fortran
 * logical function amide(n,at,hyb,nb,pi,a)
 *     amide = .false.
 *     if (at(a) .eq. 7.and.hyb(a) .eq. 2) then  ! sp2 nitrogen
 *       nc = 0
 *       do i = 1,nb(20,a)
 *         j = nb(i,a)
 *         if (at(j) .eq. 6.and.pi(j) .ne. 0) nc = nc+1
 *       end do
 *       if (nc .eq. 1) amide = .true.
 *     end if
 * end function
 * ```
 *
 * Physical Meaning:
 * - Detects amide nitrogen (peptide bonds, amides)
 * - Atom must be sp2 nitrogen
 * - Check: Does it have exactly 1 pi-bonded carbon neighbor?
 * - If yes: This is amide → multiply fij by 1.3
 *
 * @param atom_idx Atom to check
 * @param atoms Atomic numbers
 * @param hybridization Hybridization states (1=sp, 2=sp2, 3=sp3)
 * @param bond_list Bond connectivity
 * @return true if amide nitrogen detected
 */
// Faithful port of Fortran amide(n,at,hyb,nb,pi,a) (gfnff_ini2.f90).
// True iff `a` is an sp3 nitrogen in a pi-system (piadr!=0) bonded to exactly one
// pi-carbon that itself bears a terminal carbonyl =O. Uses piadr (pi_fragments)
// and hyb==3 — NOT hyb==2 — matching the reference exactly.
// Claude Generated (Jul 2026): the old version required hyb==2, checked pi via
// hybridization, and omitted the carbonyl(=O) test, so it missed real amide N
// (e.g. glycoluril/cucurbituril), skipping the fij*1.3 and CB7 f1 corrections.
static bool isAmide(int atom_idx,
                    const std::vector<int>& atoms,
                    const std::vector<int>& hybridization,
                    const std::vector<int>& pi_fragments,
                    const std::vector<std::pair<int,int>>& bond_list)
{
    const int n = static_cast<int>(atoms.size());
    if (atom_idx < 0 || atom_idx >= n) return false;

    // Fortran: if (pi(a).eq.0 .or. hyb(a).ne.3 .or. at(a).ne.7) return
    const bool pi_a = atom_idx < static_cast<int>(pi_fragments.size()) && pi_fragments[atom_idx] != 0;
    if (!pi_a || hybridization[atom_idx] != 3 || atoms[atom_idx] != 7) return false;

    // Count pi-carbon neighbours (at==6, pi!=0); remember the single one (ic)
    int nc = 0, ic = -1;
    for (const auto& bond : bond_list) {
        int j = -1;
        if (bond.first == atom_idx) j = bond.second;
        else if (bond.second == atom_idx) j = bond.first;
        else continue;
        if (j < 0 || j >= n) continue;
        if (atoms[j] == 6 && j < static_cast<int>(pi_fragments.size()) && pi_fragments[j] != 0) {
            nc++;
            ic = j;
        }
    }

    // Exactly one pi-C, and that carbon bears a terminal pi =O -> amide
    return (nc == 1 && hasTerminalCarbonylO(ic, atoms, pi_fragments, bond_list));
}

// =============================================================================
// TORSION PARAMETER LOOKUP
// =============================================================================

/**
 * Get GFN-FF torsion parameters for atom quartet i-j-k-l
 *
 * Scientific Background:
 * ---------------------
 * Torsion parameters in GFN-FF are assigned based on:
 *   1. Hybridization of central atoms j and k
 *   2. Element types of all four atoms
 *   3. Topology (ring membership, conjugation)
 *
 * Parameter Assignment Strategy (Spicher & Grimme 2020):
 * ------------------------------------------------------
 *
 * A. Periodicity (n):
 *    - sp³-sp³: n = 3 (threefold barrier, e.g., ethane)
 *    - sp²-sp²: n = 2 (twofold barrier, cis/trans isomerization)
 *    - sp²-sp³: n = 2 or 3 (depends on conjugation)
 *    - sp-X:    n = 1 (onefold barrier)
 *
 * B. Barrier Height (V):
 *    - Look up from element-specific table
 *    - Typical values:
 *      * C(sp³)-C(sp³): ~1.5 kcal/mol
 *      * C(sp²)-C(sp²): ~3-5 kcal/mol (conjugated)
 *      * C(sp²)=C(sp²): ~45 kcal/mol (π-bond rotation!)
 *
 * C. Phase Shift (φ₀):
 *    - Typically 0° for sp³-sp³ (staggered minimum)
 *    - Typically 180° for conjugated systems (planar minimum)
 *
 * D. Corrections:
 *    - Ring strain: Reduce barrier in small rings (3-, 4-membered)
 *    - Conjugation: Increase barrier (prefers planarity)
 *    - Hyperconjugation: Subtle barrier modulation
 *
 * Reference Implementation:
 *   external/gfnff/src/gfnff_ini2.f90 (torsion parameter assignment)
 *
 * Literature:
 *   S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 59, 15665 (2020)
 *   Section "Torsion Potentials" and Supporting Information
 *
 * @param z_i Atomic number of first atom
 * @param z_j Atomic number of second atom (central bond)
 * @param z_k Atomic number of third atom (central bond)
 * @param z_l Atomic number of fourth atom
 * @param hyb_j Hybridization of atom j (1=sp, 2=sp2, 3=sp3)
 * @param hyb_k Hybridization of atom k (1=sp, 2=sp2, 3=sp3)
 * @return GFN-FF torsion parameters (barrier, periodicity, phase, improper flag)
 */
GFNFF::GFNFFTorsionParams GFNFF::getGFNFFTorsionParameters(
    int z_i, int z_j, int z_k, int z_l,
    int hyb_j, int hyb_k,
    double qa_j, double qa_k,
    double cn_i, double cn_l,
    bool in_ring, int ring_size,
    int i_atom_idx, int j_atom_idx, int k_atom_idx, int l_atom_idx,
    int bond_type) const
{
    GFNFFTorsionParams params;

    // Default: proper torsion (not improper)
    params.is_improper = false;
    params.fij_corrected = 0.0;
    params.fkl_corrected = 0.0;
    params.fqq = 1.0;

    // ==========================================================================
    // STEP 1: Determine periodicity and phase (CORRECTED Dec 2025)
    // ==========================================================================
    // Reference: gfnff_ini.f90:1838-1855
    // CRITICAL: Acyclic default is phi0 = 180° = π (line 1839)
    //
    // Physical basis:
    //   - Acyclic: trans configuration (180°) is typical minimum
    //   - sp³-sp³: Threefold symmetry (n=3), trans minimum
    //   - sp²-sp²: Planar/conjugated → twofold (n=2), trans minimum
    //   - Rings: Different phi0 based on ring size (see ring case below)

    // DEFAULT for ACYCLIC (gfnff_ini.f90:1839-1840)
    params.periodicity = 1;         // Default
    params.phase_shift = M_PI;      // phi0 = 180° (trans) - ACYCLIC DEFAULT!

    // Claude Generated (Jan 25, 2026): Use pi-fragment data to determine periodicity
    // This ensures ring bonds in aromatic systems (like Caffeine N-C) use n=2
    // despite local CN=3 (sp3) markings.
    // pi_atoms_final, not pi_fragments — the torsion setup runs after the reference's
    // `piadr = itmp` (gfnff_ini.f90:1016). See the note on is_in_pi_fr below.
    const TopologyInfo& t_info = getCachedTopology();
    bool j_is_pi = false, k_is_pi = false;
    if (j_atom_idx >= 0 && k_atom_idx >= 0
        && static_cast<int>(t_info.pi_atoms_final.size()) == m_atomcount) {
        j_is_pi = t_info.pi_atoms_final[j_atom_idx] > 0;
        k_is_pi = t_info.pi_atoms_final[k_atom_idx] > 0;
    }

    // ACYCLIC periodicity, gfnff_ini.f90:1727-1748. These are INDEPENDENT ifs in the
    // reference and later ones OVERRIDE earlier ones; curcuma had them as an else-if
    // chain with two extra conditions. Claude Generated (Sep 2026, GMTKN55
    // YBDE18/nf3-ch2):
    //   * the leading "both atoms pi -> nrot = 2" has no counterpart at all — the
    //     reference keys nrot = 2 on the BOND type, not on the two atoms;
    //   * `btyp == 2` was additionally gated on both centres being sp2, which the
    //     reference does not require. An sp3 nitrogen on an sp2 partner is btyp = 2
    //     through the N-sp2 rule (:1108-1109), so the F3N-CH2 ylide's six torsions must
    //     get nrot = 2; curcuma left them at 1, worth 0.11 kcal/mol.
    // The nrot = 2 gate on bond_type is what keeps a metal M-C bond (btyp = 5) at
    // nrot = 1, which is why the Jul 2026 fix introduced it; that part is preserved.
    // The pi-sp3 rule still requires the sp2 partner to be a pi atom (piadr > 0).
    params.periodicity = 1;
    params.phase_shift = M_PI;      // phi0 = 180 deg (trans) throughout the acyclic case
    if (hyb_j == 3 && hyb_k == 3) params.periodicity = 3;               // Me case
    if (bond_type == 2) params.periodicity = 2;                          // pi central bond
    if ((j_is_pi && !k_is_pi && hyb_k == 3)
        || (k_is_pi && !j_is_pi && hyb_j == 3)) params.periodicity = 3;  // pi-sp3

    // ==========================================================================
    // STEP 2: Calculate force constant using GFN-FF formula (CORRECTED Dec 2025)
    // ==========================================================================
    // Reference: gfnff_ini.f90:1896
    // Formula: fctot = (f1 + 10*torsf[2]*f2) * fqq * fij * fkl
    // CRITICAL: Result is in HARTREE, not kcal/mol!

    // GFN-FF constants (from gfnff_param.f90:742-753) - runtime tables (Sep 2026, rev-gfnff)
    const auto& tors_angewChem2020 = T().tors;
    const auto& tors2_angewChem2020 = T().tors2;
    const double torsf_single = T().gen.torsf_single;
    const double torsf_pi = T().gen.torsf_pi;       // Pi bond scaling
    const double fcthr = T().gen.fcthr;        // Force constant threshold (Hartree)
    const double FR3 = T().gen.fr3, FR4 = T().gen.fr4, FR5 = T().gen.fr5, FR6 = T().gen.fr6;

    // Bounds check
    if (z_i < 1 || z_i > 86 || z_j < 1 || z_j > 86 ||
        z_k < 1 || z_k > 86 || z_l < 1 || z_l > 86) {
        params.barrier_height = 0.0;
        return params;
    }

    // ---------------------------------------------------------------------------
    // (A) Central bond contribution: fij = tors[Z_j] * tors[Z_k]
    // ---------------------------------------------------------------------------
    double fij = tors_angewChem2020[z_j - 1] * tors_angewChem2020[z_k - 1];

    // Check threshold and negative values (gfnff_ini.f90:1767-1768)
    if (fij < fcthr || tors_angewChem2020[z_j - 1] < 0.0 || tors_angewChem2020[z_k - 1] < 0.0) {
        params.barrier_height = 0.0;
        return params;
    }

    // NOTE (Jan 8, 2026): Hydrogen count correction is applied later at line ~526
    // using proper neighbor list counting (section E: "Hydrogen count refinement")

    // ---------------------------------------------------------------------------
    // (B) Outer atom contribution: fkl = tors2[Z_i] * tors2[Z_l]
    // ---------------------------------------------------------------------------
    // CORRECTED (Feb 10, 2026): Reordered to match Fortran gfnff_ini.f90:1832-1839
    // Fortran order: base → saturated N (RESET) → threshold → CN correction
    // Previous Curcuma order had CN correction BEFORE threshold (wrong!)

    double fkl_base = tors2_angewChem2020[z_i - 1] * tors2_angewChem2020[z_l - 1];
    double fkl = fkl_base;

    // Get topology for pi-system detection and hybridization
    const TopologyInfo& topo_outer = getCachedTopology();
    const auto& bond_list_outer = getCachedBondList();

    // Get hybridization of outer atoms i and l from topology
    int hyb_i = 0, hyb_l = 0;
    if (i_atom_idx >= 0 && i_atom_idx < static_cast<int>(topo_outer.hybridization.size())) {
        hyb_i = topo_outer.hybridization[i_atom_idx];
    }
    if (l_atom_idx >= 0 && l_atom_idx < static_cast<int>(topo_outer.hybridization.size())) {
        hyb_l = topo_outer.hybridization[l_atom_idx];
    }

    // Lambda to check if nitrogen atom is NOT in pi-system (Fortran "piadr(kk) == 0")
    //
    // CORRECTED (Sep 2026): this used to reimplement pi-membership with two heuristics
    // (any bond with pibo > 0.1, or any sp/sp2 neighbour). The Fortran does not do that -
    // by the time the torsion loop runs, gfnff_ini.f90:1016 has already REPLACED piadr with
    // itmp, a plain atom-indexed flag set for both ends of every bond inside a solved
    // pi-system. (Only the uses BEFORE that line, e.g. the EEQ dgam branch at :650, see the
    // well-known index-cutoff form of piadr - see Known Issue #11.) The heuristics disagree
    // exactly where it matters: a nitrogen kept OUT of the pi-system but still surrounded by
    // sp2 ring carbons - e.g. the Na-coordinated pyrrole N of S30L-CI 29 - was reported as
    // "in pi" and never got the 0.5 reduction, leaving 14 torsions at twice the reference FC.
    auto is_nitrogen_not_pi = [&](int atom_idx, int z_atom) -> bool {
        if (z_atom != 7) return false;  // Must be nitrogen
        if (atom_idx < 0 || atom_idx >= m_atomcount) return false;
        if (static_cast<int>(topo_outer.pi_atoms_final.size()) != m_atomcount) return false;
        return topo_outer.pi_atoms_final[atom_idx] == 0;
    };

    // Nitrogen reduction: RESET fkl to base*0.5 (NOT cumulative multiply!)
    // Reference: gfnff_ini.f90:1833-1834
    //   if (at(kk).eq.7.and.piadr(kk).eq.0) fkl = tors2(kk)*tors2(ll)*0.5
    //   if (at(ll).eq.7.and.piadr(ll).eq.0) fkl = tors2(kk)*tors2(ll)*0.5
    // NOTE: Both lines reset to the SAME value (base*0.5), so double-N gives base*0.5 not base*0.25
    if (is_nitrogen_not_pi(i_atom_idx, z_i)) {
        fkl = fkl_base * 0.5;
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("  fkl nitrogen RESET (atom {}): base*0.5 = {:.6f}", i_atom_idx, fkl));
        }
    }
    if (is_nitrogen_not_pi(l_atom_idx, z_l)) {
        fkl = fkl_base * 0.5;
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("  fkl nitrogen RESET (atom {}): base*0.5 = {:.6f}", l_atom_idx, fkl));
        }
    }

    // Threshold check BEFORE CN correction (gfnff_ini.f90:1835-1836)
    // Note: Fortran checks tors(at(kk)) < 0 (central bond param of outer atoms), not tors2
    if (fkl < fcthr || tors_angewChem2020[z_i - 1] < 0.0 || tors_angewChem2020[z_l - 1] < 0.0) {
        params.barrier_height = 0.0;
        return params;
    }

    // CN-dependent scaling AFTER threshold (gfnff_ini.f90:1839)
    // Uses integer neighbor count nb(20,i), not fractional D3 CN
    double cn_product = cn_i * cn_l;
    if (cn_product > 0.01) {  // Avoid division by zero
        fkl *= std::pow(cn_product, -0.14);
    }

    // Hypervalent enhancement for outer atoms (gfnff_ini.f90:1920)
    //   if (hyb(kk).eq.5.or.hyb(ll).eq.5) fkl = fkl*1.5d0
    if (hyb_i == 5 || hyb_l == 5) {
        fkl *= 1.5;
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("  fkl hypervalent enhancement: ×1.5");
        }
    }

    // ---------------------------------------------------------------------------
    // (C) Base force constant: f1 (hybridization-dependent)
    // ---------------------------------------------------------------------------
    // Claude Generated (Jan 21, 2026): CRITICAL FIX - Pi-system aware hybridization
    //
    // Problem: Raw hybridization from CN thresholds marks aromatic N as sp3 (CN~3),
    // but for torsion barriers, aromatic atoms should be treated as sp2.
    //
    // Solution: Check pi-bond order BEFORE f1 calculation. If the central bond
    // has significant pi-character (pibo > 0.1), treat both atoms as sp2.
    //
    // Reference: XTB uses piadr (pi-system address) to determine if atoms are in
    // a conjugated system. This is equivalent to checking pibo > 0.
    //
    // Impact: Reduces f1 from 1.0 to 0.2 for N-containing aromatic bonds,
    // fixing the 5× torsion energy overestimation.

    double f1 = torsf_single;  // Default = 1.0

    // Get effective hybridization (considering pi-system participation)
    const TopologyInfo& topo = getCachedTopology();

    // Direct mirror of the reference's piadr(atom) > 0 AS SEEN BY THE TORSION LOOP.
    // Claude Generated (Jul 2026; array corrected Sep 2026): the reference overwrites
    // its pi array right after the Hückel section — `piadr = itmp` (gfnff_ini.f90:1016),
    // where itmp marks both ends of every bond that lies inside a SOLVED pi-system
    // (:1005-1010). The torsion setup runs long after that line, so every piadr test in
    // it reads the post-Hückel membership, which is what pi_atoms_final holds; the
    // pre-Hückel candidate list (pi_fragments) is strictly larger. The difference is not
    // academic: pi_fragments also contains "picon" atoms — an N/O/F/S/Cl with any sp or
    // sp2 NEIGHBOUR — and a transition metal with three neighbours has hyb=2, so every
    // amine/phosphine/ether donor on such a metal is a pre-Hückel pi candidate while the
    // Hückel never solves it (the metal itself is not a candidate, so the donor is a
    // one-atom system). Reading the wrong array applied the acyclic pi-sp3 rule (f1=0.5
    // instead of 1.0) to 12 extra torsions of MOR41 PR41, a 0.56 kcal/mol error.
    auto is_in_pi_fr = [&](int atom_idx, int /*z_atom*/) -> bool {
        if (atom_idx < 0 || atom_idx >= m_atomcount) return false;
        if (static_cast<int>(topo.pi_atoms_final.size()) != m_atomcount) return false;
        return topo.pi_atoms_final[atom_idx] > 0;
    };

    int eff_hyb_j = hyb_j;
    int eff_hyb_k = hyb_k;

    if (is_in_pi_fr(j_atom_idx, z_j) && eff_hyb_j == 3) eff_hyb_j = 2;
    if (is_in_pi_fr(k_atom_idx, z_k) && eff_hyb_k == 3) eff_hyb_k = 2;

    // Acyclic sp3-sp3 case (most common)
    if (eff_hyb_j == 3 && eff_hyb_k == 3) {
        // Ethane-like: keep f1 = 1.0
        // Special cases for heteroatoms (simplified from lines 1857-1879):
        // param%group(Z), not a hand-written map. Claude Generated (Sep 2026, GMTKN55
        // HEAVYSB11): the old expression recognised only N/P as group 5 and O/S as group
        // 6, so As, Sb, Bi, Se and Te fell through as group 0 and the SP3-specials never
        // fired for them. Sb2Me4's Sb-Sb torsion kept the default instead of nrot = 3,
        // phi0 = 60, f1 = 3.0 — 0.25 kcal/mol, and the same for As2Me4, H2Se2, Te2Me2.
        auto group_of_z = [](int z) {
            return (z >= 1 && z <= 86) ? GFNFFParameters::periodic_group[z - 1] : 0;
        };
        int group_j = group_of_z(z_j);
        int group_k = group_of_z(z_k);

        if (group_j == 6 && group_k == 6) {
            // O-O, S-S: higher barrier, nrot=2, phi0=90° (gfnff_ini.f90:1873-1879)
            f1 = 5.0;
            params.periodicity = 2;
            params.phase_shift = 90.0 * M_PI / 180.0;
            if (z_j >= 16 && z_k >= 16) f1 = 25.0;  // S-S
        }
        else if (group_j == 5 && group_k == 5) {
            // N-N, P-P: nrot=3, phi0=60° (gfnff_ini.f90:1859-1863)
            f1 = 3.0;
            params.periodicity = 3;
            params.phase_shift = 60.0 * M_PI / 180.0;
        }
        else if ((group_j == 5 && group_k == 6) || (group_j == 6 && group_k == 5)) {
            // N-O or O-N mixed bond: nrot=2, phi0=90° (gfnff_ini.f90:1865-1871)
            f1 = 1.0;
            params.periodicity = 2;
            params.phase_shift = 90.0 * M_PI / 180.0;
            if (z_j >= 15 && z_k >= 15) {
                f1 = 20.0;  // P-S case
            }
        }
    }
    // Pi-sp3 mixed (lines 1843-1854) — ACYCLIC ONLY (Fortran gfnff_ini.f90:1733-1744
    // is in the `else` of `if (lring)`). For a RING torsion this f1=0.5 must NOT apply:
    // the ring case keeps f1=torsf_single (1.0) which is then scaled by the pi-system 0.55,
    // matching Fortran's f1=1.0*0.55=0.55 (native f1=0.5*0.55=0.275 was exactly half).
    // Claude Generated (June 2026).
    // pi gate (Jul 24, 2026): matches the periodicity gate above — the Fortran pi-sp3
    // f1=0.5 requires the sp2 atom to be in a pi system (piadr>0). A non-pi sp2 atom
    // (transition metal, hyb=2 but piadr=0) keeps the default f1=torsf_single=1.0.
    else if (!in_ring && ((eff_hyb_j == 2 && eff_hyb_k == 3 && j_is_pi)
                          || (eff_hyb_j == 3 && eff_hyb_k == 2 && k_is_pi))) {
        f1 = 0.5;
        if (z_j == 7 || z_k == 7) f1 = 0.2;  // Nitrogen lowers barrier
    }
    // sp2-sp2 conjugated (keep f1 = 1.0, will be scaled by 0.55 later if pibo > 0)
    else if (eff_hyb_j == 2 && eff_hyb_k == 2) {
        // For sp2-sp2 (aromatic/conjugated), f1 = 1.0 but will be scaled by 0.55 when pibo > 0
        // This is handled later in the pi-system contribution section
        f1 = torsf_single;  // 1.0
    }


    // ---------------------------------------------------------------------------
    // (D) Pi system contribution: f2 (IMPLEMENTED Jan 18, 2026)
    // ---------------------------------------------------------------------------
    // Reference: gfnff_ini.f90:1900-1907
    //   if (pibo(m) .gt. 0) then
    //     f2 = pibo(m)*exp(-2.5d0*(1.24d0-pibo(m))**14)  ! decrease to very small values for P < 0.3
    //     if (piadr(kk) .eq. 0.and.at(kk) .gt. 10) f2 = f2*1.3  ! heavy non-pi outer atoms
    //     if (piadr(ll) .eq. 0.and.at(ll) .gt. 10) f2 = f2*1.3
    //     f1 = f1*0.55  ! CRITICAL: scale f1 down when pi-bond present!
    //   end if
    //
    // Physical meaning:
    // - pibo = pi bond order from Hückel calculation (0-1, benzene ~0.67)
    // - For aromatic/conjugated systems, the pi contribution (f2) adds significantly to the barrier
    // - The exponential cutoff ensures low-pibo bonds (< 0.3) don't contribute
    // - Heavy outer atoms increase the pi effect (1.3× scaling each)
    // - When pi-system exists, f1 is scaled by 0.55 to balance the large f2 contribution

    double f2 = 0.0;  // Default for single bonds (no pi character)
    double central_pibo = 0.0;  // pi bond order of the central bond (for the CB7 rule)

    // Get pi bond order from cached topology
    if (j_atom_idx >= 0 && k_atom_idx >= 0 && j_atom_idx < m_atomcount && k_atom_idx < m_atomcount) {
        const TopologyInfo& topo = getCachedTopology();

        if (!topo.pi_bond_orders.empty()) {
            int pibo_idx = lin(j_atom_idx, k_atom_idx);

            if (pibo_idx >= 0 && pibo_idx < static_cast<int>(topo.pi_bond_orders.size())) {
                double pibo = topo.pi_bond_orders[pibo_idx];
                central_pibo = pibo;

                if (pibo > 0.0) {
                    // Calculate f2 using exponential cutoff formula
                    // This decreases to very small values for pibo < 0.3
                    double diff = 1.24 - pibo;
                    double exp_term = std::exp(-2.5 * std::pow(diff, 14));
                    f2 = pibo * exp_term;

                    // Heavy atom correction: if outer atoms are NOT in pi system but are heavy (Z > 10),
                    // the pi bond order becomes more significant → scale f2 by 1.3 for each
                    // Reference: gfnff_ini.f90:1904-1905
                    //   if (piadr(kk) .eq. 0.and.at(kk) .gt. 10) f2 = f2*1.3
                    //   if (piadr(ll) .eq. 0.and.at(ll) .gt. 10) f2 = f2*1.3
                    //
                    // CRITICAL FIX (January 26, 2026): Must check if outer atoms are NOT in pi-system
                    // Physical basis:
                    // - Heavy atoms (Cl, Br, S, etc.) outside conjugated system polarize pi-bonds
                    // - This increases torsion barriers in aromatic systems
                    // - But if heavy atom is IN the pi-system (e.g., aromatic S), no extra effect
                    //
                    // Check outer atom i: heavy AND not in pi-system
                    if (z_i > 10 && !is_in_pi_fr(i_atom_idx, z_i)) {
                        f2 *= 1.3;
                        if (CurcumaLogger::get_verbosity() >= 3) {
                            CurcumaLogger::info(fmt::format("  Heavy non-pi outer atom {} (Z={}): f2 ×1.3", i_atom_idx, z_i));
                        }
                    }

                    // Check outer atom l: heavy AND not in pi-system
                    if (z_l > 10 && !is_in_pi_fr(l_atom_idx, z_l)) {
                        f2 *= 1.3;
                        if (CurcumaLogger::get_verbosity() >= 3) {
                            CurcumaLogger::info(fmt::format("  Heavy non-pi outer atom {} (Z={}): f2 ×1.3", l_atom_idx, z_l));
                        }
                    }

                    // NOTE: the companion `f1 = f1*0.55` of the same reference block is
                    // deliberately NOT applied here — it is applied once, just before
                    // fctot, so that it scales whatever f1 the ring / pi-sp3 / SP3-special
                    // blocks below finally settle on. See the comment there.
                    if (CurcumaLogger::get_verbosity() >= 3) {
                        CurcumaLogger::info(fmt::format("  Pi-bond correction: pibo={:.4f}, f2={:.6f}",
                                                         pibo, f2));
                    }
                }
            }
        }
    }

    // ---------------------------------------------------------------------------
    // (E) Hydrogen count refinement (FIXED Jan 8, 2026 - from reference: gfnff_ini.f90:1778-1786)
    // ---------------------------------------------------------------------------
    // fij = fij * (nhi * nhj)^0.07 where nhi/nhj = 1 + number of H atoms attached to j/k
    // This accounts for H-substitution effects on torsion barriers (steric/hyperconjugation)
    //
    // CRITICAL FIX: Use bond list instead of neighbor_lists
    // Previous implementation relied on getCachedTopology().neighbor_lists which wasn't
    // populated at parameter generation time, causing f_hydrogen to always be 1.0
    //
    // Reference: Fortran gfnff_ini.f90:1805
    //   nhi = 1
    //   do ineig = 1,topo%nb(20,ii)
    //     if (at(topo%nb(ineig,ii)) .eq. 1) nhi = nhi+1
    //   end do
    //   fij = fij*(dble(nhi)*dble(nhj))**0.07

    int nhi = 1, nhj = 1;  // Default: 1 (Fortran convention - central atom counts as 1)

    if (j_atom_idx >= 0 && k_atom_idx >= 0 && j_atom_idx < m_atomcount && k_atom_idx < m_atomcount) {
        // Count H neighbors using bond list (always available, doesn't depend on topology cache)
        const auto& bond_list = getCachedBondList();
        for (const auto& bond : bond_list) {
            // Check if bond connects j_atom to an H
            if ((bond.first == j_atom_idx && bond.second < m_atoms.size() && m_atoms[bond.second] == 1) ||
                (bond.second == j_atom_idx && bond.first < m_atoms.size() && m_atoms[bond.first] == 1)) {
                nhi++;
            }
            // Check if bond connects k_atom to an H
            if ((bond.first == k_atom_idx && bond.second < m_atoms.size() && m_atoms[bond.second] == 1) ||
                (bond.second == k_atom_idx && bond.first < m_atoms.size() && m_atoms[bond.first] == 1)) {
                nhj++;
            }
        }

        // Apply H-count correction (gfnff_ini.f90:1805)
        double h_scaling = std::pow(static_cast<double>(nhi * nhj), 0.07);
        fij *= h_scaling;

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("  H-count correction: atom j={} (nhi={}), atom k={} (nhj={}), scaling={:.4f}",
                                             j_atom_idx, nhi, k_atom_idx, nhj, h_scaling));
        }
    }

    // ---------------------------------------------------------------------------
    // (E2) Topology-specific fij corrections (NEW - Claude Generated Jan 8, 2026)
    // ---------------------------------------------------------------------------
    // Reference: Fortran gfnff_ini.f90:1807-1811
    // These corrections account for conjugation and resonance effects in specific
    // functional groups (peptides, carbonyls) that modulate torsion barriers
    //
    // Fortran reference:
    //   ! amides and alpha carbons in peptides/proteins
    //   if (alphaCO(nat,at,hyb,topo%nb,piadr,ii,jj)) fij = fij*1.3d0
    //   if (amide(nat,at,hyb,topo%nb,piadr,ii).and.hyb(jj) .eq. 3.and.at(jj) .eq. 6) fij = fij*1.3d0
    //   if (amide(nat,at,hyb,topo%nb,piadr,jj).and.hyb(ii) .eq. 3.and.at(ii) .eq. 6) fij = fij*1.3d0
    //
    // Physical basis:
    // - alphaCO: C=O alpha carbon has partial double bond character → stiffer rotation
    // - amide: Peptide N-C(=O) bond has resonance → restricted rotation
    //
    // Expected impact:
    // - Increases V parameters by ~1.3× for affected bonds
    // - Brings V from 0.151 Eh → ~0.20 Eh (combined with other corrections)
    // - Enables removal of 0.5 factor workaround when all corrections complete

    if (j_atom_idx >= 0 && k_atom_idx >= 0 &&
        j_atom_idx < m_atomcount && k_atom_idx < m_atomcount) {

        // Get cached data for topology checks
        const auto& bond_list = getCachedBondList();
        const TopologyInfo& topo = getCachedTopology();

        // The reference's amide()/alphaCO() take piadr, and the torsion setup runs after
        // `piadr = itmp` (gfnff_ini.f90:1016) — so the POST-Hückel membership. Claude
        // Generated (Sep 2026); falls back to the candidate list only if the Hückel never
        // ran (pi_atoms_final then unallocated).
        const std::vector<int>& pi_piadr =
            (static_cast<int>(topo.pi_atoms_final.size()) == m_atomcount)
                ? topo.pi_atoms_final : topo.pi_fragments;

        // Hybridization bounds check
        if (j_atom_idx < topo.hybridization.size() && k_atom_idx < topo.hybridization.size()) {
            int hyb_j = topo.hybridization[j_atom_idx];
            int hyb_k = topo.hybridization[k_atom_idx];

            // 1. alphaCO correction (gfnff_ini.f90:1678): fij *= 1.3
            //    isAlphaCO is symmetric (checks both central atoms internally).
            if (isAlphaCO(j_atom_idx, k_atom_idx, m_atoms, topo.hybridization, pi_piadr, bond_list)) {
                fij *= 1.3;
                if (CurcumaLogger::get_verbosity() >= 3) {
                    CurcumaLogger::info("  alphaCO correction: fij *= 1.3 (C=O alpha carbon detected)");
                }
            }

            // 2. Amide corrections (gfnff_ini.f90:1679-1680): fij *= 1.3
            //    amide(N) with the OTHER central atom an sp3 carbon.
            if (isAmide(j_atom_idx, m_atoms, topo.hybridization, pi_piadr, bond_list) &&
                z_k == 6 && hyb_k == 3) {
                fij *= 1.3;
                if (CurcumaLogger::get_verbosity() >= 3) {
                    CurcumaLogger::info("  amide correction (j->k): fij *= 1.3 (peptide bond detected)");
                }
            }
            if (isAmide(k_atom_idx, m_atoms, topo.hybridization, pi_piadr, bond_list) &&
                z_j == 6 && hyb_j == 3) {
                fij *= 1.3;
                if (CurcumaLogger::get_verbosity() >= 3) {
                    CurcumaLogger::info("  amide correction (k->j): fij *= 1.3 (peptide bond detected)");
                }
            }
        }

    }

    // 3. Hypervalent bond correction (Fortran gfnff_ini.f90:1811,
    //    "if (btyp(m) .eq. 4) fij = fij*0.2d0"), applied LAST, after the alphaCO and amide
    //    scalings, exactly as in the reference.
    //    IMPLEMENTED (Sep 2026). It had been deferred as "rare in organic molecules" and
    //    could not have worked anyway: classifyBondType() folded hyb 5 onto 3, so btyp=4 was
    //    unreachable until that fold was removed (Known Issue #15). Its absence multiplied
    //    every torsion across a hypervalent centre by 5: disulfuric acid H2S2O7 (GMTKN55
    //    ICONF and PArel, S is hyb=5) had all twelve of its torsions at exactly 5x the
    //    reference force constant, 12.6 kcal/mol on the molecule.
    if (bond_type == 4) {
        fij *= 0.2;
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("  hypervalent central bond (btyp=4): fij *= 0.2");
        }
    }

    // ---------------------------------------------------------------------------
    // (F) Metal classification checks (NEW - from reference: gfnff_ini.f90:1751-1752)
    // ---------------------------------------------------------------------------
    // Skip high-coordinate metals: no HC metals with >4 neighbors.
    // CORRECTED (Sep 2026): the reference tests `param%metal(Z) > 1`, i.e. only a
    // TRANSITION metal (metal_type == 2); a main-group metal (metal_type == 1) is not
    // skipped however high its coordination. Curcuma used topo.is_metal, which is true for
    // main-group metals too, so all 110 torsion quartets of GMTKN55 AL2X6/al2me6 - every
    // one of them across a 5-coordinate Al - returned a zero barrier and the whole torsion
    // term vanished (0.0 vs the reference's 0.005849 Eh, 3.7 kcal/mol).
    auto skip_hc_metal = [&](int a) -> bool {
        if (a < 0 || a >= static_cast<int>(m_atoms.size())) return false;
        const int z = m_atoms[a];
        if (z < 1 || z > 86) return false;
        if (GFNFFParameters::metal_type[z - 1] <= 1) return false;  // TM only
        const auto& nb_a = getCachedTopology().neighbor_lists;
        return a < static_cast<int>(nb_a.size()) && static_cast<int>(nb_a[a].size()) > 4;
    };
    if (skip_hc_metal(j_atom_idx) || skip_hc_metal(k_atom_idx)) {
        params.barrier_height = 0.0;
        return params;  // Skip HC metals
    }

    // ---------------------------------------------------------------------------
    // (G) Ring-specific torsion corrections (Claude Updated - January 2026)
    // ---------------------------------------------------------------------------
    // Reference: XTB gfnff_ini.f90:1814-1835, gfnff_param.f90:787-790
    //
    // Educational Documentation:
    // ==========================
    // Ring torsions have COMPLETELY DIFFERENT conformational preferences than acyclic bonds!
    //
    // Physical basis:
    // - 3-ring (cyclopropane): Nearly planar, highly strained (n=1, φ₀=0°, barrier=FR3)
    // - 4-ring (cyclobutane): Butterfly puckering (n=6, φ₀=30°, barrier=FR4)
    // - 5-ring (cyclopentane): Envelope/twist puckering (n=6, φ₀=30°, barrier=FR5)
    // - 6-ring (cyclohexane): STRONG chair/boat preference (n=3, φ₀=60°, barrier=FR6)
    //
    // These override ALL acyclic parameters when all 4 atoms are in the same ring!
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020
    // ---------------------------------------------------------------------------

    using namespace GFNFFParameters;

    if (in_ring) {
        // Claude Generated (Feb 10, 2026, updated Mar 6, 2026): Ring torsion periodicity
        // Reference: gfnff_ini.f90:1859-1881

        // RING DEFAULT (gfnff_ini.f90:1866-1868)
        params.periodicity = 1;      // Default for single bonds in rings
        params.phase_shift = 0.0;    // cis (phi0=0°)

        // Pi-bond override: "if (btyp(m).eq.2) nrot = 2" (gfnff_ini.f90:1867)
        if (bond_type == 2) {
            params.periodicity = 2;  // Aromatic/conjugated bonds in rings
        }

        // Compute rings4 unconditionally (gfnff_ini.f90:1860-1864)
        // Fortran: rings>3 → ringstors(), rings==3 → rings4=3 (special case)
        int rings4 = 0;
        int ringl = 0;
        if (ring_size == 3) {
            rings4 = 3;  // 3-ring special case: always applies (Fortran line 1863)
        } else if (ring_size > 3) {
            rings4 = smallestRingContainingAll(i_atom_idx, j_atom_idx, k_atom_idx, l_atom_idx);
        }

        // Bug fix (Mar 6, 2026): notpicon checks only OUTER atoms, not all 4
        // Fortran gfnff_ini.f90:1871: "notpicon = piadr(kk).eq.0 .and. piadr(ll).eq.0"
        // kk/ll are outer atoms = i_atom_idx/l_atom_idx in C++ convention
        bool notpicon = !(is_in_pi_fr(i_atom_idx, z_i) || is_in_pi_fr(l_atom_idx, z_l));

        // Cycloalkane rules: single bonds (btyp==1) with all 4 atoms in same ring
        // (gfnff_ini.f90:1869-1876)
        if (rings4 > 0 && bond_type == 1) {
            if (rings4 >= 4) {
                ringl = largestRingContainingAll(i_atom_idx, j_atom_idx, k_atom_idx, l_atom_idx);
            }
            if (rings4 == 3 && notpicon) {
                params.periodicity = 1;
                params.phase_shift = 0.0;
                f1 = FR3;  // 0.3
            }
            if (rings4 == 4 && ringl == rings4 && notpicon) {
                params.periodicity = 6;
                params.phase_shift = 30.0 * M_PI / 180.0;
                f1 = FR4;  // 1.0
            }
            if (rings4 == 5 && ringl == rings4 && notpicon) {
                params.periodicity = 6;
                params.phase_shift = 30.0 * M_PI / 180.0;
                f1 = FR5;  // 1.5
            }
            if (rings4 == 6 && ringl == rings4 && notpicon) {
                params.periodicity = 3;
                params.phase_shift = 60.0 * M_PI / 180.0;
                f1 = FR6;  // 5.7
            }
        }

        // Terminal atom ring torsion (gfnff_ini.f90:1877-1878)
        // When central bond is in ring but outer atoms are NOT in the same ring
        // and both outer atoms are terminal (CN=1, typically H on ring atoms):
        // 6-fold symmetry with 30° phase and reduced barrier
        if (rings4 == 0 && bond_type == 1 &&
            static_cast<int>(cn_i) == 1 && static_cast<int>(cn_l) == 1) {
            params.periodicity = 6;
            params.phase_shift = 30.0 * M_PI / 180.0;
            f1 = 0.30;
        }

        // CB7 amide case (gfnff_ini.f90:1665-1667): pi C-N bond in a 5-ring whose N
        // is an amide -> stiff barrier f1=5.0. at(ii)*at(jj)==42 == C(6)*N(7).
        // Claude Generated (Jul 2026). The pi scaling f1*=0.55 that the Fortran applies
        // after this is now done once, before fctot.
        if (bond_type == 2 && ring_size == 5 && z_j * z_k == 42) {
            const std::vector<int>& cb7_piadr =
                (static_cast<int>(topo.pi_atoms_final.size()) == m_atomcount)
                    ? topo.pi_atoms_final : topo.pi_fragments;
            if (isAmide(j_atom_idx, m_atoms, topo.hybridization, cb7_piadr, getCachedBondList()) ||
                isAmide(k_atom_idx, m_atoms, topo.hybridization, cb7_piadr, getCachedBondList())) {
                f1 = 5.0;
            }
        }

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format(
                "  Ring torsion {}-{}-{}-{}: bond_type={}, n={}, phi0={:.1f}°, rings4={}",
                i_atom_idx, j_atom_idx, k_atom_idx, l_atom_idx,
                bond_type, params.periodicity, params.phase_shift * 180.0 / M_PI, rings4));
        }
    }

    // ---------------------------------------------------------------------------
    // (G2) Pi-sp3 barrier reduction AFTER ring handling (gfnff_ini.f90:1873-1884)
    // ---------------------------------------------------------------------------
    // Claude Generated (Feb 11, 2026)
    // Critical for aromatic-aliphatic junctions: when one central atom is in a
    // pi-system and the other is sp3 (not in pi), reduce barrier and set acyclic
    // periodicity. This OVERRIDES ring defaults (n=1, phi0=0) set above.
    // Uses piadr (pi-fragment address) and raw hyb, matching Fortran exactly.
    //
    // Physical basis: Rotation around bonds connecting aromatic rings to
    // aliphatic chains (e.g., phenyl-CH2) has low barriers with threefold symmetry.
    // Nitrogen pi-atoms get even weaker barriers (f1=0.2, "important for CB7 conf.")

    // pi_atoms_final = the reference's post-Hückel piadr, which is what the torsion
    // setup reads (see the is_in_pi_fr note above). This is the rule that PR41's
    // metal-bound donors were wrongly matching through the pre-Hückel candidate list.
    const bool have_pi_final = (static_cast<int>(topo.pi_atoms_final.size()) == m_atomcount);
    bool j_in_pi = have_pi_final && j_atom_idx >= 0 && topo.pi_atoms_final[j_atom_idx] > 0;
    bool k_in_pi = have_pi_final && k_atom_idx >= 0 && topo.pi_atoms_final[k_atom_idx] > 0;

    // Claude Generated (June 2026): the pi-sp3 rule is ACYCLIC-only in Fortran
    // (gfnff_ini.f90:1733-1744 lives in the `else` of `if (lring)`). Applying it to a
    // ring torsion wrongly overrode the ring case (n=1/phi0=0) with acyclic n=3/phi0=180
    // — the host-A 16.8 mEh torsion error (an sp3 CH2 bridging into an aromatic ring).
    // Gate on !in_ring so ring torsions keep the ring-case periodicity/phase computed above.
    if (!in_ring && j_in_pi && !k_in_pi && hyb_k == 3) {
        f1 = 0.5;
        if (z_j == 7) f1 = 0.2;  // Nitrogen in pi-system: weaker barrier
        params.phase_shift = M_PI;  // phi0 = 180° (acyclic trans)
        params.periodicity = 3;     // nrot = 3 (threefold)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format(
                "  Pi-sp3 override: atom {} (Z={}, pi) - atom {} (Z={}, sp3) -> f1={:.2f}, n=3, phi0=180",
                j_atom_idx, z_j, k_atom_idx, z_k, f1));
        }
    }
    // Check: k in pi-system AND j is sp3 NOT in pi-system
    else if (!in_ring && k_in_pi && !j_in_pi && hyb_j == 3) {
        f1 = 0.5;
        if (z_k == 7) f1 = 0.2;  // Nitrogen in pi-system: weaker barrier
        params.phase_shift = M_PI;  // phi0 = 180° (acyclic trans)
        params.periodicity = 3;     // nrot = 3 (threefold)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format(
                "  Pi-sp3 override: atom {} (Z={}, pi) - atom {} (Z={}, sp3) -> f1={:.2f}, n=3, phi0=180",
                k_atom_idx, z_k, j_atom_idx, z_j, f1));
        }
    }

    // ---------------------------------------------------------------------------
    // (H) Charge correction: fqq (CORRECTED Dec 2025)
    // ---------------------------------------------------------------------------
    // Reference: gfnff_ini.f90:1896 (implicit via topo%qa)
    // fqq = 1.0 + |qa_j * qa_k| * qfacTOR
    // Now using actual EEQ charges passed as parameters!
    const double qfacTOR = 12.0;  // From gfnff_param.f90:742
    double fqq = 1.0 + std::abs(qa_j * qa_k) * qfacTOR;

    // SP3 specials (Fortran gfnff_ini.f90:1746-1768). Placed here — after the pi-sp3
    // override above — because in the Fortran the SP3-specials block (:1746) comes AFTER
    // the pi-sp3 case (:1733) and OVERRIDES it; curcuma moved its pi-sp3 handling to the
    // end (~line 1150), so the SP3-specials must come after it too. Uses the RAW hyb, so a
    // bond between two sp3 group-5 atoms (N-N, P-P, N-P) gets nrot=3, phi0=60, f1=3.0 even
    // when one end is in a pi-system (raw hyb stays 3) — the aminophosphine P-N bonds of
    // ED30/PR30, which the pi-sp3 override otherwise forced to phi0=180/f1=0.2.
    // Claude Generated (Jul 2026). The Fortran pi f2 f1-scaling (0.55) that follows this
    // block is applied once, just before fctot.
    if (hyb_j == 3 && hyb_k == 3) {
        // param%group(Z) — see the note at the earlier group block; As/Sb/Bi are group 5
        // and Se/Te group 6, which the old hand-written map missed entirely.
        auto group_of_z2 = [](int z) {
            return (z >= 1 && z <= 86) ? GFNFFParameters::periodic_group[z - 1] : 0;
        };
        int g_j = group_of_z2(z_j);
        int g_k = group_of_z2(z_k);
        if (g_j == 5 && g_k == 5) {                                     // N-N, P-P, N-P
            f1 = 3.0;
            params.periodicity = 3;
            params.phase_shift = 60.0 * M_PI / 180.0;
        } else if ((g_j == 5 && g_k == 6) || (g_j == 6 && g_k == 5)) {  // N-O / P-S ...
            f1 = 1.0;
            params.periodicity = 2;
            params.phase_shift = 90.0 * M_PI / 180.0;
            if (z_j >= 15 && z_k >= 15) f1 = 20.0;                      // P-S
        } else if (g_j == 6 && g_k == 6) {                             // O-O, S-S
            f1 = 5.0;
            params.periodicity = 2;
            params.phase_shift = 90.0 * M_PI / 180.0;
            if (z_j >= 16 && z_k >= 16) f1 = 25.0;                      // S-S
        }
    }

    // Pi f1 scaling, applied ONCE and LAST (Fortran gfnff_ini.f90:1778, the closing line
    // of the `if (pibo(m) > 0)` block). In the reference that block sits after the
    // ring/acyclic case AND after the SP3 specials, so the 0.55 multiplies the FINAL f1.
    // Claude Generated (Sep 2026, GMTKN55 PX13/hf_2_ts): curcuma applied it up in the f2
    // section instead, where every later f1 assignment simply overwrote it — the ring
    // cases (fr3/fr4/fr5/fr6, the terminal-atom 0.30) and the acyclic pi-sp3 override
    // (0.5/0.2) all lost it, and two spot-fixes had been added to re-apply it for the CB7
    // and SP3-special branches only. Measured on the HF-dimer proton-transfer TS, whose
    // two 3-ring torsions sit on a central F-F bond with a tiny but nonzero pi bond order:
    // barrier 0.31958 instead of 0.17577, exactly the factor 1/0.55, worth 2.4 kcal/mol.
    if (central_pibo > 0.0) f1 *= 0.55;

    // ---------------------------------------------------------------------------
    // (F) Final force constant calculation
    // ---------------------------------------------------------------------------
    // Formula: fctot = (f1 + 10*torsf[2]*f2) * fqq * fij * fkl
    double fctot = (f1 + 10.0 * torsf_pi * f2) * fqq * fij * fkl;

    // Check threshold (gfnff_ini.f90:1898)
    if (fctot < fcthr) {
        params.barrier_height = 0.0;
        return params;
    }

    // CRITICAL: barrier_height is now in HARTREE (not kcal/mol!)
    params.barrier_height = fctot;

    // Store corrected factors for use by extra torsion generation (Feb 10, 2026)
    params.fij_corrected = fij;
    params.fkl_corrected = fkl;
    params.fqq = fqq;

    // DEBUG OUTPUT (December 2025)
    if (fctot > 0.001) {  // Only print significant values
        if (CurcumaLogger::get_verbosity() >= 3) {
            double fij_base = tors_angewChem2020[z_j-1] * tors_angewChem2020[z_k-1];  // Base value BEFORE H-correction
            CurcumaLogger::info(fmt::format("TORSION DEBUG: i={}, j={}, k={}, l={} (Z={},{},{},{})",
                                             z_i, z_j, z_k, z_l, z_i, z_j, z_k, z_l));
            CurcumaLogger::info(fmt::format("  tors[{}]={:.6f}, tors[{}]={:.6f}, fij_base={:.6f}, fij_corrected={:.6f}",
                                             z_j, tors_angewChem2020[z_j-1], z_k, tors_angewChem2020[z_k-1], fij_base, fij));
            CurcumaLogger::info(fmt::format("  tors2[{}]={:.6f}, tors2[{}]={:.6f}, fkl_raw={:.6f}",
                                             z_i, tors2_angewChem2020[z_i-1], z_l, tors2_angewChem2020[z_l-1],
                                             tors2_angewChem2020[z_i-1] * tors2_angewChem2020[z_l-1]));
            CurcumaLogger::info(fmt::format("  CN_correction (CN_i={:.2f}, CN_l={:.2f})={:.6f}, fkl={:.6f}",
                                             cn_i, cn_l, std::pow(cn_i * cn_l, -0.14), fkl));
            CurcumaLogger::info(fmt::format("  f1={:.6f}, f2={:.6f}, fqq={:.6f}", f1, f2, fqq));
            CurcumaLogger::info(fmt::format("  fctot = ({:.4f} + 10*1.18*{:.4f}) * {:.4f} * {:.6f} * {:.6f} = {:.6f} Eh",
                                             f1, f2, fqq, fij, fkl, fctot));
            CurcumaLogger::info(fmt::format("  XTB REFERENCE: 0.246679 Eh (for C-O torsion)"));
        }
    }

    // ==========================================================================
    // STEP 3: Apply topology corrections (simplified)
    // ==========================================================================
    //
    // Full GFN-FF implementation includes:
    //   - Ring strain corrections (reduce barrier in small rings)
    //   - Conjugation detection (increase barrier for planar systems)
    //   - Hyperconjugation effects
    //
    // TODO: Implement when ring detection is available (Phase 2)

    return params;
}

// =============================================================================
// DIHEDRAL ANGLE GRADIENT CALCULATION
// =============================================================================

/**
 * @brief Calculate analytical gradients of dihedral angle with respect to atomic positions
 *
 * SCIENTIFIC BACKGROUND:
 * ----------------------
 * The dihedral angle φ is defined by four atoms i-j-k-l. Computing its gradient
 * ∂φ/∂x requires careful application of the chain rule to the dihedral angle formula:
 *
 *   φ = atan2( |r_jk| · (n1 × r_kl), n1 · n2 )
 *
 * where:
 *   - n1 = r_ij × r_jk  (normal to plane i-j-k)
 *   - n2 = r_jk × r_kl  (normal to plane j-k-l)
 *   - r_ij = r_j - r_i  (bond vector i→j)
 *
 * The analytical derivatives are complex due to:
 *   1. Cross product derivatives: ∂(a×b)/∂x = (∂a/∂x)×b + a×(∂b/∂x)
 *   2. Normalization factors: n1/|n1|, n2/|n2|
 *   3. Singularities: When sin(φ) ≈ 0 (linear/anti-linear arrangements)
 *
 * FORTRAN REFERENCE:
 * ------------------
 * This implementation closely follows the original dphidr subroutine in:
 *   external/gfnff/src/gfnff_helpers.f90:514-583
 *
 * Original authors: S. Spicher, S. Grimme (University of Bonn)
 * Publication: Angew. Chem. Int. Ed. 59, 15665-15676 (2020)
 *
 * MATHEMATICAL DERIVATION:
 * ------------------------
 * For a dihedral angle φ defined by atoms i,j,k,l:
 *
 *   ∂φ/∂r_i = (1/sin(φ)) · [ cos(φ)·(|n2|/|n1|)·(n1×r_jk) - (n2×r_jk) ]
 *   ∂φ/∂r_j = (1/sin(φ)) · [ ... complex expression involving multiple cross products ... ]
 *   ∂φ/∂r_k = (1/sin(φ)) · [ ... similar complexity ... ]
 *   ∂φ/∂r_l = (1/sin(φ)) · [ cos(φ)·(|n1|/|n2|)·(n2×r_jk) - (n1×r_jk) ]
 *
 * The expressions for atoms j and k (central atoms) are more complex because
 * they appear in multiple bond vectors.
 *
 * SINGULARITY HANDLING:
 * ---------------------
 * When |sin(φ)| < ε (≈10^-14), the dihedral angle is undefined (linear geometry).
 * In this case, we return zero gradients to avoid numerical instability.
 * This is a physically reasonable choice: near-linear configurations have
 * vanishing torsional forces.
 *
 * COMPUTATIONAL EFFICIENCY:
 * -------------------------
 * This function performs ~15 cross products and several vector operations.
 * Cost: O(1) per call, typically ~200 FLOPs.
 *
 * USAGE IN GFN-FF:
 * ----------------
 * Called during torsion gradient calculation:
 *   1. Calculate dihedral angle φ
 *   2. Calculate dφ/dr for all four atoms
 *   3. Apply chain rule: dE/dr = (dE/dφ) · (dφ/dr)
 *
 * @param[in]  i           Index of first atom (0-based)
 * @param[in]  j           Index of second atom (0-based, central bond start)
 * @param[in]  k           Index of third atom (0-based, central bond end)
 * @param[in]  l           Index of fourth atom (0-based)
 * @param[in]  phi         Dihedral angle in radians (from calculateDihedralAngle)
 * @param[out] grad_i      Gradient vector ∂φ/∂r_i (3D)
 * @param[out] grad_j      Gradient vector ∂φ/∂r_j (3D)
 * @param[out] grad_k      Gradient vector ∂φ/∂r_k (3D)
 * @param[out] grad_l      Gradient vector ∂φ/∂r_l (3D)
 *
 * @note All gradient vectors are in atomic units (Bohr^-1)
 * @note Eigen library handles vectorization automatically
 *
 * @author Claude (AI Assistant) - Generated 2025-11-10
 *         Based on Fortran implementation by S. Spicher & S. Grimme
 * @copyright Copyright (C) 2019 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
void GFNFF::calculateDihedralGradient(
    int i, int j, int k, int l,
    double phi,
    Vector& grad_i,
    Vector& grad_j,
    Vector& grad_k,
    Vector& grad_l) const
{
    // ==========================================================================
    // STEP 1: Extract atomic positions
    // ==========================================================================
    Eigen::Vector3d r_i = m_geometry.row(i).head<3>();
    Eigen::Vector3d r_j = m_geometry.row(j).head<3>();
    Eigen::Vector3d r_k = m_geometry.row(k).head<3>();
    Eigen::Vector3d r_l = m_geometry.row(l).head<3>();

    // ==========================================================================
    // STEP 2: Compute bond vectors
    // ==========================================================================
    // Following Fortran naming convention:
    //   ra = r_ij = r_j - r_i  (bond i→j)
    //   rb = r_jk = r_k - r_j  (central bond j→k)
    //   rc = r_kl = r_l - r_k  (bond k→l)

    Eigen::Vector3d ra = r_j - r_i;
    Eigen::Vector3d rb = r_k - r_j;
    Eigen::Vector3d rc = r_l - r_k;

    // Composite vectors (appear frequently in derivatives)
    Eigen::Vector3d rapb = ra + rb;  // r_i→k via j
    Eigen::Vector3d rbpc = rb + rc;  // r_j→l via k

    // ==========================================================================
    // STEP 3: Compute normal vectors to dihedral planes
    // ==========================================================================
    //   n1 = ra × rb  (normal to plane i-j-k)
    //   n2 = rb × rc  (normal to plane j-k-l)
    //
    // These are the fundamental vectors that define the dihedral angle.
    // Their magnitudes relate to the area of the triangular planes.

    Eigen::Vector3d na = ra.cross(rb);  // Called 'na' in Fortran
    Eigen::Vector3d nb = rb.cross(rc);  // Called 'nb' in Fortran

    double nan = na.norm();    // |n1|
    double nbn = nb.norm();    // |n2|

    // ==========================================================================
    // STEP 4: Calculate trigonometric functions
    // ==========================================================================
    double cos_phi = std::cos(phi);
    double sin_phi = std::sin(phi);

    // ==========================================================================
    // STEP 5: Singularity check
    // ==========================================================================
    // When sin(φ) ≈ 0, the dihedral angle is undefined (linear geometry).
    // Physical interpretation: At φ = 0° or 180°, the torsional force vanishes
    // because the system is at a turning point of the potential.

    constexpr double eps = 1.0e-14;
    double denominator = nan * nbn * sin_phi;
    double one_over_denom;

    if (std::abs(denominator) < eps) {
        // Numerical singularity: return zero gradients
        grad_i.setZero();
        grad_j.setZero();
        grad_k.setZero();
        grad_l.setZero();
        return;
    } else {
        one_over_denom = 1.0 / denominator;
    }

    // ==========================================================================
    // STEP 6: Calculate all necessary cross products
    // ==========================================================================
    // The gradient expressions require numerous cross products.
    // Following Fortran naming convention for clarity and verification.
    //
    // Basic cross products with bond vectors:
    Eigen::Vector3d rab = na.cross(rb);   // (ra × rb) × rb = -|rb|² · ra_perp
    Eigen::Vector3d rba = nb.cross(ra);   // (rb × rc) × ra
    Eigen::Vector3d rac = na.cross(rc);   // (ra × rb) × rc
    Eigen::Vector3d rbb = nb.cross(rb);   // (rb × rc) × rb = -|rb|² · rc_perp
    Eigen::Vector3d rbc = nb.cross(rc);   // (rb × rc) × rc
    Eigen::Vector3d raa = na.cross(ra);   // (ra × rb) × ra = |ra|² · rb_perp

    // Cross products with composite vectors:
    Eigen::Vector3d rapba = rapb.cross(na);  // (ra + rb) × (ra × rb)
    Eigen::Vector3d rapbb = rapb.cross(nb);  // (ra + rb) × (rb × rc)
    Eigen::Vector3d rbpca = rbpc.cross(na);  // (rb + rc) × (ra × rb)
    Eigen::Vector3d rbpcb = rbpc.cross(nb);  // (rb + rc) × (rb × rc)

    // ==========================================================================
    // STEP 7: Compute gradient for atom i
    // ==========================================================================
    // ∂φ/∂r_i = (1/(|n1||n2|sin φ)) · [cos(φ)·(|n2|/|n1|)·(n1×r_jk) - (n2×r_jk)]
    //
    // Physical interpretation: Atom i only appears in vector r_ij (ra).
    // Moving atom i perpendicular to the i-j-k plane changes φ most effectively.

    grad_i = one_over_denom * (cos_phi * (nbn / nan) * rab - rbb);

    // ==========================================================================
    // STEP 8: Compute gradient for atom j (complex!)
    // ==========================================================================
    // Atom j appears in BOTH r_ij and r_jk, leading to a more complex expression.
    // The gradient has contributions from both dihedral planes.

    grad_j = one_over_denom * (
        cos_phi * ((nbn / nan) * rapba + (nan / nbn) * rbc)
        - (rac + rapbb)
    );

    // ==========================================================================
    // STEP 9: Compute gradient for atom k (also complex!)
    // ==========================================================================
    // Similar to atom j: appears in both r_jk and r_kl.

    grad_k = one_over_denom * (
        cos_phi * ((nbn / nan) * raa + (nan / nbn) * rbpcb)
        - (rba + rbpca)
    );

    // ==========================================================================
    // STEP 10: Compute gradient for atom l
    // ==========================================================================
    // ∂φ/∂r_l = (1/(|n1||n2|sin φ)) · [cos(φ)·(|n1|/|n2|)·(n2×r_jk) - (n1×r_jk)]
    //
    // Symmetric to atom i: only appears in vector r_kl (rc).

    grad_l = one_over_denom * (cos_phi * (nan / nbn) * rbb - rab);

    // ==========================================================================
    // VALIDATION NOTE
    // ==========================================================================
    // The four gradients must satisfy:
    //   grad_i + grad_j + grad_k + grad_l = 0  (translational invariance)
    //
    // This is guaranteed by the analytical derivation but can be checked
    // numerically during testing.
}

// =============================================================================
// TORSION PARAMETER GENERATION
// =============================================================================

/**
 * @brief Generate all torsion parameters for the molecule
 *
 * SCIENTIFIC BACKGROUND:
 * ----------------------
 * Torsions in GFN-FF describe the energy cost of rotating around single bonds.
 * They are essential for:
 *   - Conformational preferences (gauche vs. anti in alkanes)
 *   - Conjugation effects (planar preferences in aromatic systems)
 *   - Steric interactions (avoiding eclipsed conformations)
 *
 * ALGORITHM:
 * ----------
 * For each sequence of three consecutive bonds i-j, j-k, k-l:
 *   1. Check if torsion is valid (not linear, not in rigid rings)
 *   2. Determine periodicity n from hybridization of j and k
 *   3. Assign barrier height based on element types
 *   4. Apply topology corrections (rings, conjugation)
 *   5. Store parameters in JSON format for ForceField engine
 *
 * FORTRAN REFERENCE:
 * ------------------
 * This is a SIMPLIFIED implementation based on:
 *   external/gfnff/src/gfnff_ini.f90:1630-1850
 *
 * The full Fortran implementation includes:
 *   - Ring strain corrections (reduces barriers in small rings)
 *   - Pi-system detection (increases barriers for conjugated bonds)
 *   - Hyperconjugation effects
 *   - Special cases for heteroatoms (N, O, S, halogens)
 *   - Multiple torsion terms per bond (n=1, n=2, n=3 simultaneously)
 *
 * **CURRENT SIMPLIFICATIONS** (Phase 1.1):
 *   - Single torsion term per bond (dominant periodicity only)
 *   - No ring detection (Phase 2 requirement)
 *   - No pi-system detection (Phase 2 requirement)
 *   - Simplified barrier heights (no environment-dependent scaling)
 *   - No NCI corrections (non-covalent interaction damping)
 *
 * **PLANNED IMPROVEMENTS** (Future phases):
 *   - Phase 2: Ring detection → strain corrections
 *   - Phase 2: Pi-system detection → conjugation corrections
 *   - Phase 3: EEQ charges → electrostatic scaling
 *   - Phase 4: Multiple torsion terms per bond
 *
 * JSON OUTPUT FORMAT:
 * -------------------
 * Each torsion is stored as:
 *   {
 *     "type": 3,               // GFN-FF torsion type
 *     "i": atom_i,             // First atom index (0-based)
 *     "j": atom_j,             // Second atom (central bond start)
 *     "k": atom_k,             // Third atom (central bond end)
 *     "l": atom_l,             // Fourth atom
 *     "periodicity": n,        // Rotational symmetry (1, 2, or 3)
 *     "barrier": V,            // Energy barrier in kcal/mol
 *     "phase": phi0,           // Reference angle in radians
 *     "is_improper": false     // False for proper torsions
 *   }
 *
 * USAGE IN GFN-FF:
 * ----------------
 * Called during force field initialization:
 *   json ff_params = generateGFNFFParameters();
 *   ff_params["torsions"] = generateGFNFFTorsions();  // ← This function
 *
 * The ForceField engine then iterates over all torsions:
 *   for (auto& torsion : ff_params["torsions"]) {
 *     double E = calculateTorsionEnergy(torsion["i"], torsion["j"], ...);
 *   }
 *
 * COMPUTATIONAL COST:
 * -------------------
 * For a molecule with N atoms and B bonds:
 *   - Worst case: O(N⁴) if all atoms are connected
 *   - Typical case: O(B²) ≈ O(N²) for organic molecules
 *   - Example: Butane (4 atoms, 3 bonds) → 1 torsion
 *              Octane (8 atoms, 7 bonds) → 5 torsions
 *
 * VALIDATION:
 * -----------
 * Compare with external Fortran GFN-FF:
 *   - Same number of torsions detected
 *   - Similar barrier heights (±20% acceptable in Phase 1)
 *   - Same periodicity assignments
 *   - Energy differences < 0.5 kcal/mol for test molecules
 *
 * @return JSON array of torsion parameters
 *
 * @note This is Phase 1.1 implementation - simplified but functional
 * @note Full topology corrections require Phase 2 (ring/pi detection)
 *
 * @author Claude (AI Assistant) - Generated 2025-11-10
 *         Based on Fortran implementation by S. Spicher & S. Grimme
 * @copyright Copyright (C) 2019 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
std::pair<std::vector<Dihedral>, std::vector<Dihedral>> GFNFF::generateTorsionsNative() const
{
    // Claude Generated (March 2026): Native struct version of generateGFNFFTorsions
    auto start_time = std::chrono::high_resolution_clock::now();

    const TopologyInfo& topo = getCachedTopology();
    std::vector<Dihedral> dihedrals;
    std::vector<Dihedral> extra_dihedrals;

    // ==========================================================================
    // STEP 1: Get cached topology and bond list
    // ==========================================================================
    // Claude Generated (Jan 2, 2026): Use cached bond list for bond type access
    // This allows btyp < 5 filtering for extra torsions
    const std::vector<std::pair<int, int>>& bond_list = getCachedBondList();
    const std::vector<int>& bond_types = topo.bond_types;

    // Claude Generated Debug (Jan 12, 2026): Add logging to debug why no torsions are generated
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("generateGFNFFTorsions: Bond list size = {}", bond_list.size()));
    }

    if (bond_list.empty()) {
        CurcumaLogger::warn("GFN-FF torsion generation: No bonds found, skipping torsions");
        return {dihedrals, extra_dihedrals};
    }

    // ==========================================================================
    // STEP 2: Build neighbor list for efficient lookup
    // ==========================================================================
    // For each atom, store all bonded neighbors.
    // This allows O(1) lookup of "which atoms are bonded to j?"

    // Claude Generated (Jul 2026): enumerate over the topology adjacency (Fortran topo%nb,
    // i.e. the eta-aware nbdum mixture) rather than rebuilding from the raw bond list.
    // Fortran builds its torsion list from topo%nb, where an eta-coordinated carbon has its
    // metal bond stripped; enumerating on the full bond list invents torsions through the
    // metal centre that the reference never generates. See docs/GFNFF_NEIGHBOR_LISTS.md.
    const std::vector<std::vector<int>>& neighbors = topo.adjacency_list;

    // Debug: Print neighbor counts
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Neighbor counts:");
        for (size_t i = 0; i < neighbors.size(); ++i) {
            CurcumaLogger::info(fmt::format("  Atom {}: {} neighbors", i, neighbors[i].size()));
        }
    }

    // ==========================================================================
    // STEP 3: Get hybridization from topology
    // ==========================================================================
    // Use topology-based hybridization from determineHybridization() for consistency
    // This ensures the oxygen hybridization fix is applied to torsions as well
    const std::vector<int>& hybridization = topo.hybridization;

    // ==========================================================================
    // STEP 4: Generate all i-j-k-l torsion sequences
    // ==========================================================================
    // For each bond j-k (central bond):
    //   For each neighbor i of j (i ≠ k):
    //     For each neighbor l of k (l ≠ j):
    //       Create torsion i-j-k-l

    int torsion_count = 0;
    int extra_torsion_count = 0;
    int rev_tors_count = 0;  // rev-gfnff sugar torsion candidates (Nov 13, 2026), see STEP 7C

    // Claude Generated Fix (2025-12-12): Add duplicate tracking to prevent torsion explosion
    // Problem: Dimethyl ether (CH3OCH3) generates 132 torsions instead of ~15 due to duplicates
    // Solution: Track generated torsions in a set with canonical ordering
    // Enhanced Fix (2025-12-13): Improved canonicalization to handle all symmetry cases
    std::set<std::array<int, 4>> generated_torsions;

    // Debug counter for total iterations
    int total_iterations = 0;
    int bond_count = 0;

    for (size_t bond_idx = 0; bond_idx < bond_list.size(); ++bond_idx) {
        const auto& central_bond = bond_list[bond_idx];
        int j = central_bond.first;
        int k = central_bond.second;

        bond_count++;

        // Only process each bond once to avoid duplication
        // We only process bonds where j < k
        if (j >= k) {
            continue;
        }

        // Only consider bonds where both atoms have at least 2 neighbors as potential central bonds
        // This prevents terminal bonds (like C-H in ethane) from being central bonds
        if (neighbors[j].size() < 2 || neighbors[k].size() < 2) {
            continue;
        }

        // NOTE (Jul 2026): the reference does NOT skip sp central atoms unconditionally.
        // It relies solely on btyp (below): sp-sp / sp-sp3 stay btyp=3 (skipped), but a
        // conjugated sp-sp2 bond is promoted to btyp=2 (a real pi bond that DOES have a
        // torsion, e.g. the buckycatcher alkyne-aryl carbons in S30L 7). The old
        // `if (hyb==1) continue` here wrongly dropped those. Removed; btyp==3 handles it.

        // Claude Generated (Jan 23, 2026): Skip bond types that have no torsion potential
        // Reference: XTB gfnff_ini.f90:1765 "if(btyp(m).eq.3.or.btyp(m).eq.6) cycle"
        // btyp == 3: sp-X (linear/triple) bonds → no torsional barrier
        // btyp == 6: metal eta (η-bonding) → no standard torsion
        if (bond_idx < bond_types.size()) {
            int btyp = bond_types[bond_idx];
            if (btyp == 3 || btyp == 6) {
                continue;
            }
        }

        // Iterate over all neighbors of j (these will be atom i)
        for (int i : neighbors[j]) {
            if (i == k) continue; // Skip the central bond itself

            // Iterate over all neighbors of k (these will be atom l)
            for (int l : neighbors[k]) {
                if (l == j) continue; // Skip the central bond itself

                // Skip if i == l (4-membered ring edge case)
                if (i == l) continue;

                total_iterations++;

                // ==========================================================
                // STEP 4.5: Check for duplicates using improved canonical ordering
                // ==========================================================
                // Enhanced Fix (2025-12-13): More robust duplicate detection
                // Problem: Previous canonicalization only considered i < l but didn't account
                // for all possible symmetries in molecular structures
                // Solution: Create a fully canonical representation that accounts for:
                //   1. Both forward (i-j-k-l) and reverse (l-k-j-i) representations
                //   2. Proper lexicographic ordering of the torsion indices

                // Create both possible representations of the same torsion
                std::array<int, 4> forward_key = {i, j, k, l};
                std::array<int, 4> reverse_key = {l, k, j, i};

                // Choose the lexicographically smaller representation as the canonical form
                std::array<int, 4> torsion_key = (forward_key < reverse_key) ? forward_key : reverse_key;

                // Skip if this torsion was already generated
                if (generated_torsions.count(torsion_key) > 0) {
                    continue;
                }
                generated_torsions.insert(torsion_key);

                // ==========================================================
                // STEP 5: Check for linear geometry (chktors)
                // ==========================================================
                // Reference: GFN-FF only skips torsions if the central bond
                // angles are linear (making the dihedral undefined).
                // Fortran: gfnff_ini2.f90:680-696 (chktors)

                // Calculate bond angles: angle(j,i,k) and angle(i,j,l)
                // Note: central atoms are j,k. Terminal atoms are i,l.
                // 1-based Fortran indices for atoms in valijklff(nat,xyz,i,j,k,l) are:
                // l-i-j-k in GFN-FF notation where i-j is central.
                // In Curcuma we use i-j-k-l where j-k is central.
                // Mapping: Fortran_i=j, Fortran_j=i (wrong!), wait.
                // Let's look at valijklff call: phi = valijklff(nat,xyz,ll,ii,jj,kk)
                // ii, jj are central. ll, kk are terminal.
                // call bangl(xyz,jj,ii,kk,phi)  ! angle at ii (central 1)
                // call bangl(xyz,ii,jj,ll,phi)  ! angle at jj (central 2)

                auto calculate_bond_angle = [&](int a, int b, int c) {
                    Eigen::Vector3d v_ba = (m_geometry.row(a).head<3>() - m_geometry.row(b).head<3>()).normalized();
                    Eigen::Vector3d v_bc = (m_geometry.row(c).head<3>() - m_geometry.row(b).head<3>()).normalized();
                    return curcuma_acos(std::max(-1.0, std::min(1.0, v_ba.dot(v_bc))));
                };

                double angle_ijk = calculate_bond_angle(i, j, k); // Angle at j (central 1)
                double angle_jkl = calculate_bond_angle(j, k, l); // Angle at k (central 2)

                // GFN-FF threshold: 170 degrees (gfnff_ini2.f90:689, 692)
                constexpr double angle_threshold = 170.0 * M_PI / 180.0;
                if (angle_ijk > angle_threshold || angle_jkl > angle_threshold) {
                    continue; // Skip ill-defined dihedrals
                }

                double phi = calculateDihedralAngle(i, j, k, l);


                // ==========================================================
                // STEP 6: Get topology information for torsion calculation
                // ==========================================================
                // Get topology information for torsion calculation
                const TopologyInfo& topo = getCachedTopology();
                bool in_ring = false;
                int ring_size = 0;
                double cn_i_val = 2.0, cn_l_val = 2.0;
                double cn_j = 2.0, cn_k = 2.0;  // Coordination numbers for central atoms

                // Check if atoms j and k are in the same ring
                if (j < topo.ring_sizes.size() && k < topo.ring_sizes.size()) {
                    in_ring = areAtomsInSameRing(j, k, ring_size);
                }

                // Use actual CN values from topology if available
                if (j < static_cast<int>(topo.coordination_numbers.rows())) {
                    cn_j = topo.coordination_numbers(j);
                }
                if (k < static_cast<int>(topo.coordination_numbers.rows())) {
                    cn_k = topo.coordination_numbers(k);
                }
                // For torsion CN correction, use simple neighbor counts to match XTB behavior
                // XTB uses raw neighbor count (topo%nb(20,i)) rather than effective CN
                if (i < topo.neighbor_counts.rows()) {
                    cn_i_val = topo.neighbor_counts(i);
                }
                if (l < topo.neighbor_counts.rows()) {
                    cn_l_val = topo.neighbor_counts(l);
                }

                // Get topological charges (qa) for the fqq correction.
                // fqq = 1 + |qa_j*qa_k|*qfacTOR (gfnff_ini.f90:1602; xtb uses topo%qa).
                // NOTE (Jul 2026): routed to topology_charges (Phase-1 EEQ). An attempt to use the
                // final eeq_charges (== Coulomb charges) instead closed the S30L 27/28 charged-host
                // torsion deficit but REGRESSED the gfnff_val_* tests (caffeine, CH3OCH3, triose,
                // acetic_acid_dimer, complex, polymer): curcuma's two-phase EEQ (Phase-1
                // topology_charges vs Phase-2 eeq_charges) is NOT consistently equivalent to xtb's
                // single topo%qa — for neutral small molecules Phase-1 is closer, for charged
                // hosts Phase-2 is closer. The correct fix requires resolving the EEQ two-phase
                // inconsistency vs Fortran's single solve, not just re-routing fqq. Left as-is.
                double qa_j = 0.0, qa_k = 0.0;
                if (j < m_atoms.size() && k < m_atoms.size()) {
                    if (topo.topology_charges.rows() > 0) {
                        qa_j = (j < topo.topology_charges.rows()) ? topo.topology_charges(j) : 0.0;
                        qa_k = (k < topo.topology_charges.rows()) ? topo.topology_charges(k) : 0.0;
                    } else if (m_charges.size() > 0) {
                        // Fallback to m_charges ONLY if topology_charges is empty (e.g. single-phase mode)
                        qa_j = (j < m_charges.size()) ? m_charges(j) : 0.0;
                        qa_k = (k < m_charges.size()) ? m_charges(k) : 0.0;
                    }
                }

                // DEBUG: Check if charges are available (first torsion only)
                static bool charge_debug_printed = false;
                if (!charge_debug_printed && i == 0) {
                    if (CurcumaLogger::get_verbosity() >= 3) {
                        CurcumaLogger::info("\nCHARGE DEBUG:");
                        CurcumaLogger::info(fmt::format("  topo.topology_charges.rows() = {}", topo.topology_charges.rows()));
                        if (topo.topology_charges.rows() > 0) {
                            CurcumaLogger::info(fmt::format("  qa_j (atom {}) = {:.6f}", j, qa_j));
                            CurcumaLogger::info(fmt::format("  qa_k (atom {}) = {:.6f}", k, qa_k));
                            std::string charges_str = "  All topology charges: [";
                            for (int idx = 0; idx < std::min(6, (int)topo.topology_charges.rows()); ++idx) {
                                charges_str += fmt::format("{:.4f} ", topo.topology_charges(idx));
                            }
                            CurcumaLogger::info(charges_str + "]");
                        }
                    }
                    charge_debug_printed = true;
                }

                // Get bond type for central j-k bond (Fortran btyp)
                int btyp_jk = (bond_idx < bond_types.size()) ? bond_types[bond_idx] : 1;

                auto params = getGFNFFTorsionParameters(
                    m_atoms[i], m_atoms[j], m_atoms[k], m_atoms[l],
                    hybridization[j], hybridization[k],
                    qa_j, qa_k,
                    cn_i_val, cn_l_val,
                    in_ring, ring_size, i, j, k, l,
                    btyp_jk
                );

                // ==========================================================
                // STEP 7: Store primary torsion if above threshold
                // ==========================================================
                const double fcthr = T().gen.fcthr;  // Force constant threshold (Hartree), runtime table
                if (std::abs(params.barrier_height) >= fcthr) {
                    if (CurcumaLogger::get_verbosity() >= 3) {
                        CurcumaLogger::info(fmt::format("TORSION_DEBUG | {} | {} | {} | {} | {} | {:.2f} | {:.6f} | {:.6f}",
                            params.periodicity, l, j, k, i, params.phase_shift * 180.0 / M_PI, params.barrier_height, phi));
                    }
                    Dihedral d;
                    d.type = 3;
                    // Fortran convention atom ordering (ll-ii-jj-kk): swap terminal atoms
                    d.i = l;  // ll = neighbor of jj
                    d.j = j;  // ii = central atom 1
                    d.k = k;  // jj = central atom 2
                    d.l = i;  // kk = neighbor of ii
                    d.n = params.periodicity;
                    d.V = params.barrier_height;
                    d.phi0 = params.phase_shift;
                    d.is_extra = false;
                    d.is_nci = false;

                    dihedrals.push_back(d);
                    torsion_count++;
                }

                // ==========================================================
                // STEP 7C: rev-gfnff sugar torsion candidates (Claude Generated, Nov 13, 2026)
                // ==========================================================
                // Opt-in (-gfnff.rev_tors_occo_gauche, -gfnff.rev_tors_anomeric, kcal/mol, default 0),
                // revgfnff only. Each adds an ordinary torsion entry n = 2, phi0 = 90 deg, so the kernel
                // (calcDihedrals: E = V (1 + cos(n (phi - phi0) + pi)) x damping) gives V (1 + cos 2 phi):
                // gauche (+-60 deg) costs 0.5 V, anti and syn 2 V. Physics: the gauche effect of vicinal
                // O-C-C-O (n(O) -> sigma*(C-O) hyperconjugation; GFN-FF has only the ACYCLIC n = 1 extra
                // torsion of STEP 7B, so ring C-C bonds carry no gauche preference at all) and the
                // generalised anomeric effect of O-C-O-R around an acetal carbon. With the Fortran atom
                // order (l, j, k, i) the kernel's phi is -phi(i,j,k,l); the term is even in phi, so the
                // sign does not matter. Nothing here runs when both values are 0 (bit-identical).
                // Docs: docs/REV_GFNFF_SUGAR_TORSION.md.
                if (m_rev_settings.enabled
                    && (m_rev_settings.tors_occo_gauche != 0.0 || m_rev_settings.tors_anomeric != 0.0)) {
                    const int zi = m_atoms[i], zj = m_atoms[j], zk = m_atoms[k], zl = m_atoms[l];
                    // The kernel multiplies every torsion by the three-distance damping of the reference
                    // (1/(1 + (r^2/rcut)^2) per pair, rcut = atcutt (rcov_a + rcov_b)^2 with the 4/3-scaled D3
                    // radii, on the two 1,3 distances and the central bond), which is about 0.003 for a
                    // bonded O-C-C-O chain. So that V means kcal/mol of the EFFECTIVE barrier, V is divided
                    // by that damping evaluated once at ideal distances (1,3 pairs 2.40 A, central bond
                    // r_c): a constant per element quartet, independent of the input geometry.
                    auto ideal_damping = [&](double r_central_A) {
                        const double atcutt = T().gen.atcutt;
                        auto rcov = [&](int z) { return GFNFFParameters::covalent_rad_d3[z - 1] * (4.0 / 3.0); };
                        auto f = [&](int za, int zb, double r_A) {
                            const double r2 = std::pow(r_A * GFNFFParameters::gfnff_aatoau, 2);
                            const double rcut = atcutt * std::pow(rcov(za) + rcov(zb), 2);
                            return 1.0 / (1.0 + std::pow(r2 / rcut, 2));
                        };
                        return f(zl, zj, 2.40) * f(zj, zk, r_central_A) * f(zk, zi, 2.40);
                    };
                    auto push_twofold = [&](double v_kcal, double r_central_A, const char* tag) {
                        Dihedral rd;
                        rd.type = 3;
                        rd.i = l; rd.j = j; rd.k = k; rd.l = i;   // Fortran convention as in STEP 7
                        rd.n = 2;
                        rd.V = CurcumaUnit::Energy::kcalmol_to_hartree(v_kcal) / ideal_damping(r_central_A);
                        rd.phi0 = 0.5 * M_PI;
                        rd.is_extra = false;
                        rd.is_nci = false;
                        dihedrals.push_back(rd);
                        rev_tors_count++;
                        if (CurcumaLogger::get_verbosity() >= 3)
                            CurcumaLogger::info(fmt::format("REV_TORS_DEBUG | {} | 2 | {} | {} | {} | {} | 90.00 | {:.6f} | {:.6f}",
                                tag, l, j, k, i, rd.V, phi));
                    };
                    // (a) O-C(sp3)-C(sp3)-O, ring or acyclic
                    if (m_rev_settings.tors_occo_gauche != 0.0 && zi == 8 && zl == 8 && zj == 6 && zk == 6
                        && hybridization[j] == 3 && hybridization[k] == 3)
                        push_twofold(m_rev_settings.tors_occo_gauche, 1.53, "OCCO");
                    // (b) O-C-O-R with the central sp3 carbon carrying both oxygens (acetal / glycosidic C)
                    if (m_rev_settings.tors_anomeric != 0.0) {
                        const bool acetal_j = (zj == 6 && hybridization[j] == 3 && zk == 8 && zi == 8);  // i(O)-j(C)-k(O)-l
                        const bool acetal_k = (zk == 6 && hybridization[k] == 3 && zj == 8 && zl == 8);  // i-j(O)-k(C)-l(O)
                        if (acetal_j || acetal_k)
                            push_twofold(m_rev_settings.tors_anomeric, 1.43, "OCOR");
                    }
                }

                // ==========================================================
                // STEP 7B: Extra sp3-sp3 torsion (n=1 gauche)
                // ==========================================================
                // Claude Generated (Feb 10, 2026): Merged into primary loop to match Fortran
                // Reference: gfnff_ini.f90:1983-2001
                // Extra torsion runs for ALL quartets meeting sp3+acyclic+btyp<5,
                // INDEPENDENT of whether primary torsion passed fcthr threshold.
                // Reuses CORRECTED fij/fkl/fqq from getGFNFFTorsionParameters().
                {
                    const double torsf_extra_C = T().gen.torsf_extra_C; // runtime tables (Sep 2026)
                    const double torsf_extra_N = T().gen.torsf_extra_N;
                    const double torsf_extra_O = T().gen.torsf_extra_O;

                    bool sp3_central = (hybridization[j] == 3) && (hybridization[k] == 3);
                    bool sp3_outer = (hybridization[i] == 3) && (hybridization[l] == 3);
                    bool acyclic = !in_ring;
                    int btyp_val = (bond_idx < bond_types.size()) ? bond_types[bond_idx] : 0;

                    if (sp3_central && sp3_outer && acyclic && btyp_val < 5
                        && params.fij_corrected > 0.0 && params.fkl_corrected > 0.0) {
                        double ff = torsf_extra_C;
                        if (m_atoms[j] == 7 || m_atoms[k] == 7) ff = torsf_extra_N;
                        if (m_atoms[j] == 8 || m_atoms[k] == 8) ff = torsf_extra_O;

                        double extra_barrier = ff * params.fij_corrected * params.fkl_corrected * params.fqq;

                        if (!std::isnan(extra_barrier) && !std::isinf(extra_barrier)) {
                            if (CurcumaLogger::get_verbosity() >= 3) {
                                CurcumaLogger::info(fmt::format("EXTRA_TORSION_DEBUG | 1 | {} | {} | {} | {} | 180.00 | {:.6f} | {:.6f}",
                                    l, j, k, i, extra_barrier, phi));
                            }
                            Dihedral ed;
                            ed.type = 3;
                            ed.i = l;
                            ed.j = j;
                            ed.k = k;
                            ed.l = i;
                            ed.n = 1;
                            ed.V = extra_barrier;
                            ed.phi0 = M_PI;
                            ed.is_extra = true;
                            ed.is_nci = false;

                            extra_dihedrals.push_back(ed);
                            extra_torsion_count++;

                            if (CurcumaLogger::get_verbosity() >= 3) {
                                CurcumaLogger::info(fmt::format(
                                    "  EXTRA SP3-SP3 (inline): {}-{}-{}-{} barrier={:.6f} Eh (ff={:.2f})",
                                    l, j, k, i, extra_barrier, ff));
                            }
                        }
                    }
                }
            }
        }
    }

    // ==========================================================================
    // Claude Generated (Jan 24, 2026): NORMALIZATION REMOVED
    // ==========================================================================
    // CRITICAL: The Fortran reference (external/gfnff/src/gfnff_engrad.F90:525-542)
    // uses SIMPLE SUMMATION for primary torsions - NO per-bond averaging, NO 0.5 factor!
    //
    // The previous "fix" with 0.5 factor and per-bond averaging was INCORRECT.
    // Reference verification:
    //   - Primary torsions (line 539): etors = etors + etmp (simple sum)
    //   - NCI Type 2/3 ONLY (line 2793): etors = etors / ntors (NOT primary!)
    //   - Energy formula (line 1272): et = (1+cos)*vtors(2) with range [0, 2V] INTENTIONALLY
    //
    // If energy is ~10× too large, the error is in FORCE CONSTANT GENERATION (vtors(2,m)),
    // not in energy accumulation. Investigate:
    //   1. H-count correction: (nH_j * nH_k)^0.07
    //   2. CN/charge corrections in fijk factors
    //   3. Hybridization-based parameter selection
    //
    // Diagnostic output below helps identify the real source of error.
    // ==========================================================================

    // Diagnostic: Per-torsion parameter summary
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("\n=== PRIMARY TORSION PARAMETER DIAGNOSTICS ===");
        CurcumaLogger::info(fmt::format("Total primary torsions generated: {}", torsion_count));

        // Aggregate statistics
        double total_V = 0.0;
        double max_V = 0.0;
        double min_V = 1e10;
        for (const auto& t : dihedrals) {
            total_V += t.V;
            max_V = std::max(max_V, t.V);
            min_V = std::min(min_V, t.V);
        }

        CurcumaLogger::info(fmt::format("Sum of all V (barrier heights): {:.6f} Eh", total_V));
        CurcumaLogger::info(fmt::format("V range: [{:.6f}, {:.6f}] Eh", min_V, max_V));
        CurcumaLogger::info(fmt::format("Average V: {:.6f} Eh", total_V / std::max(1, torsion_count)));

        // Per-bond quartet counts (for reference only, not used for normalization)
        std::map<std::pair<int, int>, int> quartets_per_bond;
        for (const auto& t : dihedrals) {
            std::pair<int, int> bond_key = (t.j < t.k) ? std::make_pair(t.j, t.k) : std::make_pair(t.k, t.j);
            quartets_per_bond[bond_key]++;
        }
        CurcumaLogger::info(fmt::format("Number of central bonds with torsions: {}", quartets_per_bond.size()));

        // Detailed per-torsion output at verbosity 3
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("\nPer-torsion details (first 20):");
            int count = 0;
            for (const auto& t : dihedrals) {
                if (count >= 20) break;
                CurcumaLogger::info(fmt::format(
                    "  Torsion {}-{}-{}-{}: V={:.6f} Eh, n={:.0f}, phi0={:.2f}°",
                    t.i, t.j, t.k, t.l, t.V, static_cast<double>(t.n), t.phi0 * 180.0 / M_PI));
                count++;
            }
        }
        CurcumaLogger::info("=== END TORSION DIAGNOSTICS ===\n");
    }

    // ==========================================================================
    // STEP 8: Report results
    // ==========================================================================
    if (torsion_count == 0) {
        CurcumaLogger::warn("GFN-FF: No torsions detected (molecule may be too small or linear)");
    } else {
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("GFN-FF detected " + std::to_string(torsion_count) + " torsions");
        }

        // Claude Generated (Jan 2, 2026): Verbosity 2 output for torsion summary
        if (CurcumaLogger::get_verbosity() >= 2) {
            int primary_count = torsion_count;
            CurcumaLogger::result(fmt::format("GFN-FF torsions: {} primary (n=2,3), {} extra sp3-sp3 (n=1)",
                                               primary_count, extra_torsion_count));
            if (rev_tors_count > 0)
                CurcumaLogger::result(fmt::format("rev-gfnff sugar torsion candidates: {} entries (n=2, phi0=90; occo {} / anomeric {} kcal/mol)",
                                                   rev_tors_count, m_rev_settings.tors_occo_gauche, m_rev_settings.tors_anomeric));
        }

        // Debug output for analysis
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("DEBUG: Total iterations: {}, Unique torsions: {}", total_iterations, generated_torsions.size()));
            CurcumaLogger::info("DEBUG: All generated torsions:");
            int torsion_index = 0;
            for (const auto& torsion : generated_torsions) {
                CurcumaLogger::info(fmt::format("  {} : [{}, {}, {}, {}]", torsion_index++, torsion[0], torsion[1], torsion[2], torsion[3]));
            }
        }

        // Optional: Print summary by periodicity
        int n1_count = 0, n2_count = 0, n3_count = 0;
        for (const auto& d : dihedrals) {
            if (d.n == 1) n1_count++;
            else if (d.n == 2) n2_count++;
            else if (d.n == 3) n3_count++;
        }

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("  Periodicity distribution: n=1 (" + std::to_string(n1_count) +
                               "), n=2 (" + std::to_string(n2_count) +
                               "), n=3 (" + std::to_string(n3_count) + ")");
        }
    }

    // ==========================================================================
    // KNOWN LIMITATIONS (Phase 1.1)
    // ==========================================================================
    // The following features are NOT yet implemented:
    //
    // 1. **Ring strain corrections**: Small rings (3, 4, 5) should have
    //    reduced torsional barriers. Requires ring detection (Phase 2).
    //
    // 2. **Conjugation corrections**: Conjugated systems (aromatics, polyenes)
    //    should have increased barriers to maintain planarity. Requires
    //    pi-system detection (Phase 2).
    //
    // 3. **Multiple torsion terms**: Full GFN-FF uses up to 3 cosine terms
    //    per bond (e.g., n=1, n=2, n=3 for sp³-sp³). We use only dominant term.
    //
    // 4. **NCI damping**: Non-covalent interaction corrections for torsions
    //    involving weak bonds. Requires advanced topology analysis.
    //
    // 5. **Hyperconjugation**: Special treatment for C-C bonds adjacent to
    //    heteroatoms. Requires charge analysis (Phase 3).
    //
    // **Impact**: Energy differences of 1-3 kcal/mol compared to full GFN-FF
    // for complex molecules with rings/conjugation. Acceptable for Phase 1.

    // Claude Generated (February 2026): Report timing at verbosity 1+
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    if (CurcumaLogger::get_verbosity() >= 1) {
        CurcumaLogger::result_fmt("GFN-FF torsion generation: {} ms", duration.count());
    }

    return {std::move(dihedrals), std::move(extra_dihedrals)};
}

// JSON wrapper — delegates to native generator for disk-cache compatibility
json GFNFF::generateGFNFFTorsions() const
{
    auto [primary, extra] = generateTorsionsNative();
    json result = json::array();
    auto to_json = [](const Dihedral& d) {
        json j;
        j["type"] = d.type;
        j["i"] = d.i; j["j"] = d.j; j["k"] = d.k; j["l"] = d.l;
        j["n"] = d.n; j["V"] = d.V; j["phi0"] = d.phi0;
        j["is_extra"] = d.is_extra;
        j["is_nci"] = d.is_nci;
        return j;
    };
    for (const auto& d : primary) result.push_back(to_json(d));
    for (const auto& d : extra) result.push_back(to_json(d));
    return result;
}

std::vector<GFNFFSTorsion> GFNFF::generateSTorsionsNative() const
{
    /**
     * @brief Generate GFN-FF triple bond torsion (sTors_eg) parameters — native struct version
     *
     * Specialized torsion for rotation around sp-sp systems like alkynes.
     *
     * Reference: external/gfnff/src/gfnff_ini.f90:2308 (specialTorsList)
     * Chain: ii(1) - jj(2) - i(3) - nbi(4) - kk(5) - ll(6)
     * Special torsion uses atoms 1, 2, 5, 6 (ii, jj, kk, ll).
     *
     * Claude Generated (March 2026)
     */
    const TopologyInfo& topo = getCachedTopology();
    const std::vector<std::pair<int, int>>& bond_list = getCachedBondList();
    const std::vector<int>& hybridization = topo.hybridization;
    std::vector<GFNFFSTorsion> storsions;

    // Claude Generated (Jul 2026): use the topology adjacency (Fortran topo%nb = nbdum
    // mixture), not a rebuild from the raw bond list. See docs/GFNFF_NEIGHBOR_LISTS.md.
    const std::vector<std::vector<int>>& neighbors = topo.adjacency_list;

    // Fortran gfnff_ini.f90:1908-1924 pre-counts candidate triple bonds ("nn") with only the
    // two-neighbour-carbon test, allocates sTorsl(6,nn), and then lets specialTorsList fill
    // however many actually survive the distance/sp2/C1/C4 filters. nn is therefore an upper
    // bound on the filled entries, and it is the "m" the buggy energy loop uses - so the
    // reference-emulation path below needs it. Cheap to track, unused otherwise.
    int nn_precount = 0;

    for (int i = 0; i < m_atomcount; ++i) {
        // Carbon with two neighbors (potential sp center)
        if (m_atoms[i] == 6 && neighbors[i].size() == 2) {
            for (int nbi : neighbors[i]) {
                if (nbi <= i) continue; // Avoid double counting
                if (m_atoms[nbi] == 6 && neighbors[nbi].size() == 2) ++nn_precount;

                // Other carbon with two neighbors
                if (m_atoms[nbi] == 6 && neighbors[nbi].size() == 2) {
                    // Check triple bond distance (r <= 2.37 Bohr)
                    double r_inbi = (m_geometry_bohr.row(i) - m_geometry_bohr.row(nbi)).norm();

                    if (r_inbi <= 2.37) {
                        // i-nbi is a triple bond. Find jj and kk.
                        int jj = -1;
                        for (int nb_i : neighbors[i]) {
                            if (nb_i != nbi && m_atoms[nb_i] == 6) jj = nb_i;
                        }
                        int kk = -1;
                        for (int nb_nbi : neighbors[nbi]) {
                            if (nb_nbi != i && m_atoms[nb_nbi] == 6) kk = nb_nbi;
                        }

                        if (jj == -1 || kk == -1) continue;

                        // Check jj and kk are sp2 carbons
                        if (hybridization[jj] == 2 && hybridization[kk] == 2 &&
                            m_atoms[jj] == 6 && m_atoms[kk] == 6) {

                            // Find ii (neighbor of jj, excluding i) and ll (neighbor of kk, excluding nbi)
                            // Porting Fortran "last one in file" logic: take largest index
                            int ii = -1;
                            for (int nb_jj : neighbors[jj]) {
                                if (nb_jj != i && hybridization[nb_jj] == 2 &&
                                    m_atoms[nb_jj] == 6 && neighbors[nb_jj].size() == 3) {
                                    if (nb_jj > ii) ii = nb_jj;
                                }
                            }
                            int ll = -1;
                            for (int nb_kk : neighbors[kk]) {
                                if (nb_kk != nbi && hybridization[nb_kk] == 2 &&
                                    m_atoms[nb_kk] == 6 && neighbors[nb_kk].size() == 3) {
                                    if (nb_kk > ll) ll = nb_kk;
                                }
                            }

                            if (ii != -1 && ll != -1) {
                                GFNFFSTorsion s;
                                s.i = ii;
                                s.j = jj;
                                s.k = kk;
                                s.l = ll;
                                s.erefhalf = 3.75e-4; // 1.97 kJ/mol
                                storsions.push_back(s);
                            }
                        }
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // Opt-in: reproduce the reference implementation's sTors loop bug
    // ------------------------------------------------------------------
    // gfnff_engrad.F90:494-503 loops "do i=1,m" but calls sTors_eg(m, n, ...), and sTors_eg
    // reads topo%sTorsl(:,m) - the array SIZE, not the loop index. Both pprcht/gfnff and
    // xtb 6.7.1 therefore evaluate ONLY the last allocated column, m times, and never touch
    // the others; its guard "if (.not. any(sTorsl(:,m) == 0))" additionally zeroes the whole
    // term whenever fewer entries survived the filters than were allocated.
    // Emitting m copies of the last entry reproduces both the energy and the gradient exactly.
    // Off by default: curcuma sums every torsion, which is what the term is for (erefhalf is
    // a DLPNO-CCSD(T) diphenylacetylene value, not a fitted parameter, so summing correctly
    // does not invalidate the GFN-FF parametrisation).
    if (m_parameters.value("storsion_reference_loop_bug", false)) {
        if (static_cast<int>(storsions.size()) != nn_precount) {
            storsions.clear();  // last column never filled -> reference contributes zero
        } else if (!storsions.empty()) {
            storsions.assign(static_cast<size_t>(nn_precount), storsions.back());
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2 && !storsions.empty()) {
        CurcumaLogger::success(fmt::format("Generated {} GFN-FF triple bond torsions (sTors_eg)", storsions.size()));
    }

    return storsions;
}

// JSON wrapper — delegates to native generator for disk-cache compatibility
json GFNFF::generateGFNFFSTorsions() const
{
    auto storsions = generateSTorsionsNative();
    json result = json::array();
    for (const auto& s : storsions) {
        json stors;
        stors["i"] = s.i;
        stors["j"] = s.j;
        stors["k"] = s.k;
        stors["l"] = s.l;
        stors["erefhalf"] = s.erefhalf;
        result.push_back(stors);
    }
    return result;
}
