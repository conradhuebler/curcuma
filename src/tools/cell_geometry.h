/*
 * <General (triclinic) periodic cell geometry for the force-field engine>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 0): CellGeometry carries a periodic cell
 * of any shape for GFN-FF. An orthorhombic cell keeps the OrthoCell statements of Nov 2026 verbatim (field `oc`,
 * flag `ortho`), so every orthorhombic result stays bitwise; a skewed cell is reduced once (greedy Minkowski
 * reduction, integer matrix M with A_red = A_user M) and imaged by fractional rounding (cell_mic_kernel.h).
 * Convention: the lattice vectors are the COLUMNS of A (r = A s), A and Ainv are stored column-major.
 */

#pragma once

#include "src/tools/cell_mic_kernel.h"
#include "src/tools/pbc_utils.h"

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

namespace PBCUtils {

/*! \brief Periodic cell of any shape as the force-field engine sees it - Claude Generated (Dec 2026)
 *
 * The engine works with the REDUCED cell A = A_user M (same lattice, shortest basis); atoms are never moved and
 * the user cell stays in the Molecule (trajectory, restart, screen). Lengths in the caller's unit (GFN-FF: Bohr).
 * - active false: no cell; every function is a no-op.
 * - ortho true: the reduced cell is rectangular (isOrthorhombic, rel. 1e-10); `oc` is what makeOrthoCell() gives
 *   and every consumer takes its Nov 2026 orthorhombic statements. A, Ainv, len, width, volume are filled as well
 *   (width = len = oc.L, volume = L0 L1 L2 in that order).
 * - ortho false: general path; oc is inactive.
 */
struct CellGeometry {
    CellGeometry() = default;
    /// Implicit on purpose: an OrthoCell is the orthorhombic CellGeometry (M = I), so callers that still hold an
    /// OrthoCell (tests, xTB) can pass it where a CellGeometry is expected. Same as cellGeometryFromOrtho().
    CellGeometry(const OrthoCell& oc);

    bool active = false;
    bool ortho = false;
    OrthoCell oc;                                   ///< filled when ortho
    double A[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };    ///< reduced lattice, column-major, columns = lattice vectors
    double Ainv[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 }; ///< inverse, column-major; row a = reciprocal vector b_a (no 2 pi)
    double len[3] = { 0, 0, 0 };                    ///< |a_a| of the reduced vectors
    double width[3] = { 0, 0, 0 };                  ///< perpendicular widths w_a = 1/|b_a| = V/|a_b x a_c|
    double volume = 0.0;                            ///< |det A|
    int M[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };       ///< A_red = A_user M, column-major, det M = +-1
    bool reduced = false;                           ///< M is not the identity

    /// Half of this bounds every cutoff: the fractional-rounding minimum image is exact below w_min/2.
    double minWidth() const { return std::min(width[0], std::min(width[1], width[2])); }
    Eigen::Matrix3d matrix() const { return Eigen::Map<const Eigen::Matrix3d>(A); }
    Eigen::Matrix3d inverseMatrix() const { return Eigen::Map<const Eigen::Matrix3d>(Ainv); }
    Eigen::Matrix3i reductionMatrix() const { return Eigen::Map<const Eigen::Matrix3i>(M); }
};

/*! \brief Options of makeCellGeometry() - Claude Generated (Dec 2026); both are developer/test switches. */
struct CellGeometryOptions {
    bool force_general = false;  ///< take the general path even for a rectangular cell (-gfnff.dev_cell_general)
    bool reduce = true;          ///< greedy Minkowski reduction of a skewed cell (-gfnff.dev_cell_reduce)
};

/*! \brief Greedy Minkowski reduction of a 3D lattice basis - Claude Generated (Dec 2026)
 * \param A_user lattice vectors as columns
 * \param M      out: integer matrix with det M = +-1 and A_red = A_user M
 * \return number of passes (0 = already reduced); -1 when 100 passes did not converge (M is then still a valid
 *         unimodular matrix of the last state)
 *
 * Greedy algorithm (Nguyen and Stehle, "Low-dimensional lattice basis reduction revisited", ACM Trans. Algorithms
 * 5(4) (2009), doi:10.1145/1597036.1597050; bibliographic data checked against Crossref, the statement that the
 * greedy algorithm yields a Minkowski-reduced basis in dimension <= 4 is from memory, not checked against the text):
 * sort the basis by length, Lagrange-reduce the two shortest vectors, replace the longest by its distance to the
 * closest vector of the 2D sublattice (integer combinations searched within +-2 of the real projection), repeat
 * while some vector gets shorter by more than relative 1e-12. An already reduced basis returns M = I. The caller
 * forms A_red once as A_user M, so a cell such as (a, b + a, c) reduces to (a, b, c) without rounding.
 */
int reduceLatticeGreedy(const Eigen::Matrix3d& A_user, Eigen::Matrix3i& M);

/*! \brief Reduction used by makeCellGeometry() - Claude Generated (Dec 2026)
 * \param M out: A_red = A_user M, det M = +-1
 * \return passes of the longer of the two reductions, -1 when one did not converge
 *
 * Two candidates: the greedy reduction of the direct basis (short lattice vectors) and of the reciprocal basis
 * (largest w_min, optimal: 1/w_min is then the third successive minimum of the reciprocal lattice). The direct one
 * is taken unless the reciprocal one has a larger w_min by more than relative 1e-12; the result is normalised
 * (axis-aligned -> exactly diagonal and positive, otherwise det > 0). Deviation from the plan (direct reduction
 * only): the direct reduction can lower w_min (measured, see the .cpp), and w_min bounds every cutoff.
 */
int reduceCellForMinimumImage(const Eigen::Matrix3d& A_user, Eigen::Matrix3i& M);

/*! \brief Build the engine cell from the user cell - Claude Generated (Dec 2026)
 * \param cell_user lattice matrix (columns = lattice vectors, any unit)
 * \param error     set and an inactive cell returned for a singular or non-finite matrix
 *
 * A rectangular user cell (isOrthorhombic(), rel. 1e-10, Q6 of the plan) gives ortho = true with oc =
 * makeOrthoCell(cell_user), M = I: the orthorhombic path of Nov 2026 unchanged. A skewed cell is reduced (unless
 * opt.reduce is false); a reduced cell that is rectangular again takes the orthorhombic path on A_red.
 */
CellGeometry makeCellGeometry(const Eigen::Matrix3d& cell_user, std::string& error,
    const CellGeometryOptions& opt = CellGeometryOptions());

/*! \brief The same reduction applied to a scaled user cell (barostat) - Claude Generated (Dec 2026)
 *
 * A_red = new_user M with the stored M, no new reduction (isotropic scaling keeps a reduced basis reduced). An
 * orthorhombic cell without reduction goes through makeOrthoCell(new_user) as in GFNFF::updateCell of Nov 2026.
 */
CellGeometry rescaleCellGeometry(const CellGeometry& old, const Eigen::Matrix3d& new_user, std::string& error,
    const CellGeometryOptions& opt = CellGeometryOptions());

/*! \brief CellGeometry of an existing OrthoCell (ortho path, M = I) - Claude Generated (Dec 2026). */
CellGeometry cellGeometryFromOrtho(const OrthoCell& oc);

/*! \brief General-cell minimum image, out of line so the inlined orthorhombic path keeps its code - Claude Generated (Dec 2026) */
void minimumImageGeneral(const CellGeometry& cell, double& dx, double& dy, double& dz);

/*! \brief Minimum image of a displacement in place - Claude Generated (Dec 2026)
 *
 * Inactive: no-op. Orthorhombic: the statements of applyMinimumImageOrtho() (Nov 2026) verbatim. General:
 * fractional rounding in the reduced cell (minimumImageKernel), exact for distances below minWidth()/2.
 */
inline void minimumImage(const CellGeometry& cell, double& dx, double& dy, double& dz)
{
    if (!cell.active)
        return;
    if (cell.ortho) {
        dx = minimumImageOrtho(dx, cell.oc.L[0], cell.oc.inv_L[0]);
        dy = minimumImageOrtho(dy, cell.oc.L[1], cell.oc.inv_L[1]);
        dz = minimumImageOrtho(dz, cell.oc.L[2], cell.oc.inv_L[2]);
        return;
    }
    minimumImageGeneral(cell, dx, dy, dz);
}

/*! \brief Exact minimum image at ANY distance, in place - Claude Generated (Dec 2026, triclinic stage 1)
 *
 * Orthorhombic and inactive: as minimumImage() (per-axis rounding is exact at every distance). General: the fractional
 * rounding first; when the result is not below w_min/2 the lattice vectors n with |s_k - n_k| <= |d| / w_k (s = fractional
 * coordinates of the rounded vector d, w_k = perpendicular widths) are searched, which contain the shortest image
 * (its fractional coordinates are bounded by its length over the widths, and it is not longer than d). For Verlet-list
 * builds whose radius exceeds w_min/2 (the D4 build radius): the list's skin argument needs the true minimum distance.
 */
void minimumImageExact(const CellGeometry& cell, double& dx, double& dy, double& dz);

/*! \brief Cutoffs against half the smallest perpendicular width - Claude Generated (Dec 2026)
 *
 * Orthorhombic: checkCutoffsAgainstCell(cell.oc, ...) with its Nov 2026 message (w = L). General: every radius
 * must be < w_min/2; the message names w_min/2, the widths and the reduced lengths.
 */
std::string checkCutoffsAgainstCell(const CellGeometry& cell,
    const std::vector<std::pair<std::string, double>>& cutoffs, const std::string& unit);

/*! \brief One-line description of the engine cell (lengths, angles, widths, M) - Claude Generated (Dec 2026) */
std::string describeCellGeometry(const CellGeometry& cell, const std::string& unit);

/*! \brief Wrapped fractional coordinate s - floor(s) of a position along reduced axis a, in [0, 1) - Claude Generated (Dec 2026) */
inline double wrappedFraction(const CellGeometry& cell, int a, double x, double y, double z)
{
    double s = cell.Ainv[a] * x + cell.Ainv[3 + a] * y + cell.Ainv[6 + a] * z;
    s -= std::floor(s);
    if (s >= 1.0)
        s = 0.0;
    return s;
}

} // namespace PBCUtils
