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
 * Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 0): reduction, construction and the
 * out-of-line general minimum image of CellGeometry (declared and documented in cell_geometry.h).
 */

#include "src/tools/cell_geometry.h"

#include <fmt/format.h>

#include <algorithm>
#include <cmath>

namespace PBCUtils {

namespace {

// Claude Generated (Dec 2026): permute or combine columns of B and M together.
void swapColumns(Eigen::Matrix3d& B, Eigen::Matrix3i& M, int i, int j)
{
    if (i == j)
        return;
    B.col(i).swap(B.col(j));
    M.col(i).swap(M.col(j));
}

// Sort columns by length, ascending (stable on ties: three-element insertion sort).
void sortByLength(Eigen::Matrix3d& B, Eigen::Matrix3i& M)
{
    for (int i = 1; i < 3; ++i)
        for (int j = i; j > 0 && B.col(j).squaredNorm() < B.col(j - 1).squaredNorm(); --j)
            swapColumns(B, M, j, j - 1);
}

constexpr double kRelImprove = 1e-12;

// Lagrange (Gauss) reduction of columns 0 and 1 (|b0| <= |b1| on return). Returns true when something changed.
bool lagrangeReduce(Eigen::Matrix3d& B, Eigen::Matrix3i& M)
{
    bool changed = false;
    for (int it = 0; it < 200; ++it) {
        if (B.col(1).squaredNorm() < B.col(0).squaredNorm()) {
            swapColumns(B, M, 0, 1);
            changed = true;
        }
        const double n0 = B.col(0).squaredNorm();
        const double mu = std::round(B.col(0).dot(B.col(1)) / n0);
        if (mu == 0.0)
            break;
        const Eigen::Vector3d cand = B.col(1) - mu * B.col(0);
        if (!(cand.squaredNorm() < B.col(1).squaredNorm() * (1.0 - kRelImprove)))
            break;
        B.col(1) = cand;
        M.col(1) -= static_cast<int>(mu) * M.col(0);
        changed = true;
    }
    return changed;
}

// Replace column 2 by its distance vector to the closest point of the lattice spanned by columns 0 and 1.
bool reduceAgainstPlane(Eigen::Matrix3d& B, Eigen::Matrix3i& M)
{
    const Eigen::Vector3d b0 = B.col(0), b1 = B.col(1), c = B.col(2);
    Eigen::Matrix2d G;
    G << b0.dot(b0), b0.dot(b1), b0.dot(b1), b1.dot(b1);
    const Eigen::Vector2d rhs(b0.dot(c), b1.dot(c));
    const Eigen::Vector2d xy = G.ldlt().solve(rhs);
    if (!std::isfinite(xy(0)) || !std::isfinite(xy(1)))
        return false;
    const long x0 = std::lround(xy(0)), y0 = std::lround(xy(1));
    double best = c.squaredNorm();
    long bx = 0, by = 0;
    for (long x = x0 - 2; x <= x0 + 2; ++x)
        for (long y = y0 - 2; y <= y0 + 2; ++y) {
            if (x == 0 && y == 0)
                continue;
            const double n = (c - static_cast<double>(x) * b0 - static_cast<double>(y) * b1).squaredNorm();
            if (n < best) {
                best = n;
                bx = x;
                by = y;
            }
        }
    if ((bx == 0 && by == 0) || !(best < c.squaredNorm() * (1.0 - kRelImprove)))
        return false;
    B.col(2) = c - static_cast<double>(bx) * b0 - static_cast<double>(by) * b1;
    M.col(2) -= static_cast<int>(bx) * M.col(0) + static_cast<int>(by) * M.col(1);
    return true;
}

// Fill A, Ainv, len, width, volume of a general cell from the reduced matrix.
void fillGeneral(CellGeometry& g, const Eigen::Matrix3d& A)
{
    const Eigen::Matrix3d inv = A.inverse();
    Eigen::Map<Eigen::Matrix3d>(g.A) = A;
    Eigen::Map<Eigen::Matrix3d>(g.Ainv) = inv;
    for (int a = 0; a < 3; ++a) {
        g.len[a] = A.col(a).norm();
        g.width[a] = 1.0 / inv.row(a).norm();
    }
    g.volume = std::abs(A.determinant());
}

// Orthorhombic fill: oc from makeOrthoCell(), A/Ainv diagonal from oc, width = len = L, V = L0 L1 L2.
void fillOrtho(CellGeometry& g, const OrthoCell& oc)
{
    g.ortho = true;
    g.oc = oc;
    for (int k = 0; k < 9; ++k)
        g.A[k] = g.Ainv[k] = 0.0;
    for (int a = 0; a < 3; ++a) {
        g.A[4 * a] = oc.L[a];
        g.Ainv[4 * a] = oc.inv_L[a];
        g.len[a] = oc.L[a];
        g.width[a] = oc.L[a];
    }
    g.volume = oc.L[0] * oc.L[1] * oc.L[2];
}

void storeM(CellGeometry& g, const Eigen::Matrix3i& M)
{
    Eigen::Map<Eigen::Matrix3i>(g.M) = M;
    g.reduced = !(M == Eigen::Matrix3i::Identity());
}

} // namespace

int reduceLatticeGreedy(const Eigen::Matrix3d& A_user, Eigen::Matrix3i& M_out)
{
    Eigen::Matrix3d B = A_user;
    Eigen::Matrix3i M = Eigen::Matrix3i::Identity();
    int passes = 0;
    bool converged = false;
    for (int pass = 0; pass < 100; ++pass) {
        sortByLength(B, M);
        bool changed = lagrangeReduce(B, M);
        changed = reduceAgainstPlane(B, M) || changed;
        if (!changed) {
            converged = true;
            break;
        }
        ++passes;
    }
    // An already reduced basis keeps its order and signs (no permutation by the length sort): idempotent.
    if (converged && passes == 0)
        M = Eigen::Matrix3i::Identity();
    M_out = M;
    return converged ? passes : -1;
}

namespace {

// Claude Generated (Dec 2026): exact inverse of a unimodular integer matrix (adjugate / det, det = +-1).
Eigen::Matrix3i unimodularInverse(const Eigen::Matrix3i& U)
{
    Eigen::Matrix3i adj;
    adj(0, 0) = U(1, 1) * U(2, 2) - U(1, 2) * U(2, 1);
    adj(0, 1) = U(0, 2) * U(2, 1) - U(0, 1) * U(2, 2);
    adj(0, 2) = U(0, 1) * U(1, 2) - U(0, 2) * U(1, 1);
    adj(1, 0) = U(1, 2) * U(2, 0) - U(1, 0) * U(2, 2);
    adj(1, 1) = U(0, 0) * U(2, 2) - U(0, 2) * U(2, 0);
    adj(1, 2) = U(0, 2) * U(1, 0) - U(0, 0) * U(1, 2);
    adj(2, 0) = U(1, 0) * U(2, 1) - U(1, 1) * U(2, 0);
    adj(2, 1) = U(0, 1) * U(2, 0) - U(0, 0) * U(2, 1);
    adj(2, 2) = U(0, 0) * U(1, 1) - U(0, 1) * U(1, 0);
    const int det = U(0, 0) * adj(0, 0) + U(0, 1) * adj(1, 0) + U(0, 2) * adj(2, 0);
    return det * adj;  // det = +-1, so adj / det = det * adj
}

double minWidthOf(const Eigen::Matrix3d& A)
{
    const Eigen::Matrix3d inv = A.inverse();
    return 1.0 / std::max(inv.row(0).norm(), std::max(inv.row(1).norm(), inv.row(2).norm()));
}

// Normalisation of a reduction M. Axis-aligned result (every column has one dominant component, rel. 1e-10):
// permute the columns so that column a points along axis a and make the diagonal positive; otherwise det > 0.
Eigen::Matrix3i normaliseReduction(const Eigen::Matrix3d& A_user, Eigen::Matrix3i M)
{
    // Final matrix formed once from the integer combination (no accumulated rounding).
    const Eigen::Matrix3d R = A_user * M.cast<double>();
    const double scale = R.cwiseAbs().maxCoeff();
    int axis[3] = { -1, -1, -1 };
    bool aligned = scale > 0.0;
    for (int c = 0; c < 3 && aligned; ++c) {
        int dominant = -1, count = 0;
        for (int r = 0; r < 3; ++r)
            if (std::abs(R(r, c)) > 1e-10 * scale) {
                dominant = r;
                ++count;
            }
        if (count != 1)
            aligned = false;
        axis[c] = dominant;
    }
    if (aligned && axis[0] != axis[1] && axis[0] != axis[2] && axis[1] != axis[2]) {
        Eigen::Matrix3i P = Eigen::Matrix3i::Zero();
        for (int c = 0; c < 3; ++c)
            P(c, axis[c]) = (R(axis[c], c) < 0.0) ? -1 : 1;  // new column axis[c] = +-old column c
        M = M * P;
    } else if (R.determinant() < 0.0) {
        M.col(2) = -M.col(2);
    }
    return M;
}

} // namespace

int reduceCellForMinimumImage(const Eigen::Matrix3d& A_user, Eigen::Matrix3i& M_out)
{
    // (1) greedy reduction of the direct basis: short lattice vectors
    Eigen::Matrix3i Md = Eigen::Matrix3i::Identity();
    const int pd = reduceLatticeGreedy(A_user, Md);
    // (2) greedy reduction of the reciprocal basis B = A^-T (columns = reciprocal vectors): B U reduced means
    // A U^-T is the dual basis. A reduced reciprocal basis has the shortest longest reciprocal vector, i.e. the
    // largest smallest perpendicular width w_min = 1/max|b_a| (for a Minkowski-reduced basis, |b_a| are the
    // successive minima in dimension 3). Minkowski reduction of the direct basis alone does not guarantee that:
    // 56 of 10^4 random skewed cells came out with a smaller w_min than the user basis (test_cell_geometry, Dec 2026).
    Eigen::Matrix3i U = Eigen::Matrix3i::Identity();
    const int pr = reduceLatticeGreedy(A_user.inverse().transpose(), U);
    if (pd < 0 || pr < 0)
        return -1;
    const Eigen::Matrix3i Mr = unimodularInverse(U).transpose();
    const double wd = minWidthOf(A_user * Md.cast<double>());
    const double wr = minWidthOf(A_user * Mr.cast<double>());
    // the direct choice unless the reciprocal one is wider by more than rounding
    const Eigen::Matrix3i M = (wr > wd * (1.0 + 1e-12)) ? Mr : Md;
    M_out = (M == Eigen::Matrix3i::Identity()) ? M : normaliseReduction(A_user, M);
    return std::max(pd, pr);
}

CellGeometry makeCellGeometry(const Eigen::Matrix3d& cell_user, std::string& error, const CellGeometryOptions& opt)
{
    CellGeometry g;
    error.clear();
    if (!cell_user.allFinite() || !(std::abs(cell_user.determinant()) > 0.0)) {
        error = "periodic cell matrix is singular or not finite";
        return g;
    }
    if (!opt.force_general && isOrthorhombic(cell_user)) {
        const OrthoCell oc = makeOrthoCell(cell_user, error);
        if (!oc.active)
            return g;
        fillOrtho(g, oc);
        storeM(g, Eigen::Matrix3i::Identity());
        g.active = true;
        return g;
    }
    Eigen::Matrix3i M = Eigen::Matrix3i::Identity();
    if (opt.reduce && !isOrthorhombic(cell_user)) {
        if (reduceCellForMinimumImage(cell_user, M) < 0) {
            error = "lattice reduction of the periodic cell did not converge in 100 passes";
            return CellGeometry();
        }
    }
    const Eigen::Matrix3d A = cell_user * M.cast<double>();
    storeM(g, M);
    if (!opt.force_general && isOrthorhombic(A)) {
        const OrthoCell oc = makeOrthoCell(A, error);
        if (!oc.active)
            return CellGeometry();
        fillOrtho(g, oc);
    } else {
        g.ortho = false;
        fillGeneral(g, A);
    }
    g.active = true;
    return g;
}

CellGeometry rescaleCellGeometry(const CellGeometry& old, const Eigen::Matrix3d& new_user, std::string& error,
    const CellGeometryOptions& opt)
{
    error.clear();
    if (!old.active)
        return makeCellGeometry(new_user, error, opt);
    if (!new_user.allFinite() || !(std::abs(new_user.determinant()) > 0.0)) {
        error = "periodic cell matrix is singular or not finite";
        return CellGeometry();
    }
    const Eigen::Matrix3i M = old.reductionMatrix();
    CellGeometry g;
    storeM(g, M);
    if (old.ortho && !g.reduced) {
        const OrthoCell oc = makeOrthoCell(new_user, error);
        if (!oc.active)
            return CellGeometry();
        fillOrtho(g, oc);
    } else {
        const Eigen::Matrix3d A = new_user * M.cast<double>();
        if (old.ortho) {
            const OrthoCell oc = makeOrthoCell(A, error);
            if (!oc.active)
                return CellGeometry();
            fillOrtho(g, oc);
        } else {
            fillGeneral(g, A);
        }
    }
    g.active = true;
    return g;
}

CellGeometry::CellGeometry(const OrthoCell& o)
{
    if (!o.active)
        return;
    fillOrtho(*this, o);
    storeM(*this, Eigen::Matrix3i::Identity());
    active = true;
}

CellGeometry cellGeometryFromOrtho(const OrthoCell& oc)
{
    return CellGeometry(oc);
}

void minimumImageGeneral(const CellGeometry& cell, double& dx, double& dy, double& dz)
{
    minimumImageKernel(cell.A, cell.Ainv, dx, dy, dz);
}

void minimumImageExact(const CellGeometry& cell, double& dx, double& dy, double& dz)
{
    // Claude Generated (Dec 2026): see cell_geometry.h
    if (!cell.active || cell.ortho) {
        minimumImage(cell, dx, dy, dz);
        return;
    }
    minimumImageKernel(cell.A, cell.Ainv, dx, dy, dz);
    const double r2 = dx * dx + dy * dy + dz * dz;
    const double half = 0.5 * cell.minWidth();
    if (r2 < half * half)
        return;  // unique and exact below w_min/2
    const double r = std::sqrt(r2);
    double s[3];
    int lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        s[k] = cell.Ainv[k] * dx + cell.Ainv[3 + k] * dy + cell.Ainv[6 + k] * dz;
        const double reach = r / cell.width[k] * (1.0 + 1e-12);
        lo[k] = static_cast<int>(std::ceil(s[k] - reach));
        hi[k] = static_cast<int>(std::floor(s[k] + reach));
    }
    double best = r2, bx = dx, by = dy, bz = dz;
    for (int n0 = lo[0]; n0 <= hi[0]; ++n0)
        for (int n1 = lo[1]; n1 <= hi[1]; ++n1)
            for (int n2 = lo[2]; n2 <= hi[2]; ++n2) {
                if (n0 == 0 && n1 == 0 && n2 == 0)
                    continue;
                const double x = dx - (cell.A[0] * n0 + cell.A[3] * n1 + cell.A[6] * n2);
                const double y = dy - (cell.A[1] * n0 + cell.A[4] * n1 + cell.A[7] * n2);
                const double z = dz - (cell.A[2] * n0 + cell.A[5] * n1 + cell.A[8] * n2);
                const double q = x * x + y * y + z * z;
                if (q < best) {
                    best = q;
                    bx = x;
                    by = y;
                    bz = z;
                }
            }
    dx = bx;
    dy = by;
    dz = bz;
}

std::string checkCutoffsAgainstCell(const CellGeometry& cell,
    const std::vector<std::pair<std::string, double>>& cutoffs, const std::string& unit)
{
    if (!cell.active)
        return std::string();
    if (cell.ortho)
        return checkCutoffsAgainstCell(cell.oc, cutoffs, unit);
    const double half = 0.5 * cell.minWidth();
    std::string msg;
    for (const auto& c : cutoffs) {
        if (!(c.second < half))
            msg += fmt::format("\n  {} = {:.4f} {} is not below w_min/2 = {:.4f} {}", c.first, c.second, unit, half, unit);
    }
    if (msg.empty())
        return msg;
    return fmt::format("periodic cell too small for the cutoffs in use ({} cell, perpendicular widths w = {:.4f} x {:.4f} x "
                       "{:.4f} {}; every cutoff must be below half the smallest width):{}",
        cell.reduced ? "reduced" : "engine", cell.width[0], cell.width[1], cell.width[2], unit, msg);
}

std::string describeCellGeometry(const CellGeometry& cell, const std::string& unit)
{
    if (!cell.active)
        return "no cell";
    const std::vector<double> p = getLatticeParameters(cell.matrix());
    return fmt::format("{} cell{}: a b c = {:.6f} {:.6f} {:.6f} {}, alpha beta gamma = {:.6f} {:.6f} {:.6f} deg, "
                       "widths {:.6f} {:.6f} {:.6f} {}, V = {:.6f} {}^3, M = [{} {} {}; {} {} {}; {} {} {}] (A_red = A_user M, columns)",
        cell.ortho ? "orthorhombic" : "general", cell.reduced ? " (reduced)" : "", p[0], p[1], p[2], unit, p[3], p[4], p[5],
        cell.width[0], cell.width[1], cell.width[2], unit, cell.volume, unit,
        cell.M[0], cell.M[3], cell.M[6], cell.M[1], cell.M[4], cell.M[7], cell.M[2], cell.M[5], cell.M[8]);
}

} // namespace PBCUtils
