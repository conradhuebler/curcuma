/*
 * Unit test: CellGeometry of skewed periodic cells
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 0). Checks:
 *  (a') minimumImageExact() at any distance against the same brute force (lengths), plus the count of vectors where the
 *       plain fractional rounding is not the shortest image.
 *  (a) minimum image of 10^4 random cells (skewed by random unimodular matrices) and pairs against a brute-force
 *      search over 5^3 images of the unskewed basis, for every pair whose minimum image is below w_min/2;
 *  (b) reduction: det M = +-1, A_red = A_user M, w_min not smaller than that of the user basis, idempotent;
 *  (c) rectangular boxes written as (a, b + a, c) and other shears reduce to the exact diagonal box;
 *  (d) a rectangular input gives makeOrthoCell() bit for bit and the orthorhombic minimum image bit for bit;
 *  (e) rescaleCellGeometry keeps M; worst w_min / shortest vector over the random reduced cells, hexagonal and
 *      fcc primitive (printed, the plan's 0.866 / 0.816 were not verified before).
 * No molecule geometry is needed (pure lattice arithmetic), so the structure registry is not used.
 */

#include "src/tools/cell_geometry.h"

#include <cmath>
#include <cstdio>
#include <random>
#include <string>

using PBCUtils::CellGeometry;

namespace {

int g_fail = 0;
void check(bool ok, const std::string& what)
{
    if (!ok) {
        ++g_fail;
        std::printf("FAIL %s\n", what.c_str());
    }
}

Eigen::Matrix3d randomNiceCell(std::mt19937_64& rng)
{
    std::uniform_real_distribution<double> L(9.0, 25.0), ang(62.0, 118.0);
    for (;;) {
        const Eigen::Matrix3d A = PBCUtils::buildLatticeVectors(L(rng), L(rng), L(rng), ang(rng), ang(rng), ang(rng));
        if (A.allFinite() && A(2, 2) > 0.3 * A.col(2).norm())  // reject nearly flat cells
            return A;
    }
}

// Random unimodular matrix: product of elementary shears with entries -2..2.
Eigen::Matrix3i randomUnimodular(std::mt19937_64& rng, int nshear)
{
    std::uniform_int_distribution<int> ax(0, 2), f(-2, 2);
    Eigen::Matrix3i U = Eigen::Matrix3i::Identity();
    for (int k = 0; k < nshear; ++k) {
        const int i = ax(rng);
        int j = ax(rng);
        if (j == i)
            j = (i + 1) % 3;
        Eigen::Matrix3i E = Eigen::Matrix3i::Identity();
        E(i, j) = f(rng);
        U = U * E;
    }
    return U;
}

double minWidthOf(const Eigen::Matrix3d& A)
{
    const Eigen::Matrix3d inv = A.inverse();
    return 1.0 / std::max(inv.row(0).norm(), std::max(inv.row(1).norm(), inv.row(2).norm()));
}

// Brute force: wrap in the nice basis, then 5^3 images.
Eigen::Vector3d bruteMin(const Eigen::Matrix3d& N, const Eigen::Vector3d& d)
{
    Eigen::Vector3d s = N.inverse() * d;
    for (int a = 0; a < 3; ++a)
        s(a) -= std::rint(s(a));
    const Eigen::Vector3d d0 = N * s;
    Eigen::Vector3d best = d0;
    for (int i = -2; i <= 2; ++i)
        for (int j = -2; j <= 2; ++j)
            for (int k = -2; k <= 2; ++k) {
                const Eigen::Vector3d c = d0 + N * Eigen::Vector3d(i, j, k);
                if (c.squaredNorm() < best.squaredNorm())
                    best = c;
            }
    return best;
}

} // namespace

int main()
{
    std::mt19937_64 rng(20261222);
    std::string err;

    // ---------------- (a) + (b) random skewed cells ----------------
    int n_inrange = 0, n_cells_reduced = 0;
    double worst_dev = 0.0, worst_ratio = 1e300, worst_lattice = 0.0;
    int bad_width = 0, bad_det = 0, bad_idem = 0;
    int n_exact = 0, n_round_not_shortest = 0;  // minimumImageExact() at any distance
    double worst_exact = 0.0;
    for (int c = 0; c < 10000; ++c) {
        const Eigen::Matrix3d N = randomNiceCell(rng);
        const Eigen::Matrix3i U = randomUnimodular(rng, 1 + c % 6);
        const Eigen::Matrix3d Au = N * U.cast<double>();
        const CellGeometry g = PBCUtils::makeCellGeometry(Au, err);
        if (!g.active) {
            check(false, "random cell " + std::to_string(c) + ": " + err);
            continue;
        }
        n_cells_reduced += g.reduced;
        const Eigen::Matrix3i M = g.reductionMatrix();
        if (std::abs(M.cast<double>().determinant()) != 1.0)
            ++bad_det;
        const Eigen::Matrix3d Ar = g.matrix();
        if (!g.ortho && (Ar - Au * M.cast<double>()).cwiseAbs().maxCoeff() != 0.0)
            ++bad_det;
        if (g.minWidth() < minWidthOf(Au) * (1.0 - 1e-12))
            ++bad_width;
        const CellGeometry g2 = PBCUtils::makeCellGeometry(Ar, err);
        if (!(g2.matrix() == Ar) || g2.reduced)
            ++bad_idem;
        const double shortest = std::min(g.len[0], std::min(g.len[1], g.len[2]));
        worst_ratio = std::min(worst_ratio, g.minWidth() / shortest);

        const double wh = 0.5 * g.minWidth();
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        for (int p = 0; p < 4; ++p) {
            Eigen::Vector3d d;
            if (p < 2) {
                d = Au * Eigen::Vector3d(3 * u(rng), 3 * u(rng), 3 * u(rng));      // anywhere
            } else {
                Eigen::Vector3d v(u(rng), u(rng), u(rng));                           // short vector plus a lattice shift
                v *= 0.999 * wh * std::abs(u(rng)) / v.norm();
                std::uniform_int_distribution<int> sh(-3, 3);
                d = v + Au * Eigen::Vector3d(sh(rng), sh(rng), sh(rng));
            }
            double dx = d(0), dy = d(1), dz = d(2);
            PBCUtils::minimumImage(g, dx, dy, dz);
            const Eigen::Vector3d m(dx, dy, dz);
            // m - d must be a lattice vector
            const Eigen::Vector3d n = Au.inverse() * (m - d);
            for (int a = 0; a < 3; ++a)
                worst_lattice = std::max(worst_lattice, std::abs(n(a) - std::rint(n(a))));
            const Eigen::Vector3d b = bruteMin(N, d);
            if (b.norm() < wh * (1.0 - 1e-9)) {
                ++n_inrange;
                worst_dev = std::max(worst_dev, (m - b).norm());
            }
            if (m.norm() < wh * (1.0 - 1e-9) && m.norm() > b.norm() + 1e-9)
                check(false, "minimum image longer than brute force below w_min/2");
            // exact minimum image at any distance: same length as the brute force (ties may pick another image)
            double ex = d(0), ey = d(1), ez = d(2);
            PBCUtils::minimumImageExact(g, ex, ey, ez);
            const Eigen::Vector3d e(ex, ey, ez);
            const Eigen::Vector3d ne = Au.inverse() * (e - d);
            for (int a = 0; a < 3; ++a)
                worst_lattice = std::max(worst_lattice, std::abs(ne(a) - std::rint(ne(a))));
            ++n_exact;
            worst_exact = std::max(worst_exact, std::abs(e.norm() - b.norm()));
            if (m.norm() > b.norm() + 1e-9)
                ++n_round_not_shortest;
        }
    }
    std::printf("(a') minimumImageExact on %d vectors at any distance: max ||exact| - |brute force|| = %.3e (limit 1e-9); "
                "fractional rounding was not the shortest image in %d of them\n", n_exact, worst_exact, n_round_not_shortest);
    check(worst_exact < 1e-9, "exact minimum image = brute force at any distance");
    check(n_round_not_shortest > 0, "exact-image check not vacuous (rounding alone fails somewhere)");
    std::printf("(a) %d pairs below w_min/2: max |mic - brute force| = %.3e (limit 1e-9); lattice-vector residual %.3e\n",
        n_inrange, worst_dev, worst_lattice);
    check(n_inrange > 15000, "enough in-range pairs");
    check(worst_dev < 1e-9, "minimum image = brute force");
    check(worst_lattice < 1e-8, "minimum image differs from d by a lattice vector");
    std::printf("(b) %d of 10000 cells reduced; det/product failures %d, w_min smaller %d, not idempotent %d\n",
        n_cells_reduced, bad_det, bad_width, bad_idem);
    check(bad_det == 0, "det M = +-1 and A_red = A_user M");
    check(bad_width == 0, "reduced w_min not smaller than user w_min");
    check(bad_idem == 0, "reduction idempotent");
    std::printf("(e) worst w_min / shortest reduced vector over the random cells: %.4f\n", worst_ratio);

    // ---------------- (c) sheared rectangular boxes ----------------
    const Eigen::Matrix3d box = Eigen::Vector3d(30.5, 33.25, 37.125).asDiagonal();
    const int shears[][9] = {
        { 1, 0, 0, 1, 1, 0, 0, 0, 1 },     // (a, b + a, c)  (column-major: column 1 = a + b)
        { 1, 0, 0, 0, 1, 0, 1, 1, 1 },     // (a, b, c + a + b)
        { 1, 2, 0, 0, 1, 0, 0, -1, 1 },    // (a + 2b, b, c - b)
        { 1, 0, 0, -3, 1, 0, 2, 1, 1 },    // (a, b - 3a, c + 2a + b)
    };
    for (const auto& sh : shears) {
        const Eigen::Matrix3i U = Eigen::Map<const Eigen::Matrix3i>(sh);
        const Eigen::Matrix3d Au = box * U.cast<double>();
        const CellGeometry g = PBCUtils::makeCellGeometry(Au, err);
        const bool ok = g.active && g.ortho && g.matrix() == box && g.oc.L[0] == box(0, 0) && g.oc.L[1] == box(1, 1)
            && g.oc.L[2] == box(2, 2);
        std::printf("(c) shear [%d %d %d; %d %d %d; %d %d %d] -> %s\n", sh[0], sh[3], sh[6], sh[1], sh[4], sh[7], sh[2], sh[5], sh[8],
            ok ? "exact diagonal box, orthorhombic path" : PBCUtils::describeCellGeometry(g, "Bohr").c_str());
        check(ok, "sheared box reduces to the exact box");
    }

    // ---------------- (d) orthorhombic input = makeOrthoCell ----------------
    {
        const CellGeometry g = PBCUtils::makeCellGeometry(box, err);
        const PBCUtils::OrthoCell oc = PBCUtils::makeOrthoCell(box, err);
        bool same = g.active && g.ortho && !g.reduced;
        for (int a = 0; a < 3; ++a)
            same = same && g.oc.L[a] == oc.L[a] && g.oc.inv_L[a] == oc.inv_L[a] && g.width[a] == oc.L[a];
        same = same && g.volume == oc.L[0] * oc.L[1] * oc.L[2] && g.minWidth() == oc.minLength();
        std::uniform_real_distribution<double> u(-80.0, 80.0);
        int diff = 0;
        for (int p = 0; p < 100000; ++p) {
            double x = u(rng), y = u(rng), z = u(rng);
            double x2 = x, y2 = y, z2 = z;
            PBCUtils::minimumImage(g, x, y, z);
            PBCUtils::applyMinimumImageOrtho(oc, x2, y2, z2);
            diff += !(x == x2 && y == y2 && z == z2);
        }
        std::printf("(d) rectangular input: OrthoCell fields equal %d, minimum image differs in %d of 100000 vectors\n", same ? 1 : 0, diff);
        check(same && diff == 0, "orthorhombic path = makeOrthoCell bit for bit");

        // the general path on the same box (dev_cell_general): equal to rounding
        PBCUtils::CellGeometryOptions o;
        o.force_general = true;
        const CellGeometry gg = PBCUtils::makeCellGeometry(box, err, o);
        double dev = 0.0;
        for (int p = 0; p < 10000; ++p) {
            double x = u(rng), y = u(rng), z = u(rng);
            double x2 = x, y2 = y, z2 = z;
            PBCUtils::minimumImage(gg, x, y, z);
            PBCUtils::applyMinimumImageOrtho(oc, x2, y2, z2);
            dev = std::max(dev, std::max(std::abs(x - x2), std::max(std::abs(y - y2), std::abs(z - z2))));
        }
        std::printf("(d) forced general path on the box: ortho flag %d, max |dmic| = %.3e (limit 1e-12)\n", gg.ortho ? 1 : 0, dev);
        check(!gg.ortho && dev < 1e-12, "forced general path equals the orthorhombic path to rounding");
    }

    // ---------------- (e) rescale and named lattices ----------------
    {
        const Eigen::Matrix3d Au = box * Eigen::Map<const Eigen::Matrix3i>(shears[0]).cast<double>()
            + Eigen::Matrix3d::Zero();
        Eigen::Matrix3d skew = PBCUtils::buildLatticeVectors(20, 22, 24, 75, 80, 70);
        skew = skew * Eigen::Map<const Eigen::Matrix3i>(shears[3]).cast<double>();
        const CellGeometry g = PBCUtils::makeCellGeometry(skew, err);
        const CellGeometry h = PBCUtils::rescaleCellGeometry(g, 1.01 * skew, err);
        const bool okm = h.active && h.reductionMatrix() == g.reductionMatrix() && !h.ortho
            && (h.matrix() - 1.01 * skew * g.reductionMatrix().cast<double>()).cwiseAbs().maxCoeff() == 0.0;
        std::printf("(e) rescale by 1.01 keeps M: %d (%s)\n", okm ? 1 : 0, PBCUtils::describeCellGeometry(g, "A").c_str());
        check(okm, "rescale keeps M");
        const CellGeometry hb = PBCUtils::rescaleCellGeometry(PBCUtils::makeCellGeometry(Au, err), 1.01 * Au, err);
        check(hb.ortho && hb.matrix() == 1.01 * box, "rescale of a reduced box stays the exact scaled box");
        const CellGeometry hex = PBCUtils::makeCellGeometry(PBCUtils::buildLatticeVectors(10, 10, 30, 90, 90, 120), err);
        const CellGeometry fcc = PBCUtils::makeCellGeometry(PBCUtils::buildLatticeVectors(10, 10, 10, 60, 60, 60), err);
        const double rh = hex.minWidth() / std::min(hex.len[0], std::min(hex.len[1], hex.len[2]));
        const double rf = fcc.minWidth() / std::min(fcc.len[0], std::min(fcc.len[1], fcc.len[2]));
        std::printf("(e) w_min / shortest vector: hexagonal (10, 10, 30, 90, 90, 120) %.6f, fcc primitive %.6f\n", rh, rf);
        check(std::abs(rh - std::sqrt(3.0) / 2.0) < 1e-12, "hexagonal ratio sqrt(3)/2");
        check(std::abs(rf - std::sqrt(2.0 / 3.0)) < 1e-12, "fcc primitive ratio sqrt(2/3)");
        // cutoff message on a skew cell
        const std::string msg = PBCUtils::checkCutoffsAgainstCell(fcc, { { "probe", 0.6 * fcc.minWidth() } }, "A");
        check(msg.find("w_min/2") != std::string::npos, "cutoff message names w_min/2");
        check(PBCUtils::checkCutoffsAgainstCell(fcc, { { "probe", 0.49 * fcc.minWidth() } }, "A").empty(), "cutoff below w_min/2 accepted");
    }

    if (g_fail) {
        std::printf("%d CHECKS FAILED\n", g_fail);
        return 1;
    }
    std::printf("ALL CELL GEOMETRY CHECKS PASSED\n");
    return 0;
}
