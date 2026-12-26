/*
 * <Ordered neighbour candidates from a cell grid (no periodic cell)>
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
 * Claude Generated (Dec 16, 2026, lgfnff LG1): replacement of the all-pairs scans of GFN-FF
 * (per-step CN, D4 pair list, topology CN) that keeps every list and every summation order of
 * the scan it replaces. Doc: docs/LGFNFF_LG0_LG1_2026-12-16.md.
 */

#pragma once

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>
#if defined(_MSC_VER)
#include <intrin.h>
#endif

/// Index of the lowest set bit of a non-zero word (portable; Claude Generated, Dec 2026)
inline int lgfnffCtz64(uint64_t x)
{
#if defined(_MSC_VER)
    unsigned long idx;
    _BitScanForward64(&idx, x);
    return static_cast<int>(idx);
#else
    return __builtin_ctzll(x);
#endif
}

/**
 * @brief Superset candidate lists in ascending index order from a uniform grid - Claude Generated (Dec 2026)
 *
 * The all-pairs scans of GFN-FF visit, for a row i, the partners j in ascending order and apply an
 * exact distance test. This class returns, for row i, every atom that COULD pass a test with radius
 * r (a superset), sorted ascending; the caller then applies its original test statement to each
 * candidate in that order. The accepted pairs and their order are then those of the all-pairs scan,
 * whatever the grid, which makes the replacement bitwise (class A).
 *
 * Superset guarantee. Cells have edge h >= r_s / sub with r_s = r (1 + 1e-9) + 1e-8 (|x|max + extent + r)
 * (covers the rounding of the binning and of the caller's distance expression). A neighbour cell at
 * integer offset d is scanned unless sum_k max(0, |d_k| - 1)^2 h^2 > r_s^2: two atoms in those cells are at
 * least that far apart along the axes, up to the binning rounding that r_s covers. No periodic cell, no
 * minimum image: the box is the bounding box of the coordinates.
 *
 * Non-finite coordinates (diverging run): build() returns false and the caller keeps its all-pairs scan,
 * whose NaN semantics (a NaN distance passes "not (d >= c)" tests) the grid could not reproduce.
 */
class OrderedPairGrid {
public:
    enum class Side { Lower,   ///< j < i
                      Upper,   ///< j > i
                      All };   ///< j != i

    /**
     * @brief Bin the atoms; false if the grid cannot be used (N == 0, r <= 0, non-finite coordinates)
     * @param coords  N x 3 positions (any unit, same as r)
     * @param r       the largest radius the caller will test
     * @param sub     cells per radius (2: 5x5x5 block before pruning)
     */
    bool build(const Eigen::MatrixXd& coords, double r, int sub = 2)
    {
        m_n = static_cast<int>(coords.rows());
        m_offsets.clear();
        m_cell_start.clear();
        m_atoms_by_cell.clear();
        m_cell_of.clear();
        if (m_n == 0 || !(r > 0.0) || !std::isfinite(r) || coords.cols() < 3)
            return false;
        double lo[3], hi[3], amax = 0.0;
        for (int k = 0; k < 3; ++k) {
            lo[k] = hi[k] = coords(0, k);
        }
        for (int i = 0; i < m_n; ++i)
            for (int k = 0; k < 3; ++k) {
                const double x = coords(i, k);
                if (!std::isfinite(x))
                    return false;
                lo[k] = std::min(lo[k], x);
                hi[k] = std::max(hi[k], x);
                amax = std::max(amax, std::abs(x));
            }
        double ext = 0.0;
        for (int k = 0; k < 3; ++k)
            ext = std::max(ext, hi[k] - lo[k]);
        const double rs = r * (1.0 + 1e-9) + 1e-8 * (amax + ext + r);
        double h = rs / std::max(1, sub);
        double nc[3];
        constexpr double kMaxCells = 4.0e6;   // budget: coarsening only enlarges cells (still a superset)
        for (;;) {
            for (int k = 0; k < 3; ++k)
                nc[k] = std::max(1.0, std::ceil((hi[k] - lo[k]) / h));
            if (nc[0] * nc[1] * nc[2] <= kMaxCells)
                break;
            h *= 2.0;
        }
        for (int k = 0; k < 3; ++k) {
            m_lo[k] = lo[k];
            m_nc[k] = static_cast<int>(nc[k]);
        }
        m_inv_h = 1.0 / h;
        const int64_t ncell = static_cast<int64_t>(m_nc[0]) * m_nc[1] * m_nc[2];
        m_cell_of.resize(m_n);
        m_cell_start.assign(static_cast<size_t>(ncell) + 1, 0);
        for (int i = 0; i < m_n; ++i) {
            int c[3];
            for (int k = 0; k < 3; ++k)
                c[k] = axisCell(coords(i, k), k);
            m_cell_of[i] = { c[0], c[1], c[2] };
            ++m_cell_start[static_cast<size_t>(flat(c[0], c[1], c[2])) + 1];
        }
        for (int64_t c = 0; c < ncell; ++c)
            m_cell_start[c + 1] += m_cell_start[c];
        m_atoms_by_cell.resize(m_n);
        std::vector<int64_t> fill(m_cell_start.begin(), m_cell_start.end() - 1);
        for (int i = 0; i < m_n; ++i) {   // ascending i: every cell holds its atoms in ascending order
            const auto& c = m_cell_of[i];
            m_atoms_by_cell[fill[flat(c[0], c[1], c[2])]++] = i;
        }
        // neighbour-cell offsets that can hold a partner within rs
        const int K = static_cast<int>(std::floor(rs * m_inv_h)) + 1;
        const double rs2_cells = (rs * m_inv_h) * (rs * m_inv_h);
        for (int dz = -K; dz <= K; ++dz)
            for (int dy = -K; dy <= K; ++dy)
                for (int dx = -K; dx <= K; ++dx) {
                    const double gx = std::max(0, std::abs(dx) - 1), gy = std::max(0, std::abs(dy) - 1),
                                 gz = std::max(0, std::abs(dz) - 1);
                    if (gx * gx + gy * gy + gz * gz <= rs2_cells)
                        m_offsets.push_back({ dx, dy, dz });
                }
        return true;
    }

    /**
     * @brief Candidates of row i on the requested side, ascending, a superset of every j within r
     * @param out      cleared and filled (reuse it across rows to avoid allocations)
     * @param scratch  per-thread bit set, sized on first use; returned all zero. Long candidate
     *                 lists (D4 radius) are put in order through it instead of std::sort.
     */
    void candidates(int i, Side side, std::vector<int>& out, std::vector<uint64_t>& scratch) const
    {
        out.clear();
        if (i < 0 || i >= m_n)
            return;
        const auto& ci = m_cell_of[i];
        int lo = m_n, hi = -1;
        for (const auto& o : m_offsets) {
            const int x = ci[0] + o[0], y = ci[1] + o[1], z = ci[2] + o[2];
            if (x < 0 || y < 0 || z < 0 || x >= m_nc[0] || y >= m_nc[1] || z >= m_nc[2])
                continue;
            const int64_t f = flat(x, y, z);
            const int* a = m_atoms_by_cell.data() + m_cell_start[f];
            const int* e = m_atoms_by_cell.data() + m_cell_start[f + 1];
            if (side == Side::Lower) {
                e = std::lower_bound(a, e, i);
            } else if (side == Side::Upper) {
                a = std::upper_bound(a, e, i);
            }
            if (a == e)
                continue;
            lo = std::min(lo, *a);
            hi = std::max(hi, *(e - 1));
            for (; a != e; ++a)
                if (*a != i)
                    out.push_back(*a);
        }
        if (out.size() < 2)
            return;
        // Short lists: sort. Long lists: set bits in [lo, hi] and read them back in order (each
        // atom is in exactly one cell, so there are no duplicates); cost ~ size + (hi - lo)/64.
        const size_t span_words = static_cast<size_t>(hi >> 6) - static_cast<size_t>(lo >> 6) + 1;
        if (out.size() < 256 || span_words > 4 * out.size()) {
            std::sort(out.begin(), out.end());
            return;
        }
        if (scratch.size() < static_cast<size_t>((m_n + 63) >> 6))
            scratch.assign(static_cast<size_t>((m_n + 63) >> 6), 0);
        for (int j : out)
            scratch[static_cast<size_t>(j) >> 6] |= (uint64_t(1) << (j & 63));
        out.clear();
        for (size_t w = static_cast<size_t>(lo >> 6); w <= static_cast<size_t>(hi >> 6); ++w) {
            uint64_t bits = scratch[w];
            scratch[w] = 0;
            while (bits) {
                out.push_back(static_cast<int>((w << 6) + static_cast<size_t>(lgfnffCtz64(bits))));
                bits &= bits - 1;
            }
        }
    }

    int natoms() const { return m_n; }

private:
    int m_n = 0;
    double m_lo[3] = { 0, 0, 0 };
    int m_nc[3] = { 1, 1, 1 };
    double m_inv_h = 0.0;
    std::vector<std::array<int, 3>> m_offsets;
    std::vector<int64_t> m_cell_start;
    std::vector<int> m_atoms_by_cell;
    std::vector<std::array<int, 3>> m_cell_of;

    int64_t flat(int x, int y, int z) const
    {
        return static_cast<int64_t>(x) + static_cast<int64_t>(m_nc[0]) * (y + static_cast<int64_t>(m_nc[1]) * z);
    }
    int axisCell(double x, int k) const
    {
        const double t = (x - m_lo[k]) * m_inv_h;
        if (!(t >= 0.0))
            return 0;
        const double f = std::floor(t);
        if (f >= static_cast<double>(m_nc[k] - 1))
            return m_nc[k] - 1;
        return static_cast<int>(f);
    }
};

/// Claude Generated (Dec 2026, LG1): break-even atom counts of the grid paths without a cell, measured with
/// 8 threads on one Ryzen 9 9950X3D (n = 1 per size, docs/LGFNFF_LG0_LG1_2026-12-16.md). Below them the former
/// all-pairs loops run unchanged; both paths give the same bits, so the values only decide the speed.
constexpr int kLgfnffGridMinAtomsCN = 3000;       ///< per-step CN: grid == scan at 2910 atoms, 13 % faster at 12690
constexpr int kLgfnffGridMinAtomsD4 = 20000;      ///< D4 pair list (60 Bohr): equal at 12690, faster from 25380
constexpr int kLgfnffGridMinAtomsTopoCN = 1000;   ///< 40-Bohr topology/angle CN: 15x faster at 12690

inline int& lgfnffGridMinAtomsOverride()
{
    static int v = -1;   ///< test hook: >= 0 replaces the default/env value (unit test lgfnff_cell_lists)
    return v;
}
/// Threshold of one grid path: test hook, else -gfnff.dev_lgfnff_grid_min_atoms (gate: 0 forces the grid, a huge value
/// the all-pairs path, for every site), else the site default.
inline int lgfnffGridMinAtoms(int site_default)
{
    if (lgfnffGridMinAtomsOverride() >= 0)
        return lgfnffGridMinAtomsOverride();
    static const int env = [] {
        const char* e = curcuma::gfnff::devopt("dev_lgfnff_grid_min_atoms");
        return e ? std::atoi(e) : -1;
    }();
    return env >= 0 ? env : site_default;
}
