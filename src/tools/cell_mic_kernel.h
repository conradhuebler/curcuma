/*
 * <Minimum image in a general (triclinic) periodic cell, host and device>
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
 * Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 0): the one statement sequence of the
 * fractional-rounding minimum image, shared by the host (PBCUtils::minimumImageGeneral) and, from stage 4 on,
 * by device code. No Eigen, no std:: containers: plain arrays so nvcc/hipcc can compile it.
 */

#pragma once

#include <cmath>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define CURCUMA_CELL_HD __host__ __device__ __forceinline__
#else
#define CURCUMA_CELL_HD inline
#endif

namespace PBCUtils {

/*! \brief Fractional-rounding minimum image of d in a general cell - Claude Generated (Dec 2026)
 * \param A    lattice matrix, column-major (A[3*col+row]); the columns are the lattice vectors (r = A s)
 * \param Ainv its inverse, column-major; its rows are the reciprocal vectors without 2 pi
 *
 * s = Ainv d, s <- s - rint(s), d <- A s; the statement order of applyMIC() in cuda/gfnff_kernels.cu.
 * Exact minimum image whenever the minimum image is shorter than half the smallest perpendicular width
 * w_min = min_a 1/|b_a| (b_a = row a of Ainv): such a vector has |s_a| = |b_a . d| < 1/2 for every a, so it lies
 * inside the parallelepiped |s_a| < 1/2 that the rounding maps every image into, and that parallelepiped holds
 * exactly one image. A pair whose minimum image is longer than w_min/2 gets some image that is not shorter than
 * w_min/2, so a cutoff below w_min/2 never sees a wrong image.
 */
CURCUMA_CELL_HD void minimumImageKernel(const double* A, const double* Ainv, double& dx, double& dy, double& dz)
{
    double fx = Ainv[0] * dx + Ainv[3] * dy + Ainv[6] * dz;
    double fy = Ainv[1] * dx + Ainv[4] * dy + Ainv[7] * dz;
    double fz = Ainv[2] * dx + Ainv[5] * dy + Ainv[8] * dz;
    fx -= rint(fx);
    fy -= rint(fy);
    fz -= rint(fz);
    dx = A[0] * fx + A[3] * fy + A[6] * fz;
    dy = A[1] * fx + A[4] * fy + A[7] * fz;
    dz = A[2] * fx + A[5] * fy + A[8] * fz;
}

} // namespace PBCUtils
