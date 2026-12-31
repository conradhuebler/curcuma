/*
 * < gfn1/gfn2, localised orbitals: ESIMD kernel of the block products on an Intel GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026).
 */
#pragma once

#include <sycl/sycl.hpp>

namespace curcuma::xtb::local_sycl {

/// C[t] += f * sum over the terms start[t] .. start[t + 1] - 1 of A B, for the tiles result tiles; all lists in
/// device memory. A m x k, B k x n, C m x n, column-major, C with m rows.
void product(sycl::queue& q, const float* const* a, const float* const* b, float* const* c, const int* start, int tiles,
    int m, int n, int k, int lda, int ldb, float f);

} // namespace curcuma::xtb::local_sycl
