// Host share of the matrix-free Phase-2 EEQ product (see eeq_matvec_host.cpp). Claude Generated (Dec 2026).
#pragma once

/// out[0..N) = contribution of all matrix elements (i, j), (j, i) with row0 <= i < N and j <= i to A v.
void eeqHostTileRowsMatvec(int N, int row0, const double* cx, const double* cy, const double* cz, const double* alpha,
                           const double* gam, double cutoff_sq, const double* v, double* out, int threads,
                           bool single_precision);
