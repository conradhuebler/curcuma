/*
 * < Native GFN1/GFN2, localised orbitals: seam to a GPU for the conjugate-gradient steps >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Plain data only, so that the plugin needs neither Eigen nor the solver
 * (xtb_local_density.cpp, cuda/xtb_gpu_local.cu). The matrices are block sparse; every FP32 array below is
 * one block column k, its tiles one after another in the order of the pattern, each tile column-major with its
 * true size (rows of the row block x columns of block k).
 */
#pragma once

namespace curcuma::xtb {

/// Block column k has the block rows row[first[k]] .. row[first[k + 1] - 1].
struct LocalCgPattern {
    const int* first = nullptr;
    const int* row = nullptr;
};

struct LocalCgInput {
    int nb = 0;                          ///< blocks
    const int* nao = nullptr;            ///< functions per block
    const int* no = nullptr;             ///< occupied orbitals per block
    LocalCgPattern near, wide, ints, meet, oo, guess;
    // block columns, rows x columns of one tile: ints nao x nao, oo no x no, wide and near nao x no, guess nao x nao
    const float* const* F = nullptr;     ///< ints
    const float* const* S = nullptr;     ///< ints
    const float* const* G = nullptr;     ///< oo
    const float* const* SC = nullptr;    ///< wide
    const float* const* R = nullptr;     ///< near, the right-hand side
    const float* const* U = nullptr;     ///< guess, orbitals of the pieces
    const float* const* X0 = nullptr;    ///< near, start of the correction; nullptr: zero
    const double* const* level = nullptr;///< per block: nao energies of U, the no occupied ones first
    const double* const* g = nullptr;    ///< per block: no diagonal elements of G
    double shift = 1.5;
    double accuracy = 0.1;
    double floor = 0.0;                  ///< stop as soon as r.z is below this
    int max_steps = 30;
};

struct LocalCgOutput {
    float* const* X = nullptr;           ///< near, the correction
    int steps = 0;
    double r0 = 0.0, rz = 0.0;
    bool positive = true;                ///< false: a direction with d.A.d <= 0 (no minimum)
};

class LocalCgDevice {
public:
    virtual ~LocalCgDevice() = default;
    /// false: the device could not do it (memory), why says it; the CPU takes over.
    virtual bool solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len) = 0;
};

} // namespace curcuma::xtb
