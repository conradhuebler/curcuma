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

#include <cstdint>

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
    // The right-hand side: with C the device makes it (FP32) from C and Inv, and G, R and g are not read; without C it is given.
    const float* const* C = nullptr;     ///< near, the orbitals
    const float* const* Inv = nullptr;   ///< oo, (C^T S C)^-1
    const float* const* G = nullptr;     ///< oo, C^T F C
    const float* const* R = nullptr;     ///< near, the right-hand side
    const double* const* g = nullptr;    ///< per block: no diagonal elements of G
    const float* const* SC = nullptr;    ///< wide
    const float* const* U = nullptr;     ///< guess, orbitals of the pieces
    const float* const* X0 = nullptr;    ///< near, start of the correction; nullptr: zero
    const double* const* level = nullptr;///< per block: nao energies of U, the no occupied ones first
    /// Same id as in the call before: S, or U, is still on the device and is not read. 0: always read.
    std::uint64_t S_id = 0, U_id = 0;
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
    /// The right-hand side R = S C Inv G Inv - F C Inv (G = C^T F C) on the rows of the orbitals, if not given, then the steps.
    /// false: the device could not do it (memory), why says it; the CPU takes over.
    virtual bool solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len) = 0;
};

} // namespace curcuma::xtb
