/*
 * < gfn1/gfn2 orbitals split by rows over several Intel GPUs >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Closed-shell SCF steps without a dense n x n matrix: Fock matrix, overlap and density live on the stored pairs of the
 * screened pattern (on the first card), the orbitals C are n x n but every card holds only its rows. See docs/SQM_DISTRIBUTED_2026-12.md.
 *
 * One step rotates occupied (o) against empty (v) orbitals:
 *     G_ov = C_v^T F C_o,   theta = G_ov / (g_i - g_a)  (or the coupled equations),   C_o += C_v theta,  C_v -= C_o theta^T,  C_o S-orthonormal.
 */
#pragma once
#include "syclrt.h"
#include <memory>
#include <string>
#include <vector>

namespace curcuma::xtb::gpu {

/// Pair pattern in the caller's order and the spatial order of the functions. Pointers are read in setPattern() only.
struct SplitPattern {
    struct Span { int row, first, count; };   ///< block of BLOCK rows (spatial), columns first .. first + count - 1
    int n = 0, nnz = 0;
    const int *pos = nullptr;                 ///< spatial position of each function
    const int *row = nullptr, *col = nullptr; ///< stored entries, both triangles (host)
    const int *perm = nullptr;                ///< transposed entry (first card)
    const int *colptr = nullptr;              ///< entries sorted by column (first card)
    std::vector<Span> spans;
};

/// Orbitals of one molecule: functions, m x m coefficients (column-major), column of each orbital in C.
struct SplitMolecule { std::vector<int> ao, place; std::vector<double> c; };

class XtbSplitOrbitals {
public:
    static constexpr int BLOCK = 512;
    /// One stream per card; F, S, P, W are read and written on the first one. Two streams on one card are allowed (tests).
    explicit XtbSplitOrbitals(const std::vector<cudaStream_t>& cards);
    ~XtbSplitOrbitals();

    bool setPattern(const SplitPattern& p, int nocc);        ///< keeps the orbitals if n and nocc are the same
    void setOverlap(const double* S);                        ///< device pointer, must stay valid during the SCF
    bool setOrbitals(const std::vector<SplitMolecule>& m);   ///< start from single molecules
    bool haveOrbitals() const;
    void dropOrbitals();

    enum Result { Failed = -1, Rejected = 0, Done = 1 };
    /// First step of a geometry: orthonormalises all orbitals, coupled angles; diagonalise: F among the empty orbitals once.
    Result firstStep(const double* F, bool diagonalise, double kT);
    Result stepFP32(const double* F, double last_dq, double kT);
    /// Occupied orbitals to nearly FP64; keeps F C_o for weightedDensity(). exact: every product with F, S and
    /// C_o in FP64, for tight SCF thresholds; without it rounding keeps max|dq| above about 1e-7.
    Result stepFP64(const double* F, double kT, bool exact);
    bool density(double* P, bool fp32, bool exact);          ///< P = 2 C_o C_o^T on the stored entries; exact: FP64 products
    /// W = 2 C_o G_oo C_o^T, P: the density. F: whole = false, change since stepFP64 (nullptr = none); whole = true, the Fock matrix.
    bool weightedDensity(const double* F, bool whole, const double* P, double* W, bool exact);
    bool haveFockTimesC() const;                             ///< F C_o of the last stepFP64 is there

    const std::vector<double>& quotients() const;            ///< orbital energies: quotients, HOMO and LUMO are eigenvalues
    float maxAngle() const;
    const std::string& error() const;
    size_t bytes(int card) const;                            ///< largest device memory so far
private:
    struct Impl;
    std::unique_ptr<Impl> m;
};

}   // namespace curcuma::xtb::gpu
