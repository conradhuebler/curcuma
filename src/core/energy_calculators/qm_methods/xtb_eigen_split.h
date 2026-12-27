/*
 * <Native GFN1/GFN2: eigensolve of an SCF iteration in parts, occupied orbitals only, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). State of XTB::splitEigensolve(), see xtb_eigen_split.cpp.
 */
#pragma once

#include "avx512_product.h"

#include <Eigen/Dense>
#include <array>
#include <vector>

namespace curcuma::xtb {

struct EigenSplit {
    template <class T> using Mat = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
    template <class T> struct Part {
        std::vector<unsigned char> tiles;   // tiles of the density with a pair of near atoms, empty: not made
        double tiles_part = 1.0;            // their part of all tiles
        avx512::Packed<T> inv, inv_t;   // L^-1 and L^-T, S = L L^T
        avx512::Packed<T> left;         // workspace of the density
        bool ready = false;
        Mat<T> A, Z, C;                 // Householder vectors; workspace n x n; the occupied orbitals
        Mat<T> Y, W, HW;                // workspace, kept: new pages in every iteration cost time
        std::vector<T> tau, d, e;       // tridiagonal matrix
        std::vector<std::array<avx512::Packed<T>, 3>> blocks;   // applyQ: V^T, H, V of every block of Householder vectors
    };
    Part<double> d;
    Part<float> f;
    /// FP64 iterations without an eigensolve (refineStep): the occupied orbitals are d.C, the rest here.
    struct Refine {
        bool usable = false;            // f holds a solution of this geometry
        bool ready = false;             // Cv and ev are made, d.C and e are current
        bool last = false;              // the density belongs to d.C, G is not diagonal
        bool turn = false;              // Cv is not turned by theta yet
        bool energies = false;          // XTB::m_wfn.eps are eigenvalues
        double rest = 0.0;              // bound of the error of C^T S C = 1 left by the steps so far
        int m = 0;                      // occupied orbitals
        int core = 0;                   // fractional occupations: the first core columns of d.C hold two electrons, the other m - core are
                                        // the active ones, ascending eigenvectors; 0: all m hold two electrons
        bool active() const { return core > 0; }
        Mat<float> Cv, Cf, R, T, theta, D, K;   // virtual orbitals; d.C; F C - S C e; Cv^T R; angles; workspace
        std::vector<double> e, ev;      // orbital energies, occupied and virtual
        std::vector<float> levels;      // all of the FP32 eigensolve, for refineSplitLevels()
        Eigen::VectorXd occ;            // occupations of the active division
        Mat<float> Tc;                  // angles between the doubly occupied (rows) and the active orbitals
        avx512::Packed<float> a, b;
        Mat<float> Gv, Go;              // off-diagonal parts of C^T F C, virtual and occupied, after refineCarry(); else empty
        avx512::Packed<float> gv;       // Gv
    } r;
    Eigen::MatrixXd inv;                // L^-1
    int ncol = 0;                       // columns of C that are orbitals
    bool pending = false;               // m_wfn.C is not formed yet (from A, tau and the tridiagonal matrix)
    bool valid = false;                 // C belongs to the current density
    bool eigen_only = false;            // no density (refineEigenvectors)
    bool energies_only = false;         // no orbitals either
    bool pending_f = false;             // the last step was FP32
    void newOverlap() { *this = EigenSplit(); }
};

} // namespace curcuma::xtb
