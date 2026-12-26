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
    Eigen::MatrixXd inv;                // L^-1
    int ncol = 0;                       // columns of C that are orbitals
    bool pending = false;               // m_wfn.C is not formed yet (from A, tau and the tridiagonal matrix)
    bool valid = false;                 // C belongs to the current density
    bool pending_f = false;             // the last step was FP32
    void newOverlap() { *this = EigenSplit(); }
};

} // namespace curcuma::xtb
