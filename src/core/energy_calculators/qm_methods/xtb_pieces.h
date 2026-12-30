/*
 * < gfn1/gfn2: rough orbitals of large molecules from overlapping pieces >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Divide and conquer (W. Yang, Phys. Rev. Lett. 66 (1991) 1438) as the start of the first SCF step only; the
 * rotation steps that follow remove its error. Large molecules are cut at acyclic single bonds of sp3 carbon. Every piece is diagonalised
 * together with its surroundings (region) and keeps the orbitals that belong to it. The code is in the main program; the GPU plugins call it there, as host_lapack.h. The electron pair of a cut bond belongs to one side, the
 * empty antibonding orbital to the other one, so that the numbers of the orbitals of all pieces add up exactly. See docs/SQM_DISTRIBUTED_2026-12.md.
 */
#pragma once
#include <string>
#include <vector>

namespace curcuma::xtb {

struct Piece {
    std::vector<int> atoms, core;   ///< atoms of the region (ascending), 1 = atom of the piece itself
    std::vector<int> ao;            ///< basis functions of the region
    std::vector<double> wo, wv;     ///< weight of each function in the choice of the occupied and of the empty orbitals
    int nocc = 0, nemp = 0;         ///< orbitals kept
    int region_occ = 0;             ///< occupied orbitals of the region
    bool whole = false;             ///< a complete molecule: all its orbitals
};

/// Pieces of all molecules. n0: valence electrons per atom, bonds: neighbours of each atom. target: functions per piece, molecules up to
/// `whole` functions are not cut. Empty with a reason in why if the pairs do not add up to nocc.
/// Known charges: ammonium and carboxylate. q (start charges per atom, optional) finds the others: an odd number of electrons marks a charged
/// piece, q gives the sign, and the total charge decides what is left; *charged tells
/// that there are formal charges, by the rules or by q.
std::vector<Piece> planPieces(const std::vector<int>& z, const std::vector<double>& n0, const std::vector<int>& ao2at,
                              const std::vector<std::vector<int>>& bonds, int nocc, int target, int whole, std::string& why,
                              const std::vector<double>& q = {}, bool* charged = nullptr);

/// Orbitals of a piece from F and S of its region (m x m, column-major, lower triangle; destroyed): C (m x (nocc + nemp), the occupied ones
/// first) and their energies e. separation: smallest distance between the weights of the last orbital kept and the first one left out.
bool solvePiece(const Piece& p, double* F, double* S, std::vector<double>& C, std::vector<double>& e, double& separation);

}   // namespace curcuma::xtb
