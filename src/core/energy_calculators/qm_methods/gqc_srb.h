/*
 * <GQC-Rxn-3c: pairwise short-range basis (1-SRB) correction>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026). AI-generated, machine-tested against the reference implementation only.
 *
 *   E_SRB = - s_srb * sum_{A<B} (Q_A Q_B) * exp( -eta * (R_AB / R0_AB)^gamma ),   R0_AB = r_A + r_B
 *
 * Q_A = number of valence electrons (group number, 1..8 main group, 3..12 d block, 3 for lanthanides), r_A the
 * single-bond covalent radius of Pyykkoe and Atsumi (Chem. Eur. J. 15, 186 (2009), DOI 10.1002/chem.200800987),
 * s_srb = 5171/523000, eta = 9/2, gamma = 3/2: frozen v1.3 specification of GQC-Rxn-3c (Shen, Zhu, Zeng, preprint
 * 2026), transcribed from `srb_energy_and_forces` of the reference repository https://github.com/jinzhezenggroup/gqc-rxn-3c
 * (MIT licence, Copyright (c) the authors). Same name and a similar pairwise exponential form as the SRB term of HF-3c
 * (Sure and Grimme, J. Comput. Chem. 34, 1672 (2013)); that the GQC term is derived from it is NOT checked against
 * the preprint; the parameters are the GQC fit.
 * Energy in Eh, gradient dE/dR in Eh/Bohr, positions in Bohr.
 *
 * This program is free software under GPL-3.0
 */

#pragma once

#include "src/core/global.h"

namespace gqc {

/// Valence electron count Q_Z of the SRB term (Z = 1..86). Throws std::invalid_argument outside.
double srbValenceCount(int z);

/// E_SRB (Eh) and, if grad != nullptr, dE_SRB/dR (natoms x 3, Eh/Bohr). Claude Generated (Dec 2026).
double srbEnergyGradient(const std::vector<int>& atomic_numbers, const Matrix& positions_bohr, Matrix* grad);

}  // namespace gqc
