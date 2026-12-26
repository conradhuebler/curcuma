/*
 * <Selection grammar for held atoms and held bond lengths (MD and optimisation)>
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
 * Claude Generated (Dec 2026). See docs/HOLD_ATOMS_BONDS.md.
 */

#pragma once

#include <string>
#include <utility>
#include <vector>

#include "src/core/molecule.h"

/** Parsing of the `hold_atoms` and `hold_bonds` strings, shared by SimpleMD and OptimizerDriver so both
 *  capabilities read the same text the same way.
 *
 *  hold_atoms (atoms 1-based, as every curcuma selection):
 *    ""  or "none"  nothing held
 *    "heavy"        every atom except H
 *    "hydrogens"    every H atom
 *    otherwise      Molecule::FragString2Indicies grammar: "3", "1:20", "F2" (fragment 2), "-1" (all),
 *                   comma separated, e.g. "1:4,7,F3"
 *  hold_bonds: comma-separated atom pairs "i-j", 1-based, e.g. "1-2,5-9".
 *
 *  Unlike FragString2Indicies, a token that is not part of the grammar or an atom outside the molecule is an
 *  error here: a hold that silently holds nothing is worse than a run that refuses to start. */
namespace HoldSelection {

/** True when the spec selects nothing ("" or "none", any case). */
bool isEmptySpec(const std::string& spec);

/** Resolve a hold_atoms spec to sorted, unique 0-based indices. On a malformed spec @p error is set and the
 *  result is empty. The molecule is taken by value: FragString2Indicies reads the fragment cache, which
 *  GetFragments() fills. */
std::vector<int> resolveAtoms(curcuma::Molecule molecule, const std::string& spec, std::string* error);

/** Parse a hold_bonds spec "i-j,k-l" (1-based) into 0-based pairs with first > second, unique, in input order.
 *  On a malformed spec @p error is set and the result is empty. */
std::vector<std::pair<int, int>> parseBonds(const std::string& spec, int natoms, std::string* error);

} // namespace HoldSelection
