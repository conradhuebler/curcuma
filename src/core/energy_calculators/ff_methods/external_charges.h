/*
 * < External atomic charges: shared file reader and checks >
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
 * Claude Generated (Nov 2026, docs/EXTERNAL_CHARGES.md): one reader and one check for the
 * charge_source file|method switch of GFN-FF (class GFNFF) and of the UFF/QMDFF force fields
 * (ForceFieldMethod), so that file formats and error texts are the same for both.
 */

#pragma once

#include "src/core/global.h"

#include <string>
#include <vector>

namespace ExternalCharges {

/**
 * @brief Read one or several charge lists from a text or JSON file.
 *
 * Text: one value per non-comment line, or columns "index element q" (the last column is q); '#' starts
 * a comment, a first line whose last token is not a number is a header. JSON: {"charges": [...]},
 * {"charges": [[...], ...]} (one list per structure), optional "charges_phase1" of the same shape, or
 * the curcuma -gfnff.dump_charges file (atoms[].q_phase1 / q_phase2).
 * @param path file name (relative to the working directory)
 * @param q2_lists receives the "charges" lists (Phase 2 for GFN-FF, the only set for UFF/QMDFF)
 * @param q1_lists receives the "charges_phase1" lists (empty when the file has none)
 * @param kind receives a short description of the file contents, for the log
 * @throws std::runtime_error naming the file on any read or format error
 */
void readChargeFile(const std::string& path, std::vector<std::vector<double>>& q2_lists,
                    std::vector<std::vector<double>>& q1_lists, std::string& kind);

/**
 * @brief Check length, finiteness and sum of one charge vector; shift it when rescale is set.
 *
 * @param q charges in e (shifted in place by -diff/N when rescale and |sum - charge| > 1e-4 e)
 * @param natoms expected length
 * @param molecule_charge total charge the sum must equal within 1e-4 e
 * @param rescale charges_rescale: shift instead of throwing
 * @param owner prefix of the messages ("GFN-FF", "UFF", ...)
 * @param label which set ("charges", "charges_method gfn2", ...)
 * @throws std::runtime_error on a wrong length, a non-finite value or a wrong sum (rescale false)
 */
void checkChargeVector(Vector& q, int natoms, int molecule_charge, bool rescale,
                       const std::string& owner, const std::string& label);

} // namespace ExternalCharges
