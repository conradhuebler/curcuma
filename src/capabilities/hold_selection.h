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

#include <algorithm>
#include <cctype>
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

inline std::string trimmed(const std::string& s)
{
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a])))
        ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1])))
        --b;
    return s.substr(a, b - a);
}

inline bool isInteger(const std::string& s)
{
    if (s.empty())
        return false;
    std::size_t start = (s[0] == '-' || s[0] == '+') ? 1 : 0;
    if (start == s.size() || s.size() - start > 9) // > 9 digits would overflow std::stoi
        return false;
    for (std::size_t k = start; k < s.size(); ++k)
        if (!std::isdigit(static_cast<unsigned char>(s[k])))
            return false;
    return true;
}

inline std::vector<std::string> splitComma(const std::string& s)
{
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (c == ',') {
            out.push_back(trimmed(cur));
            cur.clear();
        } else
            cur += c;
    }
    out.push_back(trimmed(cur));
    return out;
}

/** True when the spec selects nothing ("" or "none", any case). */
inline bool isEmptySpec(const std::string& spec)
{
    std::string t = trimmed(spec);
    std::transform(t.begin(), t.end(), t.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return t.empty() || t == "none";
}

/** Resolve a hold_atoms spec to sorted, unique 0-based indices. On a malformed spec @p error is set and the
 *  result is empty. The molecule is taken by value: FragString2Indicies reads the fragment cache, which
 *  GetFragments() fills. */
inline std::vector<int> resolveAtoms(curcuma::Molecule molecule, const std::string& spec, std::string* error)
{
    std::vector<int> out;
    if (error)
        error->clear();
    if (isEmptySpec(spec))
        return out;
    const int n = molecule.AtomCount();
    std::string t = trimmed(spec);
    std::string lower = t;
    std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (lower == "heavy" || lower == "hydrogens") {
        const bool want_h = lower == "hydrogens";
        for (int i = 0; i < n; ++i)
            if ((molecule.Atom(i).first == 1) == want_h)
                out.push_back(i);
        return out;
    }
    if (t == "-1") {
        for (int i = 0; i < n; ++i)
            out.push_back(i);
        return out;
    }
    // Validate every token before handing the string to FragString2Indicies, which skips what it does not know.
    for (const std::string& tok : splitComma(t)) {
        bool ok = false;
        if (isInteger(tok)) {
            const int a = std::stoi(tok);
            ok = a >= 1 && a <= n;
        } else if (tok.size() > 1 && (tok[0] == 'F' || tok[0] == 'f') && isInteger(tok.substr(1))) {
            molecule.GetFragments();
            const int f = std::stoi(tok.substr(1));
            ok = f >= 1 && f <= static_cast<int>(molecule.GetFragments().size());
        } else {
            const std::size_t colon = tok.find(':');
            if (colon != std::string::npos) {
                const std::string a = trimmed(tok.substr(0, colon)), b = trimmed(tok.substr(colon + 1));
                ok = isInteger(a) && isInteger(b) && std::stoi(a) >= 1 && std::stoi(b) >= 1
                    && std::stoi(a) <= n && std::stoi(b) <= n;
            }
        }
        if (!ok) {
            if (error)
                *error = "hold_atoms: '" + tok + "' is not an atom (1.." + std::to_string(n)
                    + "), a range 'a:b', a fragment 'F<k>', 'heavy', 'hydrogens' or 'none'";
            return {};
        }
    }
    std::string canonical = t;
    for (char& c : canonical)
        if (c == 'f')
            c = 'F';
    molecule.GetFragments();
    out = molecule.FragString2Indicies(canonical);
    out.erase(std::remove_if(out.begin(), out.end(), [n](int a) { return a < 0 || a >= n; }), out.end());
    return out;
}

/** Parse a hold_bonds spec "i-j,k-l" (1-based) into 0-based pairs with first > second, unique, in input order.
 *  On a malformed spec @p error is set and the result is empty. */
inline std::vector<std::pair<int, int>> parseBonds(const std::string& spec, int natoms, std::string* error)
{
    std::vector<std::pair<int, int>> out;
    if (error)
        error->clear();
    if (isEmptySpec(spec))
        return out;
    for (const std::string& tok : splitComma(spec)) {
        const std::size_t dash = tok.find('-', 1);
        bool ok = dash != std::string::npos;
        int i = -1, j = -1;
        if (ok) {
            const std::string a = trimmed(tok.substr(0, dash)), b = trimmed(tok.substr(dash + 1));
            ok = isInteger(a) && isInteger(b);
            if (ok) {
                i = std::stoi(a) - 1;
                j = std::stoi(b) - 1;
                ok = i >= 0 && j >= 0 && i < natoms && j < natoms && i != j;
            }
        }
        if (!ok) {
            if (error)
                *error = "hold_bonds: '" + tok + "' is not a pair 'i-j' of two different atoms (1.."
                    + std::to_string(natoms) + ")";
            return {};
        }
        const std::pair<int, int> p(std::max(i, j), std::min(i, j));
        if (std::find(out.begin(), out.end(), p) == out.end())
            out.push_back(p);
    }
    return out;
}

} // namespace HoldSelection
