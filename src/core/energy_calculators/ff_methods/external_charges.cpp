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
 * Claude Generated (Nov 2026, docs/EXTERNAL_CHARGES.md). readChargeFile() is the former
 * readExternalChargeFile() of gfnff_method.cpp, moved verbatim so that GFN-FF and the UFF/QMDFF
 * force fields read the same formats with the same messages.
 */

#include "external_charges.h"

#include "json.hpp"
using json = nlohmann::json;

#include <fmt/format.h>

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "src/core/curcuma_logger.h"

namespace ExternalCharges {

void readChargeFile(const std::string& path, std::vector<std::vector<double>>& q2_lists,
                    std::vector<std::vector<double>>& q1_lists, std::string& kind)
{
    std::ifstream in(path);
    if (!in.good())
        throw std::runtime_error(fmt::format("charge_file '{}' cannot be opened (path relative to the working directory)", path));
    std::stringstream buf;
    buf << in.rdbuf();
    const std::string text = buf.str();
    const size_t first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        throw std::runtime_error(fmt::format("charge_file '{}' is empty", path));
    if (text[first] == '{' || text[first] == '[') {
        json j;
        try {
            j = json::parse(text);
        } catch (const std::exception& e) {
            throw std::runtime_error(fmt::format("charge_file '{}': JSON parse error: {}", path, e.what()));
        }
        auto lists = [&](const json& v, const char* key) {
            std::vector<std::vector<double>> out;
            if (!v.is_array() || v.empty())
                throw std::runtime_error(fmt::format("charge_file '{}': \"{}\" must be a non-empty array", path, key));
            if (v[0].is_array()) {
                for (const auto& l : v)
                    out.push_back(l.get<std::vector<double>>());
            } else {
                out.push_back(v.get<std::vector<double>>());
            }
            return out;
        };
        if (j.is_array()) {
            q2_lists = lists(j, "charges");
            kind = "file (JSON array)";
        } else if (j.contains("charges")) {
            q2_lists = lists(j["charges"], "charges");
            if (j.contains("charges_phase1"))
                q1_lists = lists(j["charges_phase1"], "charges_phase1");
            kind = j.contains("kind") && j["kind"].is_string() ? "file: " + j["kind"].get<std::string>() : "file (JSON)";
        } else if (j.contains("atoms") && j["atoms"].is_array()) {
            std::vector<double> q1, q2;
            for (const auto& a : j["atoms"]) {
                if (!a.contains("q_phase2"))
                    throw std::runtime_error(fmt::format("charge_file '{}': atoms[] entry without q_phase2", path));
                q2.push_back(a["q_phase2"].get<double>());
                if (a.contains("q_phase1"))
                    q1.push_back(a["q_phase1"].get<double>());
            }
            q2_lists.push_back(q2);
            if (q1.size() == q2.size())
                q1_lists.push_back(q1);
            kind = "file: curcuma EEQ charge dump";
        } else {
            throw std::runtime_error(fmt::format("charge_file '{}': JSON without \"charges\" or \"atoms\"", path));
        }
        if (!q1_lists.empty() && q1_lists.size() != q2_lists.size())
            throw std::runtime_error(fmt::format("charge_file '{}': {} \"charges_phase1\" lists for {} \"charges\" lists",
                                                 path, q1_lists.size(), q2_lists.size()));
        return;
    }
    std::vector<double> q;
    std::istringstream lines(text);
    std::string line;
    int lineno = 0;
    while (std::getline(lines, line)) {
        ++lineno;
        const size_t hash = line.find('#');
        if (hash != std::string::npos)
            line = line.substr(0, hash);
        std::istringstream ls(line);
        std::vector<std::string> tok;
        std::string t;
        while (ls >> t)
            tok.push_back(t);
        if (tok.empty())
            continue;
        try {
            size_t used = 0;
            const double v = std::stod(tok.back(), &used);
            if (used != tok.back().size())
                throw std::invalid_argument("trailing");
            q.push_back(v);
        } catch (const std::exception&) {
            if (q.empty())
                continue;  // header line
            throw std::runtime_error(fmt::format("charge_file '{}', line {}: '{}' is not a number", path, lineno, tok.back()));
        }
    }
    q2_lists.push_back(q);
    kind = "file (text)";
}

void checkChargeVector(Vector& q, int natoms, int molecule_charge, bool rescale,
                       const std::string& owner, const std::string& label)
{
    if (q.size() != natoms)
        throw std::runtime_error(fmt::format("{} external charges ({}): {} values for {} atoms", owner, label, q.size(), natoms));
    if (!q.allFinite())
        throw std::runtime_error(fmt::format("{} external charges ({}): non-finite value", owner, label));
    const double diff = q.sum() - static_cast<double>(molecule_charge);
    if (std::abs(diff) > 1e-4) {
        if (!rescale)
            throw std::runtime_error(fmt::format(
                "{} external charges ({}): sum {:+.6f} e differs from the molecule charge {} by {:+.2e} e "
                "(tolerance 1e-4 e; -charges_rescale true shifts every charge by the same amount)",
                owner, label, q.sum(), molecule_charge, diff));
        q.array() -= diff / static_cast<double>(natoms);
        CurcumaLogger::warn(fmt::format("{} external charges ({}): sum off by {:+.4e} e, shifted every charge by {:+.4e} e",
                                        owner, label, diff, -diff / static_cast<double>(natoms)));
    }
}

} // namespace ExternalCharges
