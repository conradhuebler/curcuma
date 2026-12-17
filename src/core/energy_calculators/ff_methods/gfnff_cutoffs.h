/*
 * <GFN-FF cutoff set: every distance radius of the native GFN-FF in one place>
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
 * Claude Generated (Dec 16, 2026, lgfnff LG0a): the cutoff set of GFN-FF. Before, every site read
 * its own key with its own fallback (Known Issue #31: a fallback that differs from the PARAM default
 * is the real default). GFNFF reads this struct once from its parameters (GFNFF::cutoffs()); the
 * CPU workspace lists, the EEQ solver, the D4 generator, the CN passes, HB/XB detection and the
 * CUDA/ROCm wrapper take their radii from it. The defaults are the values of the code before LG0
 * (no behaviour change); the fallbacks below equal the PARAM defaults in gfnff.h / eeq_solver.h.
 * Doc: docs/LGFNFF_LG0_LG1_2026-12-16.md.
 */

#pragma once

#include "json.hpp"
#include "src/core/curcuma_logger.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include <fmt/format.h>

/**
 * @brief All distance cutoffs of the native GFN-FF (Bohr, squared values Bohr^2) - Claude Generated (Dec 2026)
 *
 * Fields hold what the user can change (PARAMs); constexpr members are the fixed radii of the code
 * and of the reference (gfnff_param.f90, gfnff_engrad.F90). Derived radii are member functions,
 * so the formula exists once.
 */
struct GFNFFCutoffs {
    // ---- coordination number --------------------------------------------------------------
    double cn_cutoff_bohr = 10.0;          ///< per-step CN neighbour list (PARAM cn_cutoff_bohr); 0 = cn_accuracy threshold
    double cn_accuracy = 1.0;              ///< reference cnthr = 100 - 50 log10(acc) Bohr^2 with cn_cutoff_bohr 0
    /// Topology/angle CN and D4 CN: r^2 <= 1600 Bohr^2 (40 Bohr), as before LG0 (not a PARAM)
    static constexpr double kTopologyCNThresholdSqBohr = 1600.0;
    /// Lower bound of the CN-derivative stencil without a cell (only read by the N^2 CN branch, cn_cutoff_bohr 0)
    static constexpr double kCNDerivFloorBohr = 40.0;
    /// Metallic-character CN (gfnff_ini.f90:243, cnthr 100 Bohr^2 at accuracy 1)
    static constexpr double kMcharCNCutoffBohr = 10.0;

    // ---- D4 dispersion ----------------------------------------------------------------------
    double dispersion_cutoff_bohr = 0.0;   ///< user cap of the D4 list; 0 = default radii below (NOT "all pairs")
    static constexpr double kD4BuildBohr = 60.0;  ///< = D4ParameterGenerator::PAIR_BUILD_CUTOFF_BOHR
    static constexpr double kD4EvalBohr = 50.0;   ///< = D4ParameterGenerator::PAIR_EVAL_CUTOFF_BOHR
    static constexpr double kD4UserSkinBohr = 5.0; ///< Verlet skin of the list with a user cutoff <= kD4EvalBohr

    /// List (build) radius for a user cutoff; 0 = none - Claude Generated (Dec 2026)
    static double d4BuildBohr(double user)
    {
        if (!(user > 0.0))
            return kD4BuildBohr;
        return user <= kD4EvalBohr ? user + kD4UserSkinBohr : std::min(kD4BuildBohr, user);
    }

    // ---- repulsion, non-bonded lists --------------------------------------------------------
    static constexpr double kRepulsionRCutBohr = 20.0;  ///< bonded and non-bonded repulsion kernel radius
    double nonbonded_skin_bohr = 2.0;      ///< Verlet skin of the repulsion / cutoff-Coulomb lists (>= 0)
    int nb_cell_list_min_atoms = 800;      ///< cell lists for repulsion, HB/XB, cutoff Coulomb from this N (0 = always)

    // ---- HB / XB ----------------------------------------------------------------------------
    double hb_accuracy = 0.1;              ///< reference accuracy of the HB/XB search thresholds
    double hb_thr1_bohr2 = 0.0;            ///< override of hbthr1 (0 = from hb_accuracy)
    double hb_thr2_bohr2 = 0.0;            ///< override of hbthr2 (0 = from hb_accuracy)
    static constexpr double kHBEnergyRCutBohr = 50.0;  ///< HB kernel radius on r_AB (never reached: search radius 21.2)
    static constexpr double kXBRCutBohr = 20.0;        ///< XB kernel radius on r_XB

    // ---- Coulomb / EEQ ----------------------------------------------------------------------
    double coulomb_r_cut = 0.0;            ///< hard pair-energy cutoff; > 0 is refused since LG0b (validate())
    double eeq_distance_cutoff = 0.0;      ///< EEQ matrix + explicit Coulomb pair list (eeq_solver scope wins)
    bool eeq_distance_cutoff_auto = false; ///< WP-S3 heuristic, 30 Bohr for one neutral-ish fragment
    static constexpr int kEEQCutoffMinAtoms = 200;       ///< the EEQ matrix is cut only for N > 200 (CPU and GPU)
    static constexpr double kEEQAutoCutoffBohr = 30.0;   ///< value of eeq_distance_cutoff_auto

    /// HB search threshold hbthr1 (Bohr^2), gfnff_param.f90:553 (one expression for every site)
    double hbThr1SqBohr() const { return (hb_thr1_bohr2 > 0.0) ? hb_thr1_bohr2 : (200.0 - std::log10(hb_accuracy) * 50.0); }
    /// HB A-H-B / XB A-B search threshold hbthr2 (Bohr^2), gfnff_param.f90:554
    double hbThr2SqBohr() const { return (hb_thr2_bohr2 > 0.0) ? hb_thr2_bohr2 : (400.0 - std::log10(hb_accuracy) * 50.0); }
    /// Verlet skin, never negative (former GFNFF::nonbondedSkinBohr)
    double skinBohr() const { return nonbonded_skin_bohr > 0.0 ? nonbonded_skin_bohr : 0.0; }
    /// Coulomb pair cutoff, +inf when none (former GFNFF::coulombRCutBohr)
    double coulombRCutBohr() const { return coulomb_r_cut > 0.0 ? coulomb_r_cut : std::numeric_limits<double>::infinity(); }

    /**
     * @brief Read the set from the merged GFNFF parameters (flat keys after the gfnff-scope promotion)
     *
     * Same keys and fallbacks as the former per-site reads. eeq_distance_cutoff is resolved as the
     * EEQ solver sees it (GFNFF::forwardEEQSolverParams): the eeq_solver scope first, then the flat key.
     * dispersion_cutoff_bohr as the former GFNFF::dispersionCutoffBohr: flat key, then the nested gfnff scope.
     */
    static GFNFFCutoffs fromParameters(const nlohmann::json& p)
    {
        GFNFFCutoffs c;
        c.cn_cutoff_bohr = p.value("cn_cutoff_bohr", 10.0);
        c.cn_accuracy = p.value("cn_accuracy", 1.0);
        c.dispersion_cutoff_bohr = p.value("dispersion_cutoff_bohr", 0.0);
        if (c.dispersion_cutoff_bohr <= 0.0 && p.contains("gfnff") && p["gfnff"].is_object())
            c.dispersion_cutoff_bohr = p["gfnff"].value("dispersion_cutoff_bohr", 0.0);
        c.nonbonded_skin_bohr = p.value("nonbonded_skin_bohr", 2.0);
        c.nb_cell_list_min_atoms = p.value("nb_cell_list_min_atoms", p.value("hb_cell_list_min_atoms", 800));
        c.hb_accuracy = p.value("hb_accuracy", 0.1);
        c.hb_thr1_bohr2 = p.value("hb_thr1_bohr2", 0.0);
        c.hb_thr2_bohr2 = p.value("hb_thr2_bohr2", 0.0);
        c.coulomb_r_cut = p.value("coulomb_r_cut", 0.0);
        c.eeq_distance_cutoff = p.value("eeq_distance_cutoff", 0.0);
        if (p.contains("eeq_solver") && p["eeq_solver"].is_object() && p["eeq_solver"].contains("eeq_distance_cutoff"))
            c.eeq_distance_cutoff = p["eeq_solver"].value("eeq_distance_cutoff", 0.0);
        c.eeq_distance_cutoff_auto = p.value("eeq_distance_cutoff_auto", false);
        return c;
    }

    /**
     * @brief Refuse the cutoff combinations whose forces are not the derivative of the energy (LG0b)
     *
     * Pilot audit (docs/lgfnff_pilot_2026-12-16.md, L0-B, items 1-4): coulomb_r_cut cuts the pair
     * energy but never the EEQ matrix (and is ignored next to eeq_distance_cutoff); eeq_distance_cutoff
     * cuts the pair energy at every N but the EEQ matrix only for N > 200. The consistent variant
     * (one kernel for matrix, energy and gradient) is lgfnff LG4. Defaults pass unchanged.
     * @throws std::runtime_error naming the consistent alternative
     */
    void validate(int natoms) const
    {
        if (coulomb_r_cut > 0.0)
            refuse(fmt::format(
                "GFN-FF: coulomb_r_cut = {} Bohr is refused: it cuts only the Coulomb pair energy, the EEQ charges "
                "come from the uncut matrix (and next to eeq_distance_cutoff it was ignored), so the forces would not "
                "be the derivative of the energy. Consistent choices: no cutoff (default, as the reference), or "
                "eeq_distance_cutoff R for systems above {} atoms, which cuts the EEQ matrix and the pair energy at "
                "the same radius (hard cut, energy not smooth).",
                coulomb_r_cut, kEEQCutoffMinAtoms));
        if (eeq_distance_cutoff > 0.0 && natoms <= kEEQCutoffMinAtoms)
            refuse(fmt::format(
                "GFN-FF: eeq_distance_cutoff = {} Bohr is refused for {} atoms: the EEQ matrix is cut only above {} "
                "atoms, while the Coulomb pair energy would be cut here, so the forces would not be the derivative of "
                "the energy. Remove eeq_distance_cutoff (exact, default) for systems of this size.",
                eeq_distance_cutoff, natoms, kEEQCutoffMinAtoms));
    }

    /// Print the message (EnergyCalculator keeps a setMolecule exception text without printing it) and throw.
    [[noreturn]] static void refuse(const std::string& msg)
    {
        CurcumaLogger::error(msg);
        throw std::runtime_error(msg);
    }

    /// One log line per group (verbosity >= 2), Claude Generated (Dec 2026)
    std::string summary(bool periodic) const
    {
        std::string s;
        s += fmt::format("CN {} Bohr{} | topology/angle/D4 CN {:.0f} Bohr | dCN floor {:.0f} Bohr (N^2 CN only) | "
                         "mchar CN {:.0f} Bohr\n",
            cn_cutoff_bohr, cn_cutoff_bohr > 0.0 ? "" : fmt::format(" (0: cnthr from cn_accuracy {})", cn_accuracy),
            std::sqrt(kTopologyCNThresholdSqBohr), kCNDerivFloorBohr, kMcharCNCutoffBohr);
        s += fmt::format("D4 list {:.1f} / evaluation {:.1f} Bohr{} | repulsion {:.0f} Bohr + skin {} | "
                         "cell lists from {} atoms\n",
            d4BuildBohr(dispersion_cutoff_bohr),
            dispersion_cutoff_bohr > 0.0 ? std::min(kD4EvalBohr, dispersion_cutoff_bohr) : kD4EvalBohr,
            periodic ? " (cell: evaluation may be reduced to L_min/2)" : "", kRepulsionRCutBohr, skinBohr(),
            nb_cell_list_min_atoms);
        s += fmt::format("HB search {:.2f} / {:.2f} Bohr, HB kernel {:.0f}, XB {:.0f} Bohr | Coulomb/EEQ: {}{}",
            std::sqrt(hbThr1SqBohr()), std::sqrt(hbThr2SqBohr()), kHBEnergyRCutBohr, kXBRCutBohr,
            eeq_distance_cutoff > 0.0 ? fmt::format("eeq_distance_cutoff {} Bohr (matrix and pair energy, N > {})",
                                                     eeq_distance_cutoff, kEEQCutoffMinAtoms)
                                      : std::string("no cutoff (reference)"),
            eeq_distance_cutoff_auto ? " | eeq_distance_cutoff_auto on" : "");
        return s;
    }
};
