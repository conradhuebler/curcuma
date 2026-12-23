/*
 * <Simple MD Module for Cucuma. >
 * Copyright (C) 2020 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *               2024 Gerd Gehrisch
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
 */

#include <algorithm>
#include <numeric> // Claude Generated (Sep 2026): std::accumulate for the REACT summary
#include <cmath>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "src/capabilities/optimizer_factory.h"
#include "src/capabilities/rmsd.h"
#include "src/capabilities/rmsdtraj.h"
#include "src/capabilities/trajprops.h"        // Claude Generated (Oct 2026): hydrogen-bond classification
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/capabilities/shared_bias_pool.h"  // Claude Generated (Apr 2026)
#include "src/capabilities/rmsd_mtd_core.h"      // Claude Generated (Jul 2026): strided-scheme decision helpers

#include "src/core/elements.h"
#include "src/core/energycalculator.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h" // Claude Generated (Sep 2026): react event API
#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "src/core/units.h"
#include "src/core/fileiterator.h"
#include "src/core/global.h"
#include "src/core/molecule.h"
#include "src/core/parameter_registry.h"  // Claude Generated 2025: For ParameterRegistry::getInstance()
#include "src/core/units.h"               // Claude Generated (Sep 2026): CurcumaUnit::Constants::FS_TO_MD_TIME

#include "src/tools/geometry.h"
#include "src/tools/pbc_utils.h"  // fragment-wise PBC wrap (Nov 2026, A1)
#include "src/tools/cell_geometry.h"  // perpendicular widths of a skewed cell (Dec 2026, triclinic stage 5)

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#ifdef USE_Plumed
#include "plumed2/src/wrapper/Plumed.h"
#endif
#include "simplemd.h"
#include "src/capabilities/hold_selection.h" // Claude Generated (Dec 2026)
#include "src/core/citation_registry.h"
#include "src/core/output_symbols.h"

// Claude Generated: Unit conversion constants for wall statistics
const double au2eV = 1.0 / eV2Eh; // Convert Hartree to eV
const double au2N = 8.2387225e-8; // Convert atomic force units (Eh/bohr) to Newton

// Claude Generated (Jul 2026): RMSD-MTD Gaussian-cutoff screen helpers.
// Geometric-centered copy of a subset geometry -- identical convention to
// RMSDDriver::CenterMolecule(const Geometry&), so the fast (pre-centered) Kabsch path stays
// numerically consistent with BestFitRMSD.
static Geometry MTDCenterSubset(const Geometry& g)
{
    return GeometryTools::TranslateGeometry(g, GeometryTools::Centroid(g), Position{ 0, 0, 0 });
}

// Principal radii of gyration (sorted descending) = singular values of the centered N x 3
// coordinate matrix = sqrt of the eigenvalues of the 3x3 gyration tensor X^T X. These give a
// RIGOROUS lower bound on the Kabsch-minimised RMSD via Mirsky's singular-value inequality:
//   RMSD_min(X,Y) >= || sigma(X) - sigma(Y) ||_2 / sqrt(N)   (rotation leaves sigma unchanged).
// Rotation/translation/permutation invariant, so one value screens all symmetry images of a hill.
static Eigen::Vector3d MTDPrincipalRadii(const Geometry& centered)
{
    Eigen::Matrix3d C = centered.transpose() * centered; // unnormalised 3x3 gyration tensor
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(C);
    Eigen::Vector3d ev = es.eigenvalues(); // ascending
    Eigen::Vector3d s;
    s << std::sqrt(std::max(0.0, ev(2))), std::sqrt(std::max(0.0, ev(1))), std::sqrt(std::max(0.0, ev(0)));
    return s;
}

BiasThread::BiasThread(const Molecule& reference, const json& rmsdconfig, bool nocolvarfile, bool nohillsfile,
                       const std::string& colvar_base)
    : m_reference(reference)
    , m_target(reference)
    , m_nocolvarfile(nocolvarfile)
    , m_nohillsfile(nohillsfile)
    , m_colvar_base(colvar_base)
    , m_driver(rmsdconfig, true)
{
    m_config = rmsdconfig;
    setAutoDelete(true);
    m_current_bias = 0;
    m_counter = 0;
    m_atoms = m_reference.AtomCount();
    m_gradient = Eigen::MatrixXd::Zero(m_reference.AtomCount(), 3);
}

BiasThread::~BiasThread()
{
}

int BiasThread::execute()
{
    if (m_biased_structures.empty())
        return 0;
    m_current_bias = 0;    // exploration bias V(x): drives the force and deposition
    m_current_bias_wt = 0; // optional well-tempered energy (opt-in, output only)
    m_counter = 0;
    m_last_screened = 0;
    m_last_evaluated = 0;
    m_driver.setReference(m_reference); // reference = current walker geometry
    m_gradient = Eigen::MatrixXd::Zero(m_reference.AtomCount(), 3);

    // Non-textbook design (intentional): instead of depositing a fresh fixed-height
    // Gaussian every 'pace' steps, we keep ONE reference per region and raise its
    // height on every visit. Hill height W_i = m_k * counter_i, so the bias potential is
    //   V(x) = Sum_i W_i * exp(-alpha * RMSD(x, x_i)^2)
    // and the force below is its EXACT negative gradient. Claude Generated (Jun 2026).
    std::vector<int> visited;
    std::vector<std::pair<int, double>> soft_visits; // strided: (hill index, Gaussian weight expr)

    // Claude Generated (Jul 2026): Gaussian-cutoff screen setup (see SimpleMD::m_rmsd_mtd_screen).
    // Center the walker once per step and cache each hill's centered subset + principal radii so far
    // hills are skipped before the Kabsch. eps <= (#hills)/econv keeps the visited gate exact.
    const int Nsub = m_reference.AtomCount();
    Eigen::Vector3d sigma_walker = Eigen::Vector3d::Zero();
    double eps = 0.0;
    if (m_screen) {
        Geometry wc = MTDCenterSubset(m_reference.getGeometry());
        sigma_walker = MTDPrincipalRadii(wc);
        Molecule ref_centered = m_reference;
        ref_centered.setGeometry(wc);
        m_driver.setReference(ref_centered); // pre-centered reference for BestFitRMSDCentered
        eps = std::min(m_cutoff_tol, static_cast<double>(m_biased_structures.size()) / m_rmsd_econv);
    }
    auto ensureDescriptor = [&](int i) {
        if (static_cast<int>(m_desc_ok.size()) <= i) {
            m_desc_ok.resize(i + 1, 0);
            m_sigma_cache.resize(i + 1);
            m_centered_cache.resize(i + 1);
        }
        if (!m_desc_ok[i]) {
            Geometry centered = MTDCenterSubset(m_biased_structures[i].geometry);
            m_centered_cache[i] = centered;
            m_sigma_cache[i] = MTDPrincipalRadii(centered);
            m_desc_ok[i] = 1;
        }
    };

    m_min_rmsd = std::numeric_limits<double>::infinity();
    for (int i = 0; i < m_biased_structures.size(); ++i) {
        // Structure 0 supplies the COLVAR reference RMSD, so it is never skipped.
        bool centered = false;
        if (m_screen) {
            ensureDescriptor(i);
            if (i != 0) {
                double L2 = (sigma_walker - m_sigma_cache[i]).squaredNorm() / static_cast<double>(Nsub);
                double Leff = std::sqrt(L2) - m_screen_margin;
                if (Leff < 0.0)
                    Leff = 0.0;
                if (std::exp(-m_alpha * Leff * Leff) < eps) {
                    m_last_screened++;
                    continue; // provably negligible Gaussian -> skip the Kabsch
                }
            }
            m_target.setGeometry(m_centered_cache[i]);
            centered = true;
        } else {
            m_target.setGeometry(m_biased_structures[i].geometry);
        }
        m_last_evaluated++;
        m_driver.setTarget(m_target);
        double rmsd = centered ? m_driver.BestFitRMSDCentered() : m_driver.BestFitRMSD();
        // Claude Generated (Jul 2026): distance to the closest visited structure, for the novelty
        // target (rmsd_mtd_target). Tracked in BOTH bias paths -- this legacy per-run pool is what a
        // standalone -md uses, the shared pool is what ConfSearch uses.
        if (rmsd < m_min_rmsd)
            m_min_rmsd = rmsd;
        double expr = exp(-rmsd * rmsd * m_alpha);
        double height = m_k * m_biased_structures[i].counter; // W_i = k * counter_i
        double bias_energy = height * expr;

        m_current_bias += bias_energy;
        if (m_wtmtd) // separate well-tempered weight 'factor', output only
            m_current_bias_wt += m_k * m_biased_structures[i].factor * expr;

        if (i == 0)
            m_rmsd_reference = rmsd;

        // Force = -dV/dx for this hill. RMSDDriver::Gradient() returns dRMSD/dx of the
        // reference (= the walker), so dV/dx = W_i * exp * (-2*alpha*rmsd) * Gradient().
        double dEdR = -2.0 * m_alpha * height * rmsd * expr;
        m_gradient += m_driver.Gradient() * dEdR;

        if (m_nocolvarfile == false) {
            std::ofstream colvarfile;
            colvarfile.open(m_colvar_base + "_" + std::to_string(m_biased_structures[i].index), std::iostream::app);
            colvarfile << m_currentStep << " " << rmsd << " " << bias_energy << " "
                       << m_biased_structures[i].counter << " " << m_biased_structures[i].factor << std::endl;
            colvarfile.close();
        }

        // Strided scheme: soft residence-weighted growth for every evaluated hill (gate deleted).
        // Legacy: binary visited gate.
        if (m_soft_counter)
            soft_visits.emplace_back(i, expr);
        else if (expr * m_rmsd_econv > static_cast<double>(m_biased_structures.size()))
            visited.push_back(i);

        m_counter += m_biased_structures[i].counter;
    }

    // Phase 2: grow hill heights. Legacy: hard +1 per visited hill, every call. Strided: soft
    // += expr per evaluated hill, only on a deposit-stride step (m_grow_counter). WT (opt-in) only
    // feeds the separate output weight 'factor'.
    if (m_soft_counter) {
        if (m_grow_counter) {
            for (const auto& [i, e] : soft_visits) {
                m_biased_structures[i].counter += e;
                if (m_wtmtd)
                    m_biased_structures[i].factor += exp(-m_current_bias / (kb_Eh * m_DT));
            }
        }
    } else {
        for (int i : visited) {
            m_biased_structures[i].counter++;
            if (m_wtmtd)
                m_biased_structures[i].factor += exp(-m_current_bias / (kb_Eh * m_DT));
        }
    }
    return 1;
}

std::vector<json> BiasThread::getBias() const
{
    std::vector<json> bias(m_biased_structures.size());
    for (int i = 0; i < m_biased_structures.size(); ++i) {
        json current;
        current["time"] = m_biased_structures[i].time;
        current["rmsd_reference"] = m_biased_structures[i].rmsd_reference;
        current["energy"] = m_biased_structures[i].energy;
        current["factor"] = m_biased_structures[i].factor;
        current["index"] = m_biased_structures[i].index;
        current["counter"] = m_biased_structures[i].counter;
        bias[i] = current;
    }
    return bias;
}

SimpleMD::SimpleMD(const json& controller, const bool silent)
    : CurcumaMethod(ParameterRegistry::getInstance().getDefaultJson("simplemd"), controller, silent)
    , m_config("simplemd", controller)  // Claude Generated - ConfigManager initialization
{
    UpdateController(controller);  // This calls LoadControlJson() internally
    // Claude Generated (Nov 2026, F-MD): was -seed given? Same sources as ConfigManager("simplemd", ...):
    // the module object, "global", flat top-level keys (case-insensitive). The registry default (-1) is
    // indistinguishable from an explicit -1 by value, so the controller is asked, not m_seed.
    auto has_seed = [](const json& obj) {
        if (!obj.is_object())
            return false;
        for (const auto& item : obj.items()) {
            std::string k = item.key();
            std::transform(k.begin(), k.end(), k.begin(), ::tolower);
            if (k == "seed" && !item.value().is_object())
                return true;
        }
        return false;
    };
    m_seed_user_set = (controller.contains("simplemd") && has_seed(controller["simplemd"]))
        || (controller.contains("global") && has_seed(controller["global"])) || has_seed(controller);
}

SimpleMD::~SimpleMD()
{
    delete m_interface;
    for (const auto & m_unique_structure : m_unique_structures)
        delete m_unique_structure;
    // delete m_bias_pool;
}

// Claude Generated 2025: String-to-Enum mappings for type-safe selection
static const std::map<std::string, ThermostatType> thermostat_map = {
    {"berendsen", ThermostatType::Berendsen},
    {"berendson", ThermostatType::Berendsen},  // Legacy typo support
    {"andersen", ThermostatType::Andersen},
    {"nosehover", ThermostatType::NoseHover},
    {"csvr", ThermostatType::CSVR},
    {"none", ThermostatType::None}
};

static const std::map<std::string, WallGeometry> wall_geometry_map = {
    {"none", WallGeometry::None},
    {"spheric", WallGeometry::Spheric},
    {"rect", WallGeometry::Rect}
};

static const std::map<std::string, WallPotentialType> wall_potential_map = {
    {"logfermi", WallPotentialType::LogFermi},
    {"harmonic", WallPotentialType::Harmonic},
    {"pbc", WallPotentialType::Periodic}
};

void SimpleMD::LoadControlJson()
{
    try {
    // Claude Generated 2025: Basic Parameters - ConfigManager migration
    m_method = m_config.get<std::string>("method");
    m_thermostat = m_config.get<std::string>("thermostat");
    m_plumed = m_config.get<std::string>("plumed_file");

    m_spin = m_config.get<int>("spin");
    m_charge = m_config.get<int>("charge");
    m_dT = m_config.get<double>("time_step");
    m_maxtime = m_config.get<double>("max_time");
    m_T0 = m_config.get<double>("temperature");
    m_T_init = m_config.get<double>("initial_temperature");
    if (m_T_init < 0) m_T_init = m_T0;
    if (m_T_init <= 0) m_T_init = m_T0; // defensive: reject non-positive explicit values

    // Claude Generated (2026): global temperature ramp + per-atom-subset regions. Parsed here
    // (Oct 2026: moved up from below the RMSD-MTD block) because the revgfnff react time-step cap
    // needs every target temperature before anything derives from m_dT (coupling, MTD stride).
    m_temp_ramp = m_config.get<bool>("temp_ramp");
    m_global_ramp.schedule.clear();
    m_global_ramp.enabled = m_temp_ramp
        && ParseSchedule(m_config.get<std::string>("temp_schedule"), m_global_ramp.schedule, "temp_schedule");
    ParseThermalRegions();
    ApplyRevTimeStepCap();
    m_rmrottrans = m_config.get<int>("remove_com_mode");
    m_nocenter = m_config.get<bool>("no_center");
    m_COM = m_config.get<bool>("use_com");
    m_dump = m_config.get<int>("dump_frequency");
    m_print = m_config.get<double>("print_frequency"); // fs; double since F-MD (Nov 2026), see printDue()
    m_write_csv = m_config.get<bool>("write_csv");
    m_csv_delimiter = m_config.get<std::string>("csv_delimiter");
    m_max_top_diff = m_config.get<int>("MaxTopoDiff", 15);  // Not in PARAM block, using default
    m_seed = m_config.get<int>("seed");
    m_threads = m_config.get<int>("threads");

    // Claude Generated 2025: System Control & Output Parameters
    m_rmsd = m_config.get<double>("rmsd", 1.5);  // Not in PARAM block - legacy parameter
    m_hmass = m_config.get<int>("hydrogen_mass");

    m_impuls = m_config.get<double>("impuls", 0.0);  // Not in PARAM block - legacy
    m_impuls_scaling = m_config.get<double>("impuls_scaling", 0.75);  // Not in PARAM block - legacy
    m_writeUnique = m_config.get<bool>("unique", false);  // Not in PARAM block - legacy
    m_opt = m_config.get<bool>("opt", false);  // Not in PARAM block - legacy
    m_scale_velo = m_config.get<double>("initial_velocity_scale");
    m_rescue = m_config.get<bool>("rescue", false);  // Not in PARAM block - legacy
    m_wall_render = m_config.get<bool>("wall_render", false);  // Not in PARAM block - legacy
    m_coupling = m_config.get<double>("coupling");
    m_andersen = m_config.get<double>("andersen_probability");

    // Claude Generated (Sep 2026): adaptive step rejection, opt-in
    m_adaptive_step = m_config.get<bool>("adaptive_step");
    m_adaptive_step_tol = m_config.get<double>("adaptive_step_tol");
    m_adaptive_step_factor = m_config.get<double>("adaptive_step_factor");
    m_adaptive_history = std::max(4, m_config.get<int>("adaptive_step_history"));
    m_adaptive_warmup = std::max(1, m_config.get<int>("adaptive_step_warmup"));
    m_adaptive_substeps = std::max(2, m_config.get<int>("adaptive_step_substeps"));
    m_adaptive_max_retry = std::max(0, m_config.get<int>("adaptive_step_max_retry"));
    m_adaptive_local = m_config.get<bool>("adaptive_step_local");
    m_adaptive_hot_factor = m_config.get<double>("adaptive_step_hot_factor");
    // Both running medians calibrate THIS run. A SimpleMD object that is prepared a second
    // time (ConfSearch drives many trajectories) must not inherit the previous one's window.
    m_drift_history.clear();
    m_hot_history.clear();
    m_adaptive_rejections = 0;
    m_adaptive_failed = 0;
    m_adaptive_local_rejections = 0;

    if (m_coupling < m_dT)
        m_coupling = m_dT;

    // Claude Generated 2025: RMSD Metadynamics block
    // this one is used to recover https://doi.org/10.1021/acs.jctc.9b00143
    m_rmsd_mtd = m_config.get<bool>("rmsd_mtd");
    m_k_rmsd = m_config.get<double>("rmsd_mtd_k");
    m_alpha_rmsd = m_config.get<double>("rmsd_mtd_alpha");
    // Claude Generated (Sep 2026): Gyrationsradius-Bias
    m_gyration_bias = m_config.get<bool>("gyration_bias");
    m_gyration_target = m_config.get<double>("gyration_target");
    m_gyration_force = m_config.get<double>("gyration_force");
    m_gyration_one_sided = m_config.get<bool>("gyration_one_sided");
    m_gyration_heavy_only = m_config.get<bool>("gyration_heavy_only");
    // Claude Generated (Sep 2026): Rg flooding (target-free compactness CV), see ApplyRgFlood()
    m_rg_flood = m_config.get<bool>("rg_flood");
    m_rg_flood_sigma = m_config.get<double>("rg_flood_sigma");
    m_rg_flood_w0 = m_config.get<double>("rg_flood_w0");
    m_rg_flood_dt = m_config.get<double>("rg_flood_dt");
    m_rg_flood_wall = m_config.get<double>("rg_flood_wall");
    m_rg_flood_wall_force = m_config.get<double>("rg_flood_wall_force");
    m_rg_flood_warmup_fs = m_config.get<double>("rg_flood_warmup");
    {
        // Hills handed in by the caller (ConfSearch: the Rg of the pool minima found so far) -- a plain
        // array, not a registered PARAM; ConfigManager keeps unknown flat keys verbatim.
        json cfg = m_config.exportConfig();
        m_rg_seed_hills.clear();
        if (cfg.contains("rg_flood_seed_hills") && cfg["rg_flood_seed_hills"].is_array())
            for (const auto& v : cfg["rg_flood_seed_hills"])
                if (v.is_number())
                    m_rg_seed_hills.push_back(v.get<double>());
        // Claude Generated (Sep 2026): distance restraints during the dynamics (ConfGen steering).
        m_distance_restraints.clear();
        if (cfg.contains("distance_restraints") && cfg["distance_restraints"].is_array())
            for (const auto& e : cfg["distance_restraints"]) {
                if (!e.is_object())
                    continue;
                MDDistanceRestraint r;
                r.i = e.value("i", -1);
                r.j = e.value("j", -1);
                r.target = e.value("target", 0.0);
                r.force = e.value("force", 1.0);
                if (r.i >= 0 && r.j >= 0 && r.i != r.j && r.target > 0.0)
                    m_distance_restraints.push_back(r);
            }
    }
    m_mtd_steps = m_config.get<int>("rmsd_mtd_pace");
    m_chain_length = m_config.get<int>("chain_length");
    m_rmsd_rmsd = m_config.get<double>("rmsd_rmsd", 1.0);  // Not in PARAM block - legacy
    m_max_rmsd_N = m_config.get<int>("rmsd_mtd_max_gaussians");
    m_rmsd_econv = m_config.get<double>("rmsd_econv");
    m_rmsd_DT = m_config.get<double>("rmsd_mtd_dt");
    m_rmsd_mtd_max_height = m_config.get<int>("rmsd_mtd_max_height", 0);  // Claude Generated (Jun 2026): cap on hill height
    m_freeze_inherited = m_config.get<bool>("rmsd_mtd_freeze_inherited", false);  // Claude Generated (Jun 2026)
    m_rmsd_mtd_screen = m_config.get<bool>("rmsd_mtd_screen", true);            // Claude Generated (Jul 2026): Gaussian-cutoff screen
    m_rmsd_mtd_cutoff_tol = m_config.get<double>("rmsd_mtd_cutoff_tol", 1.0e-8);
    m_rmsd_mtd_screen_margin = m_config.get<double>("rmsd_mtd_screen_margin", 0.0);
    // Claude Generated (Jul 2026): strided scheme resolution. See docs/RMSD_MTD_TEXTBOOK.md.
    m_rmsd_mtd_scheme = m_config.get<std::string>("rmsd_mtd_scheme");
    double rmsd_mtd_deposit_stride_fs = m_config.get<double>("rmsd_mtd_deposit_stride");
    m_transition_fraction = m_config.get<double>("rmsd_mtd_transition_fraction");
    m_r_dep = m_config.get<double>("rmsd_mtd_r_dep");
    m_gap_guard = m_config.get<bool>("rmsd_mtd_gap_guard");
    m_rmsd_mtd_diag = m_config.get<bool>("rmsd_mtd_diag");
    if (m_r_dep < 0.0)
        m_r_dep = RMSDMTD::autoRdep(m_alpha_rmsd);
    m_vmin = RMSDMTD::vMin(m_k_rmsd, m_alpha_rmsd, m_r_dep);
    // Note: uses the pre-CG-scaling time step (m_dT here); CG timestep scaling + rmsd_mtd is not a target.
    m_deposit_stride_steps = std::max(1, static_cast<int>(std::llround(rmsd_mtd_deposit_stride_fs / m_dT)));
    if (m_rmsd_mtd_scheme != "legacy")
        m_mtd_steps = 1; // strided: evaluate the bias force every step; deposition is gated internally
    if (m_rmsd_mtd_scheme != "legacy") {
        if (m_config.has("rmsd_econv") || m_config.has("econv"))
            CurcumaLogger::warn("econv is deprecated and ignored under rmsd_mtd_scheme=strided; hill spacing is set by rmsd_mtd_r_dep (V_min).");
        if (m_config.has("rmsd_mtd_pace") || m_config.has("mtd_steps"))
            CurcumaLogger::warn("rmsd_mtd_pace/mtd_steps is deprecated and ignored under rmsd_mtd_scheme=strided; use rmsd_mtd_deposit_stride.");
    }
    m_wtmtd = m_config.get<bool>("wtmtd", false);  // Not in PARAM block - legacy
    m_rmsd_ref_file = m_config.get<std::string>("rmsd_mtd_ref_file");
    m_rmsd_fix_structure = m_config.get<bool>("rmsd_fix_structure", false);  // Not in PARAM block - legacy
    m_nocolvarfile = m_config.get<bool>("noCOLVARfile", false);  // Not in PARAM block - legacy
    m_nohillsfile = m_config.get<bool>("noHILSfile", false);  // Not in PARAM block - legacy

    m_rmsd_atoms = m_config.get<std::string>("rmsd_mtd_atoms");

    // Claude Generated (Jun 2026): ConfSearch robustness gates
    m_topo_check = m_config.get<bool>("topo_check", false);
    m_topo_check_interval = m_config.get<int>("topo_check_interval", 0);
    m_epot_abort = m_config.get<bool>("epot_abort", false);
    m_epot_abort_window = m_config.get<double>("epot_abort_window", 250.0);
    m_rmsd_mtd_target = m_config.get<double>("rmsd_mtd_target", 0.0);
    m_temp_abort = m_config.get<bool>("temp_abort", false);
    m_temp_abort_factor = m_config.get<double>("temp_abort_factor", 1.5);
    m_temp_abort_delta = m_config.get<double>("temp_abort_delta", 300.0);
    m_geometry_abort_factor = m_config.get<double>("geometry_abort_factor", 10.0);


    ParseExternalPotentials();

    // Claude Generated 2025: Output & Restart Parameters
    m_writerestart = m_config.get<int>("write_restart_frequency");
    m_respa = m_config.get<int>("respa", 1);  // Not in PARAM block - legacy
    m_dipole = m_config.get<bool>("dipole", false);  // Not in PARAM block - legacy
    m_scaling_json = m_config.get<std::string>("scaling_json", "none");  // Not in PARAM block - legacy

    m_writeXYZ = m_config.get<bool>("write_xyz");
    m_writeinit = m_config.get<bool>("write_initial_state");
    m_mtd = m_config.get<bool>("mtd");
    m_no_plumed_redirect = m_config.get<bool>("no_plumed_redirect");
    m_mtd_dT = m_config.get<int>("mtd_dT", -1);  // Not in PARAM block - legacy
    if (m_mtd_dT < 0) {
        m_eval_mtd = true;
    } else {
        m_eval_mtd = false;
    }
    m_initfile = m_config.get<std::string>("restart_file");
    m_norestart = m_config.get<bool>("no_restart");

    // Claude Generated (Nov 2025): CG-specific parameters
    m_cg_write_vtf = m_config.get<bool>("cg_write_vtf");
    bool cg_timestep_scaling_enabled = m_config.get<bool>("cg_timestep_scaling");
    double cg_timestep_factor_config = m_config.get<double>("cg_timestep_factor");

    // Override timestep factor if user disabled scaling
    if (!cg_timestep_scaling_enabled) {
        m_cg_timestep_factor = 1.0;
    } else {
        m_cg_timestep_factor = cg_timestep_factor_config;
    }

    // Claude Generated 2026: umbrella restraint on q = d(i,j) - d(i,k), parsed in Initialise()
    m_umbrella_q_spec = m_config.get<std::string>("umbrella_q");
    m_umbrella_q_frequency = std::max(1, m_config.get<int>("umbrella_q_frequency"));
    m_umbrella_cv_spec = m_config.get<std::string>("umbrella_cv"); // Claude Generated 2026
    m_umbrella_cv_frequency = std::max(1, m_config.get<int>("umbrella_cv_frequency"));

    // WP-S2 (May 2026): per-step diagnostics JSONL dump
    m_md_diagnostics = m_config.get<bool>("md_diagnostics");
    // WP-P1 (May 2026): per-phase wall-clock timing in the JSONL records
    m_md_diagnostics_timing = m_config.get<bool>("md_diagnostics_timing");
    // M1 (Nov 2026): per-step phase profile on stderr (diagnostic only, see simplemd.h)
    m_stepphase = std::getenv("CURCUMA_MD_STEPPHASE") != nullptr;

    // Claude Generated (Oct 2026): hydrogen-bond log, off unless asked for
    m_hb_log_frequency = m_config.get<int>("hb_log_frequency");
    m_hb_log_limit_kj = m_config.get<double>("hb_log_energy_limit");

    // Claude Generated 2025: RATTLE Parameters
    m_rm_COM = m_config.get<double>("remove_com_motion");
    m_compute_pressure = m_config.get<bool>("compute_pressure");  // Nov 2026 (N1); no effect without a cell
    // Nov 2026 (N2): barostat (type resolved and checked in setupBarostat(), after the energy set-up)
    m_barostat = m_config.get<std::string>("barostat");
    m_pressure0_bar = m_config.get<double>("pressure");
    m_tau_p = m_config.get<double>("tau_p");
    m_compressibility = m_config.get<double>("compressibility");
    m_pcoupl_interval = std::max(1, m_config.get<int>("pcoupl_interval"));
    int rattle = m_config.get<int>("rattle");
    // Claude Generated (Dec 2026): held atoms / held bond lengths, resolved in Initialise() (resolveHeld()).
    m_hold_atoms_spec = m_config.get<std::string>("hold_atoms");
    m_hold_bonds_spec = m_config.get<std::string>("hold_bonds");
    // The 1-2 tolerance is also used by held bonds without -rattle (Rattle() is then selected in Initialise()).
    m_rattle_tol_12 = m_config.get<double>("rattle_tol_12");
    m_rattle_tol_13 = m_config.get<double>("rattle_tol_13");

    m_rattle_maxiter = m_config.get<int>("rattle_max_iterations");
    m_rattle_dynamic_tol_iter = m_config.get<int>("rattle_dynamic_tol_iter", 100);  // Not in PARAM block - legacy
    m_rattle_max = m_config.get<double>("rattle_max", 10.0);  // Not in PARAM block - legacy
    m_rattle_min = m_config.get<double>("rattle_min", 1e-4);  // Not in PARAM block - legacy

    m_rattle_dynamic_tol = m_config.get<bool>("rattle_dynamic_tol", false);  // Not in PARAM block - legacy

    // Claude Generated (Jun 2026): mode 2 (constrain X-H only) was documented (PARAM: 0:off,1:on,
    // 2:H-only) and handled by InitConstrainedBonds (m_rattle==2 path), but this activation gate
    // only fired for ==1, so -rattle 2 silently ran plain Verlet with 0 constraints. Activate the
    // RATTLE integrator for both modes.
    if (rattle == 1 || rattle == 2) {
        Integrator = [=]() {
            this->Rattle();
        };
        m_rattle_tol_12 = m_config.get<double>("rattle_tol_12");
        m_rattle_tol_13 = m_config.get<double>("rattle_tol_13");

        m_rattle_12 = m_config.get<bool>("rattle_12");
        m_rattle_13 = m_config.get<bool>("rattle_13");

        m_rattle = m_config.get<int>("rattle");
        if (m_verbosity >= 1) {
            CurcumaLogger::raw("Using rattle to constrain bonds!");
            if (m_rattle_12)
                CurcumaLogger::raw("Using rattle to constrain 1,2 distances!");
            if (m_rattle_13)
                CurcumaLogger::raw("Using rattle to constrain 1,3 distances between two bonds!");
        }

    } else {
        Integrator = [=]() {
            this->Verlet();
        };
    }

    // Claude Generated 2025: Energy Calculator Selection
    if (m_config.get<bool>("cleanenergy", false)) {  // Not in PARAM block - legacy
        Energy = [=]() -> double {
            return this->CleanEnergy();
        };
        if (m_verbosity >= 1)
            CurcumaLogger::raw("Energy Calculator will be set up for each step! Single steps are slower, but more reliable. Recommended for the combination of GFN2 and solvation.");
    } else {
        Energy = [=]() -> double {
            return this->FastEnergy();
        };
        if (m_verbosity >= 1)
            CurcumaLogger::raw("Energy Calculator will NOT be set up for each step! Fast energy calculation! This is the default way and should not be changed unless the energy and gradient calculation are unstable (happens with GFN2 and solvation).");
    }

    // Claude Generated 2025: Wall Potential Parameters - Enum-based selection
    std::string wall_geom_str = m_config.get<std::string>("wall_type");
    std::string wall_pot_str = m_config.get<std::string>("wall_potential");

    auto geom_it = wall_geometry_map.find(wall_geom_str);
    auto pot_it = wall_potential_map.find(wall_pot_str);

    WallGeometry wall_geom = (geom_it != wall_geometry_map.end()) ? geom_it->second : WallGeometry::None;
    WallPotentialType wall_pot = (pot_it != wall_potential_map.end()) ? pot_it->second : WallPotentialType::Harmonic;

    if (wall_geom == WallGeometry::Spheric) {
        switch (wall_pot) {
            case WallPotentialType::LogFermi:
                m_wall_type = 1;
                WallPotential = [=]() -> double {
                    this->m_wall_potential = this->ApplySphericLogFermiWalls();
                    return m_wall_potential;
                };
                break;
            case WallPotentialType::Harmonic:
                m_wall_type = 1;
                WallPotential = [=]() -> double {
                    this->m_wall_potential = this->ApplySphericHarmonicWalls();
                    return m_wall_potential;
                };
                break;
            case WallPotentialType::Periodic:
                // No potential: wrapIntoContainer() relocates escaping molecules
                // after the integration step instead of pushing them back.
                m_wall_type = 1;
                m_wall_wrap = true;
                WallPotential = [=]() -> double { return 0.0; };
                break;
        }
        if (m_verbosity >= 1)
            CurcumaLogger::raw(m_wall_wrap ? "Setting up spherical periodic container"
                                           : "Setting up spherical potential");

    } else if (wall_geom == WallGeometry::Rect) {
        switch (wall_pot) {
            case WallPotentialType::LogFermi:
                m_wall_type = 2;
                WallPotential = [=]() -> double {
                    this->m_wall_potential = this->ApplyRectLogFermiWalls();
                    return m_wall_potential;
                };
                break;
            case WallPotentialType::Harmonic:
                m_wall_type = 2;
                WallPotential = [=]() -> double {
                    this->m_wall_potential = this->ApplyRectHarmonicWalls();
                    return m_wall_potential;
                };
                break;
            case WallPotentialType::Periodic:
                m_wall_type = 2;
                m_wall_wrap = true;
                WallPotential = [=]() -> double { return 0.0; };
                break;
        }
        if (m_verbosity >= 1)
            CurcumaLogger::raw(m_wall_wrap ? "Setting up rectangular periodic container"
                               : "Setting up rectangular potential");
    } else {
        WallPotential = [=]() -> double {
            return 0;
        };
    }
    m_rm_COM_step = static_cast<int>(m_rm_COM / m_dT);
    } catch (const std::exception& e) {
        std::cerr << "[SimpleMD] FATAL: Parameter conversion error: " << e.what() << std::endl;
        std::cerr << "[SimpleMD] Please check your configuration parameters for type mismatches." << std::endl;
        std::cerr << "[SimpleMD] Config dump: " << m_config.exportConfig().dump(2) << std::endl;
        throw;
    }
}

// Claude Generated 2025: Use ParameterRegistry for automatic help generation

/* Claude Generated (Oct 2026): the configuration handed to EnergyCalculator, built from the
 * controller only (no MD state), so LoadControlJson can read gfnff options (topology_mode) from
 * exactly the view the energy method will see. Body moved verbatim from Initialise(). */
json SimpleMD::BuildEnergyCalculatorConfig() const
{
    // Claude Generated (October 2025 - FIXED): Use controller["simplemd"] like CurcumaOpt uses controller["opt"]
    // Also merge in global parameters and defaults from ParameterRegistry
    json ec_config = m_controller.contains("simplemd") && m_controller["simplemd"].is_object()
        ? m_controller["simplemd"]
        : json::object();

    // Forward flat user parameters from controller to energy calculator config.
    // ConfSearch and other callers may pass parameters at the top level rather
    // than nested inside controller["simplemd"]. Without this forwarding, keys
    // like "gpu" or "charge" are silently dropped.
    for (auto& [key, value] : m_controller.items()) {
        if (key == "simplemd" || key == "global")
            continue;
        // Objects used to be skipped wholesale, which silently dropped every method
        // sub-scope -- '-gfnff.solvent', '-eeq_solver.*', '-deltaml.*' never reached the
        // energy calculator from a dynamics run, while the identical flag worked from
        // '-sp'. Forward the scopes the calculator actually consumes; other objects
        // (other capabilities' blocks) stay out. Claude Generated (July 2026).
        if (value.is_object() && !EnergyCalculator::isMethodScope(key))
            continue;
        if (!ec_config.contains(key) || ec_config[key].is_null()) {
            ec_config[key] = value;
        }
    }

    // Merge global parameters as fallback
    if (m_controller.contains("global") && m_controller["global"].is_object()) {
        for (auto& [key, value] : m_controller["global"].items()) {
            if (!ec_config.contains(key)) {
                ec_config[key] = value;
            }
        }
    }

    // WP-S/CLI-routing (May 2026): forward method-specific sub-scopes (gfnff, eeq_solver,
    // tblite, xtb, ...) routed by CLI2Json::findOwnerModules. Without this the GFNFF
    // constructor never sees flat flags like -static_all true or -eeq_distance_cutoff_auto
    // true that the registry routed into controller["gfnff"]. Mirrors the
    // EnergyCalculator::reattachMethodScopes fix used by the opt/sp path (WP6).
    for (const auto& scope : MethodFactory::methodParameterScopes()) {
        if (m_controller.contains(scope) && m_controller[scope].is_object()
            && !ec_config.contains(scope)) {
            ec_config[scope] = m_controller[scope];
        }
    }

    // Ensure critical parameters exist with defaults from ParameterRegistry
    json defaults = ParameterRegistry::getInstance().getDefaultJson("energycalculator");
    for (auto& [key, value] : defaults.items()) {
        if (!ec_config.contains(key) || ec_config[key].is_null()) {
            ec_config[key] = value;
        }
    }
    return ec_config;
}

/* Claude Generated (Oct 2026): topology_mode as GFNFF::GFNFF resolves it - keys under
 * ec_config["gfnff"] override flat keys, and an unset mode is the GFN-FF default "constant"
 * ("default" is its alias). */
std::string SimpleMD::GfnffTopologyMode(const json& ec_config)
{
    std::string mode = "constant";
    if (ec_config.contains("topology_mode") && ec_config["topology_mode"].is_string())
        mode = ec_config["topology_mode"].get<std::string>();
    if (ec_config.contains("gfnff") && ec_config["gfnff"].is_object()
        && ec_config["gfnff"].contains("topology_mode") && ec_config["gfnff"]["topology_mode"].is_string())
        mode = ec_config["gfnff"]["topology_mode"].get<std::string>();
    if (mode == "default")
        mode = "constant";
    return mode;
}

/* Claude Generated (Oct 2026): the highest temperature this run is asked to reach - target
 * temperature, initial temperature, every target of an enabled global schedule and every
 * thermal region (its temperature and the targets of its schedule). Used to pick the
 * revgfnff react time-step cap; it is a static bound, not the instantaneous temperature. */
double SimpleMD::ReferenceTemperature() const
{
    double T_ref = std::max(m_T0, m_T_init);
    if (m_global_ramp.enabled)
        for (const auto& seg : m_global_ramp.schedule)
            T_ref = std::max(T_ref, seg.target);
    for (const auto& reg : m_thermal_regions) {
        T_ref = std::max(T_ref, reg.T0);
        if (reg.ramp.enabled)
            for (const auto& seg : reg.ramp.schedule)
                T_ref = std::max(T_ref, seg.target);
    }
    return T_ref;
}

/* Claude Generated (Oct 2026, operator decision "option B"): time-step cap for -method revgfnff.
 * Only topology_mode react is capped; constant (the revgfnff default) integrates like plain gfnff.
 * The cap depends on the reference temperature: rev_dt_cap (0.125 fs) up to
 * rev_dt_cap_hot_threshold (1000 K), rev_dt_cap_hot (0.03125 fs) above. Basis: the dtcap campaign
 * (test_cases/revgfnff_gradient_defects/dtcap/REPORT.md, NVE drift <= max(3 S(0.03125), 2e-5 Eh/ps),
 * n=3-6 per cell, <= 24 atoms; docs/REV_GFNFF_STAGE1.md). rev_dt_cap 0 disables both caps; a
 * requested step at or below the cap is kept. The warning is printed in Initialise() once the
 * logger verbosity is set. */
void SimpleMD::ApplyRevTimeStepCap()
{
    m_rev_dt_requested = 0.0;
    m_rev_dt_Tref = 0.0;
    if (m_method != "revgfnff" && m_method != "gfnff-rev")
        return;
    if (GfnffTopologyMode(BuildEnergyCalculatorConfig()) != "react")
        return;
    const double cap_cold = m_config.get<double>("rev_dt_cap");
    if (cap_cold <= 0.0)
        return;
    m_rev_dt_Tref = ReferenceTemperature();
    const double cap = m_rev_dt_Tref > m_config.get<double>("rev_dt_cap_hot_threshold")
        ? m_config.get<double>("rev_dt_cap_hot")
        : cap_cold;
    if (cap > 0.0 && m_dT > cap) {
        m_rev_dt_requested = m_dT;
        m_dT = cap;
    }
}

void SimpleMD::printHelp() const
{
    ParameterRegistry::getInstance().printHelp("simplemd");

    std::cout << "\nExample usage:\n"
              << "  curcuma -md input.xyz -max_time 10000 -temperature 300 -thermostat csvr\n"
              << "  curcuma -md input.xyz -method gfn2 -wall_type spheric -wall_radius 10.0\n"
              << "  curcuma -md input.xyz -rmsd_mtd true -rmsd_mtd_k 0.01 -rmsd_mtd_ref_file refs.xyz\n\n"
              << "Usage Tips:\n"
              << "- For stable dynamics, use time_step " SYM_LE " 1.0 fs\n"
              << "- The Berendsen thermostat is efficient but doesn't sample canonical ensemble\n"
              << "- For proper NVT sampling, use CSVR or Nosé-Hoover thermostats\n"
              << "- RATTLE constraints allow larger timesteps for bonds involving H atoms\n"
              << "- Wall potentials prevent molecules from drifting too far\n"
              << "- RMSD-MTD biases the simulation away from known reference structures;\n"
              << "  use -rmsd_mtd true with -rmsd_mtd_ref_file <file> to explore new conformers.\n"
              << "- See 'curcuma -help-module simplemd' for all RMSD-MTD parameters.\n"
              << std::endl;
}

bool SimpleMD::Initialise()
{
    checkHelp();
    // Claude Generated 2026: Create .snapshots subdirectory inside BMT for JSON restarts,
    // but keep m_output_dir pointing at BMT root so trajectory files land there.
    // NOTE: With BMT default-on, OutputDir() is always set. The legacy CWD path (empty OutputDir)
    // is preserved for -no_bmt / -bmt false usage but is effectively unreachable in default config.
    if (OutputDir().empty()) {
        // Legacy path: no BMT directory, snapshots go to basename.snapshots/ in CWD
        setOutputDir(Basename() + ".snapshots");
    } else {
        // BMT is active: m_output_dir stays as BMT root, create snapshots subdirectory separately
        m_snapshots_dir = outputPath(Basename() + ".snapshots");
        ensureOutputDir();  // already ensured by setOutputDir, but ensure snapshots subdir too
#ifdef C17
#ifndef _WIN32
        std::filesystem::create_directories(m_snapshots_dir);
#endif
#endif
    }

    // Claude Generated 2026: Create .plumed_files subdirectory inside BMT for PLUMED output
    if (m_mtd && !m_no_plumed_redirect && !OutputDir().empty()) {
        m_plumed_dir = outputPath(Basename() + ".plumed_files");
#ifdef C17
#ifndef _WIN32
        std::filesystem::create_directories(m_plumed_dir);
#endif
#endif
    }

    m_natoms = m_molecule.AtomCount();
    if(m_natoms == 0)
        return false;

    m_atomtype = std::vector<int>(m_natoms, 0);

    m_eigen_geometry = Eigen::MatrixXd::Zero(m_natoms, 3);
    m_eigen_geometry_old = Eigen::MatrixXd::Zero(m_natoms, 3);
    m_eigen_gradient = Eigen::MatrixXd::Zero(m_natoms, 3);
    /* Claude Generated (Sep 2026): Atomauswahl und ggf. Zielwert des Gyrationsradius-Bias. Der
     * Vorgabewert -1 leitet das Ziel aus der Startstruktur ab (5 % Kontraktion), damit der Term
     * ohne Kenntnis einer Referenzstruktur benutzbar ist. */
    if (m_gyration_bias) {
        m_gyration_indices.clear();
        for (int i = 0; i < m_natoms; ++i)
            if (!m_gyration_heavy_only || m_molecule.Atom(i).first != 1)
                m_gyration_indices.push_back(i);
    }
    /* Claude Generated (Sep 2026): Rg flooding works on the heavy atoms only and starts every run
     * fresh -- its hills are this trajectory's memory, the search-wide memory arrives through
     * rg_flood_seed_hills. */
    if (!m_distance_restraints.empty() && m_verbosity >= 1)
        CurcumaLogger::result_fmt("SimpleMD: {} harmonic distance restraint(s) act during the dynamics",
            static_cast<int>(m_distance_restraints.size()));
    if (m_rg_flood) {
        m_rg_indices.clear();
        for (int i = 0; i < m_natoms; ++i)
            if (m_molecule.Atom(i).first != 1)
                m_rg_indices.push_back(i);
        m_rg_hill_pos.clear();
        m_rg_hill_w.clear();
        m_rg_warmup.clear();
        m_rg_flood_armed = false;
        m_rg_flood_deposits = 0;
        m_rg_flood_last_deposit_step = -1;
        m_rg_seen_min = 1e9;
        m_rg_seen_max = 0.0;
    }
    m_eigen_gradient_old = Eigen::MatrixXd::Zero(m_natoms, 3);
    m_eigen_velocities = Eigen::MatrixXd::Zero(m_natoms, 3);

    m_eigen_masses = Eigen::VectorXd::Zero(3*m_natoms);
    m_eigen_inv_masses = Eigen::VectorXd::Zero(3*m_natoms);

    if (m_seed == -1) {
        const auto start = std::chrono::high_resolution_clock::now();
        m_seed = std::chrono::duration_cast<std::chrono::seconds>(start.time_since_epoch()).count();
    } else if (m_seed == 0)
        m_seed = m_natoms * m_T0;
    if (m_verbosity >= 1)
        CurcumaLogger::raw("Random seed is ", m_seed);
    const int seed_before_restart = m_seed; // F-MD: the resolved CLI/default seed, see after the restart load
    // Claude Generated (Sep 2026): the engine that was seeded here was a function-local static
    // nothing else ever used -- every stochastic site had its own, unseeded one. m_rng replaces
    // all of them and is seeded in seedRandomEngine() once the geometry is in place.

    if (m_initfile != "none") {
        json md;
        std::ifstream restart_file(m_initfile);
        try {
            restart_file >> md;
        } catch ([[maybe_unused]] nlohmann::json::type_error& e) {
            throw 404;
        } catch ([[maybe_unused]] nlohmann::json::parse_error& e) {
            throw 404;
        }
        // Claude Generated (Nov 2026, D1): the files curcuma writes (<basename>.final.json,
        // <basename>_step_N.json) wrap the state in {"MD": {...}}, as the automatic restart
        // (LoadRestartInformation() below) expects. Passed through -restart_file, the wrapped
        // object failed the "method" check and the run silently started fresh.
        const std::string key = MethodName()[0];
        if (md.contains(key) && md[key].is_object())
            LoadRestartInformation(md[key]);
        else
            LoadRestartInformation(md);

    } else if (!m_restart && !m_norestart)
        LoadRestartInformation();

    // Claude Generated (Nov 2026, F-MD): LoadRestartInformation() takes "seed" from the file. An explicit -seed
    // wins over it (a repetition of a restart with another realisation of the thermostat noise); without -seed
    // the file's seed stays; a file without "seed" keeps the CLI/default one. The engine itself is seeded
    // below, where a fresh run calls InitVelocities() (before Nov 2026 it was not seeded at all after a restart:
    // every repetition drew the same default-constructed mt19937 sequence, whatever -seed said).
    if (m_restart && m_seed_user_set && m_seed != seed_before_restart) {
        if (m_verbosity >= 1)
            CurcumaLogger::raw("Restart: seed ", m_seed, " of the restart file replaced by -seed ", seed_before_restart);
        m_seed = seed_before_restart;
    }

    if (m_molecule.AtomCount() == 0)
        return false;

    // Claude Generated (Oct 2025): Detect CG system and PBC for optimization
    m_is_cg_system = m_molecule.isCGSystem();
    m_has_pbc = m_molecule.hasPBC();
    std::vector<int> cg_atoms = m_molecule.getCGAtoms();
    m_cg_atom_count = cg_atoms.size();

    // CG systems can use larger timesteps (10x typical atomic MD)
    if (m_is_cg_system && m_cg_atom_count == m_natoms) {
        m_cg_timestep_factor = 10.0;
        int verbosity = m_config.get<int>("verbosity", 0);
        if (verbosity >= 1) {
            CurcumaLogger::success("Pure CG system detected with "
                                  + std::to_string(m_cg_atom_count) + " CG particles");
            CurcumaLogger::info("Timestep factor: " + std::to_string(m_cg_timestep_factor) + "x");
        }
        // Apply timestep scaling after detection
        if (m_cg_timestep_factor > 1.0) {
            double orig_dt = m_dT;
            m_dT *= m_cg_timestep_factor;
            int verbosity_ts = m_config.get<int>("verbosity", 0);
            if (verbosity_ts >= 1) {
                CurcumaLogger::success("CG timestep scaling applied: "
                                      + std::to_string(orig_dt) + " fs -> "
                                      + std::to_string(m_dT) + " fs");
            }
        }
    }

    if (m_has_pbc) {
        int verbosity = m_config.get<int>("verbosity", 0);
        if (verbosity >= 2) {
            Eigen::Matrix3d cell = m_molecule.getUnitCell();
            if (!cell.isDiagonal()) {  // Claude Generated (Dec 2026, triclinic stage 5): a skewed cell has no "box"
                const std::vector<double> p = PBCUtils::getLatticeParameters(cell);
                CurcumaLogger::param("Periodic Boundary Conditions",
                    fmt::format("enabled (cell: a b c = {:.6f} {:.6f} {:.6f} A, alpha beta gamma = {:.6f} {:.6f} {:.6f} deg)",
                        p[0], p[1], p[2], p[3], p[4], p[5]));
            } else
            CurcumaLogger::param("Periodic Boundary Conditions",
                               "enabled (box: " + std::to_string(cell(0,0)) + " x " +
                               std::to_string(cell(1,1)) + " x " +
                               std::to_string(cell(2,2)) + " Å" SYM_CUBE ")");
        }
    }

    // Claude Generated (Nov 2025): Initialize orientational dynamics infrastructure
    if (m_is_cg_system) {
        m_cg_orientations.resize(m_natoms, Eigen::Vector3d(1.0, 0.0, 0.0)); // Default: x-axis
        m_cg_angular_velocities.resize(m_natoms, Eigen::Vector3d::Zero());

        // Future Phase 6: Load orientations from VTF/JSON if ellipsoids detected
        // For now, spheres don't need orientation tracking (m_cg_enable_rotation = false)
        m_cg_enable_rotation = false;

        int verbosity = m_config.get<int>("verbosity", 0);
        if (verbosity >= 2) {
            CurcumaLogger::info("Orientational dynamics infrastructure initialized (spheres mode)");
        }
    }

    if (!m_restart) {
        std::ofstream result_file;
        result_file.open(outputPath(Basename() + ".trj.xyz"));
        result_file.close();
    }

    if (m_seed == -1) {
        const auto start = std::chrono::high_resolution_clock::now();
        m_seed = std::chrono::duration_cast<std::chrono::seconds>(start.time_since_epoch()).count();
    } else if (m_seed == 0)
        m_seed = m_T0 * m_natoms;
    if (m_verbosity >= 1)
        CurcumaLogger::raw("Random seed is ", m_seed);
    // Claude Generated (Sep 2026): m_rng is seeded in seedRandomEngine() (geometry-dependent),
    // called from InitVelocities. This second block only resolves the -1/0 sentinels.


    m_start_fragments = m_molecule.GetFragments();
    m_start_fragment_count = static_cast<int>(m_start_fragments.size());  // Claude Generated (Jun 2026): topo-check reference
    /* Claude Generated (Aug 2026): the walker index for the provenance of a deposit. ConfSearch gives
     * every MD run a basename ending in ".tN"; N is the walker. Read HERE and not in
     * LoadControlJson: the basename is overridden by MDThread after the constructor has run. */
    {
        const std::string base = Basename();
        const std::size_t pos = base.rfind(".t");
        if (pos != std::string::npos) {
            try { m_walker_id = std::stoi(base.substr(pos + 2)); } catch (...) { m_walker_id = -1; }
        }
    }
    // Claude Generated (Aug 2026): yardstick for the geometry sanity abort, see m_geometry_abort_factor.
    {
        const Geometry start_geometry = m_molecule.getGeometry();
        m_start_extent = (start_geometry.rows() > 0)
            ? (start_geometry.colwise().maxCoeff() - start_geometry.colwise().minCoeff()).maxCoeff()
            : 0.0;
    }
    m_scaling_vector_linear = std::vector<double>(m_natoms, 1);
    m_scaling_vector_nonlinear = std::vector<double>(m_natoms, 1);
    if (m_scaling_json != "none") {
        json scaling;
        std::ifstream file(m_scaling_json);
        try {
            file >> scaling;
        } catch ([[maybe_unused]] nlohmann::json::type_error& e) {
            throw 404;
        } catch ([[maybe_unused]] nlohmann::json::parse_error& e) {
            throw 404;
        }
        std::string scaling_vector_linear, scaling_vector_nonlinear;
        try {
            scaling_vector_linear = scaling["scaling_vector_linear"];
            scaling_vector_nonlinear = scaling["scaling_vector_nonlinear"];
        } catch ([[maybe_unused]] json::type_error& e) {
        }
        if (!scaling_vector_linear.empty()) {
            m_scaling_vector_linear = Tools::String2DoubleVec(scaling_vector_linear, "|");
        }
        if (!scaling_vector_nonlinear.empty()) {
            m_scaling_vector_nonlinear = Tools::String2DoubleVec(scaling_vector_nonlinear, "|");
        }
    }

    m_molecule.setCharge(0);
    if (!m_nocenter) {
        if (m_verbosity >= 1)
            CurcumaLogger::raw("Move stucture to the origin ... ");
        m_molecule.Center(m_COM);
    } else if (m_verbosity >= 1)
        CurcumaLogger::raw("Move stucture NOT to the origin ... ");
    if (!m_restart) {
        m_eigen_geometry = Eigen::MatrixXd::Zero(m_natoms, 3);
        m_eigen_velocities = Eigen::MatrixXd::Zero(m_natoms, 3);
        m_currentStep = 0;
    }
    /* */
    m_rt_geom_1 = std::vector<double>(3 * m_natoms, 0);
    m_rt_geom_2 = std::vector<double>(3 * m_natoms, 0);
    m_rt_velo = std::vector<double>(3 * m_natoms, 0);
    /* */

    m_virial = std::vector<double>(3 * m_natoms, 0);
    if(m_opt)
    {
        // Claude Generated (Apr 2026): Use unified optimizer instead of legacy CurcumaOpt
        json opt_config;
        opt_config["method"] = m_method;
        opt_config["write_trajectory"] = false;

        EnergyCalculator energy_calc(m_method, m_defaults);
        auto result = Optimization::OptimizationDispatcher::optimizeStructure(
            &m_molecule, Optimization::OptimizerType::LBFGSPP, &energy_calc, opt_config);

        if (result.success) {
            m_molecule.setGeometry(result.final_molecule.getGeometry());
        }
        m_molecule.appendXYZFile(outputPath(Basename() + ".opt.xyz"));
    }
    double mass = 0;
    for (int i = 0; i < m_natoms; ++i) {
        m_atomtype[i] = m_molecule.Atom(i).first;
        if (!m_restart) {
            Position pos = m_molecule.Atom(i).second;
            m_eigen_geometry.data()[3 * i + 0] = pos(0);
            m_eigen_geometry.data()[3 * i + 1] = pos(1);
            m_eigen_geometry.data()[3 * i + 2] = pos(2);
            /*
            m_eigen_geometry(i, 0) = pos(0) / 1;
            m_eigen_geometry(i, 1) = pos(1) / 1;
            m_eigen_geometry(i, 2) = pos(2) / 1;
            */
        }
        if (m_atomtype[i] == 1) {
            m_eigen_masses.data()[3 * i + 0] = Elements::AtomicMass[m_atomtype[i]] * m_hmass;
            m_eigen_masses.data()[3 * i + 1] = Elements::AtomicMass[m_atomtype[i]] * m_hmass;
            m_eigen_masses.data()[3 * i + 2] = Elements::AtomicMass[m_atomtype[i]] * m_hmass;

            m_eigen_masses(3*i) = Elements::AtomicMass[m_atomtype[i]] * m_hmass;
            m_eigen_masses(3*i+1) = Elements::AtomicMass[m_atomtype[i]] * m_hmass;
            m_eigen_masses(3*i+2) = Elements::AtomicMass[m_atomtype[i]] * m_hmass;

            m_eigen_inv_masses(3*i) = 1 / (Elements::AtomicMass[m_atomtype[i]] * m_hmass);
            m_eigen_inv_masses(3*i + 1) = 1 / (Elements::AtomicMass[m_atomtype[i]] * m_hmass);
            m_eigen_inv_masses(3*i + 2) = 1 / (Elements::AtomicMass[m_atomtype[i]] * m_hmass);  

            mass += Elements::AtomicMass[m_atomtype[i]] * m_hmass;

            m_eigen_inv_masses.data()[3 * i + 0] = 1 / m_eigen_masses.data()[3 * i + 0];
            m_eigen_inv_masses.data()[3 * i + 1] = 1 / m_eigen_masses.data()[3 * i + 1];
            m_eigen_inv_masses.data()[3 * i + 2] = 1 / m_eigen_masses.data()[3 * i + 2];
        } else {
            m_eigen_masses.data()[3 * i + 0] = Elements::AtomicMass[m_atomtype[i]];
            m_eigen_masses.data()[3 * i + 1] = Elements::AtomicMass[m_atomtype[i]];
            m_eigen_masses.data()[3 * i + 2] = Elements::AtomicMass[m_atomtype[i]];
            mass += Elements::AtomicMass[m_atomtype[i]];

            m_eigen_inv_masses.data()[3 * i + 0] = 1 / m_eigen_masses.data()[3 * i + 0];
            m_eigen_inv_masses.data()[3 * i + 1] = 1 / m_eigen_masses.data()[3 * i + 1];
            m_eigen_inv_masses.data()[3 * i + 2] = 1 / m_eigen_masses.data()[3 * i + 2];

            m_eigen_masses(3*i) = Elements::AtomicMass[m_atomtype[i]];
            m_eigen_masses(3*i+1) = Elements::AtomicMass[m_atomtype[i]];
            m_eigen_masses(3*i+2) = Elements::AtomicMass[m_atomtype[i]];

            m_eigen_inv_masses(3*i) = 1 / (Elements::AtomicMass[m_atomtype[i]]);
            m_eigen_inv_masses(3*i + 1) = 1 / (Elements::AtomicMass[m_atomtype[i]]);
            m_eigen_inv_masses(3*i + 2) = 1 / (Elements::AtomicMass[m_atomtype[i]]);    
        }
    }
    m_molecule.setCharge(m_charge);
    m_molecule.setSpin(m_spin);
    // Claude Generated (Dec 2026): held atoms (inverse mass 0) and held bond lengths, before the
    // integrator, the DOF count and the initial velocities are set up.
    m_free_inv_masses = m_eigen_inv_masses; // Claude Generated (Dec 2026): restored by changeHolds() on release
    if (!resolveHeld())
        return false;
    // Claude Generated (October 2025 - FIXED, Oct 2026 moved into BuildEnergyCalculatorConfig so that
    // LoadControlJson reads topology_mode from the same view the energy method gets)
    json ec_config = BuildEnergyCalculatorConfig();

    // Claude Generated (June 2026): Pass output_dir for BMT-aware .topo.json routing
    if (!OutputDir().empty()) {
        ec_config["output_dir"] = OutputDir();
    }

    // Claude Generated (Nov 2026): SCC extrapolation (ASPC) is the default for MD with native GFN1/GFN2, as it
    // already is for ConfSearch children (confsearch.cpp). An MD is a smooth geometry series: ASPC takes the
    // iterations per step from about 9.9 to 7.8 on `complex` (231 atoms) and leaves the converged fixpoint
    // unchanged; docs/SQM_SCF_EXTRAPOLATION.md has the NVE drift check. The global default stays 'none' (-sp has no
    // history). An explicit -scf_extrapolation / -xtb.scf_extrapolation (also 'none') wins.
    if ((m_method == "gfn2" || m_method == "gfn1")
        && !ec_config.contains("scf_extrapolation")
        && !(ec_config.contains("xtb") && ec_config["xtb"].is_object() && ec_config["xtb"].contains("scf_extrapolation")))
        ec_config["xtb"]["scf_extrapolation"] = "aspc";

    // RATTLE builds its constraint list once at initialisation and cannot follow a
    // bond topology that changes during the run: refuse the combination with the
    // GFN-FF react topology mode instead of constraining bonds that no longer exist.
    // Claude Generated (Sep 2026).
    {
        // Claude Generated (Dec 2026): remembered for changeHolds() (held bonds added during the run)
        std::string topology_mode = ec_config.value("topology_mode", std::string("auto"));
        if (ec_config.contains("gfnff") && ec_config["gfnff"].is_object())
            topology_mode = ec_config["gfnff"].value("topology_mode", topology_mode);
        m_topology_react = topology_mode == "react";
    }
    if (m_config.get<int>("rattle") != 0 || !m_listed_bonds.empty()) {
        std::string topology_mode = ec_config.value("topology_mode", std::string("auto"));
        if (ec_config.contains("gfnff") && ec_config["gfnff"].is_object())
            topology_mode = ec_config["gfnff"].value("topology_mode", topology_mode);
        if (topology_mode == "react") {
            CurcumaLogger::error(m_listed_bonds.empty()
                    ? "SimpleMD: rattle is not available with gfnff topology_mode=react "
                      "(constraints are frozen at initialisation); set -md.rattle 0."
                    : "SimpleMD: hold_bonds is not available with gfnff topology_mode=react "
                      "(a held bond is a RATTLE constraint, frozen at initialisation, while react changes "
                      "the bond topology); use topology_mode auto or constant.");
            return false;
        }
    }

    m_interface = new EnergyCalculator(m_method, ec_config, Basename());
    m_react_formed = m_react_broken = m_react_rebuilds = 0; // Claude Generated (Sep 2026)
    m_react_dejump_kj.clear();
    // Fail loud (Sep 2026): an unknown/unavailable method used to leave a calculator without a
    // backend and the first FastEnergy() call segfaulted. Abort the setup with the reason.
    if (m_interface->Error()) {
        CurcumaLogger::error("MD setup failed: " + m_interface->ErrorMessage());
        return false;
    }

    m_interface->setMolecule(m_molecule.getMolInfo());
    if (m_interface->Error()) {
        CurcumaLogger::error("MD setup failed while setting the molecule: " + m_interface->ErrorMessage());
        return false;
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A6b): asked once, here, after setMolecule(): a GPU
    // GFN-FF with a cell has been replaced by the CPU method by now. Read by InitialiseWalls(), the DOF count
    // (InitConstrainedBonds), applyPeriodicBoundaryConditions() and RemoveRotation().
    m_periodic_energy = m_has_pbc && m_interface->hasPeriodicEnergy();
    // Claude Generated (Dec 2026, triclinic stage 5): MD, pressure and the isotropic barostats run in skewed GFN-FF cells
    // (CPU and the CUDA hybrid). The engine works in the reduced cell A_red = A_user M; GFNFF::updateCell keeps M under
    // isotropic scaling (no re-reduction mid-run: the PME mesh basis would change). Atoms, wrap, trajectory and restart use
    // the user cell (fractional wrap of whole fragments, PBCUtils::wrapFragmentsIntoCell). The rectangular wall container
    // is axis-aligned and cannot describe a skewed cell: refused (docs/GFNFF_TRICLINIC.md, stage 5).
    m_skewed_cell = m_has_pbc && m_interface->hasSkewedGfnffCell();
    if (m_skewed_cell && m_wall_type == 2) {
        CurcumaLogger::error("wall_type rect (also wall_potential pbc) is not available with a skewed (non-orthorhombic) unit cell: "
                             "the container is axis-aligned; drop the wall, the periodic energy wraps by the cell");
        return false;
    }
    if (m_skewed_cell && m_verbosity >= 1)
        CurcumaLogger::info("MD in a skewed periodic cell (GFN-FF works in the reduced cell; trajectory and restart carry the input cell)");
    // Energy-method-setup boundary (Claude Generated, Jun 2026): EnergyCalculator construction +
    // setMolecule (e.g. GFN-FF parameter generation) leaves the global CurcumaLogger verbosity
    // clamped to 0 (it captures/restores around an already-clamped level), so the remaining setup
    // output below — notably the RATTLE report in InitConstrainedBonds — was silently dropped. The
    // CurcumaMethod base RAII can't help (EnergyCalculator is not a CurcumaMethod), so re-assert our
    // level here. (A deeper fix would stop the EnergyCalculator setup path leaking 0 in the first
    // place.)
    CurcumaLogger::set_verbosity(m_verbosity);
    if (m_rev_dt_requested > 0.0) { // plain print: the per-thread logger level may still be 0 here (Known Issue #31)
        fmt::print("WARNING {} topology_mode=react: reference temperature {:.1f} K, requested time step {:.5f} fs exceeds "
                   "the react time-step cap; running with {:.5f} fs (-md.rev_dt_cap 0 keeps the requested step)\n",
            m_method, m_rev_dt_Tref, m_rev_dt_requested, m_dT);
        fmt::print("NOTE revgfnff react: measured caps are 0.125 fs up to ~1000 K and 0.03125 fs above "
                   "(NVE, <= 24 atoms, n=3-6); events at high temperature may need smaller steps "
                   "(docs/REV_GFNFF_STAGE1.md)\n");
    }
    // Claude Generated (Sep 2026): the per-thread override (llm-core WP4) shadows the
    // process default, so the re-assert above is only effective on the thread level.
    // A nested silent helper constructed during setup leaves the thread level at 0
    // otherwise, and every level-1 message of this run (REACT events included) is lost.
    CurcumaLogger::set_thread_verbosity(m_verbosity);
    // Claude Generated (Sep 2026): rev-gfnff react MD, time-step advisory. Under the conserving
    // valence share a topology transition is blended over a fixed window in the bond ORDER; the
    // bo3 switch is steepest for the smallest covalent sum, so for an H-H pair that window is only
    // ~0.09 A wide in DISTANCE - about two MD steps for a hot hydrogen. One step then carries the
    // whole corner gap as a large but SMOOTH spike (no discontinuity: halving dt removes it, the
    // static potential along the same path changes by +5.9 kJ/mol where the MD jumps by +393).
    // Measured, WORK_STATUS package 7 / docs/REV_GFNFF_STAGE3A.md 2.1. This is an operating
    // recommendation only - the default time step is deliberately NOT changed here.
    // The condition is the share form alone; the well form (rev_well_form) is not the mechanism.
    //
    // RE-DERIVED IN TRUE FEMTOSECONDS (Sep 2026, WORK_STATUS package 10). Every number package 7
    // and package 8 measured was taken before the MD time-step unit fix, so each nominal "fs" was
    // really 1.9516144 fs; the old threshold of 0.125 was a real 0.244 fs and was calibrated on a
    // SINGLE cell. Re-measured over package 7's full 130 cells (3 systems x 2 T x every frame,
    // 9.758 ps each = the same physical exposure, shipped defaults, one frozen binary):
    //
    //   true dt / fs   median   p90     max    cells>100kJ  cells>200kJ  T_max / K
    //   1.0             97.8   347.1  1133.1        64           31      5.5e7
    //   0.5             51.8   218.4   453.1        25           16      18928
    //   0.25            27.5    64.8   483.0        11            9      11948
    //   0.125           13.1    61.5   204.2        10            1      10405
    //   0.0625           6.3    16.1    78.5         0            0       9321
    //
    // 0.0625 fs is the first true step at which NO cell exceeds 100 kJ/mol in one step; it also
    // happens to be the old threshold rescaled (0.125 / 1.9516 = 0.0640), which is why the
    // arithmetic prior and the measurement agree. The gate therefore fires above 0.0625 fs.
    constexpr double rev_react_dt_advice = 0.0625; // fs, measured over 130 cells (package 10)
    if (m_method == "revgfnff" || m_method == "gfnff-rev") {
        std::string topology_mode = ec_config.value("topology_mode", std::string("auto"));
        std::string share_form = ec_config.value("rev_share_form", std::string("conserving"));
        if (ec_config.contains("gfnff") && ec_config["gfnff"].is_object()) {
            topology_mode = ec_config["gfnff"].value("topology_mode", topology_mode);
            share_form = ec_config["gfnff"].value("rev_share_form", share_form);
        }
        if (topology_mode == "react" && share_form == "conserving" && m_dT > rev_react_dt_advice) {
            CurcumaLogger::warn(fmt::format(
                "rev-gfnff react MD at time_step {:.4f} fs with rev_share_form=conserving (the default): "
                "a topology transition is blended over a fixed window in BOND ORDER, which for an H-H pair "
                "is only ~0.09 A wide in distance - about 2 MD steps for a hot hydrogen. A single step can "
                "then carry the whole corner gap as a large but SMOOTH energy spike; the thermostat recovers "
                "and no rebuild is discontinuous. Measured over 130 cells (c2h6/ch3nh2/ch4_H, 1000 and "
                "2000 K, 9.76 ps each), the per-step maximum |dEpot| has median / cells above 100 kJ/mol "
                "of 51.8 / 25 at 0.5 fs, 27.5 / 11 at 0.25 fs, 13.1 / 10 at 0.125 fs and 6.3 / 0 at "
                "0.0625 fs. For quantitative react-mode runs use -md.time_step {:.4f} - the smallest step "
                "at which no cell exceeds 100 kJ/mol (4x the wall time of 0.25 fs, 2x that of the 0.125 fs react cap). "
                "NOTE: every time here is a REAL femtosecond; before Sep 2026 the integrator ran "
                "1.9516x faster than the requested step, so older recommendations read 1.9516x too large. "
                "Detail: docs/REV_GFNFF_STAGE3A.md section 2.2",
                m_dT, rev_react_dt_advice));
        }
    }
    // The energy calculator runs one level below the run: quiet at the default -v 1,
    // its own per-call output appears from -v 2. Reaction events are reported by
    // SimpleMD itself (flushReactEvents), independent of this level. Warnings of the calculator
    // (EEQ solver fallbacks and guards) stay at the run's level, as on devel/methods (Oct 2026).
    m_interface->setVerbosity(std::max(0, m_verbosity - 1));
    m_interface->setWarnVerbosity(m_verbosity);
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1): instantaneous pressure from the atomic virial. Needs a
    // cell with the periodic CPU GFN-FF energy; RATTLE is refused (the constraint force virial is not implemented),
    // as is the per-step EnergyCalculator mode (cleanenergy: a fresh instance per step carries no virial request).
    // Nov 2026 (N2): a barostat needs the pressure; its own checks follow after the pressure set-up.
    const std::string barostat_lc = [this] { std::string s = m_barostat; std::transform(s.begin(), s.end(), s.begin(), ::tolower); return s; }();
    if (barostat_lc == "none" || barostat_lc.empty()) {
        m_barostat_type = BarostatType::None;
    } else if (barostat_lc == "berendsen") {
        m_barostat_type = BarostatType::Berendsen;
    } else if (barostat_lc == "crescale" || barostat_lc == "c-rescale") {
        m_barostat_type = BarostatType::CRescale;
    } else if (barostat_lc.find("aniso") != std::string::npos || barostat_lc.find("semi") != std::string::npos
        || barostat_lc.find("parrinello") != std::string::npos || barostat_lc == "mttk" || barostat_lc == "flexible") {
        // Claude Generated (Dec 2026, triclinic stage 5): only isotropic scaling keeps the cell shape, so the reduction M of
        // a skewed cell stays valid; a shape-changing barostat would need a re-reduction (and a new PME mesh basis) mid-run.
        CurcumaLogger::error("barostat '" + m_barostat + "': anisotropic or shape-changing pressure coupling is not implemented; "
                             "the isotropic barostats berendsen | crescale use P = tr(Xi)/3 of the full 3x3 virial");
        return false;
    } else {
        CurcumaLogger::error("barostat: unknown type '" + m_barostat + "' (none | berendsen | crescale)");
        return false;
    }
    const char* pressure_user = m_barostat_type != BarostatType::None ? "barostat" : "compute_pressure";
    if (m_barostat_type != BarostatType::None) {
        if (!m_has_pbc) {
            CurcumaLogger::error("barostat: no unit cell set (add 'unitcell a b c [alpha beta gamma]' to the XYZ comment line)");
            return false;
        }
        m_compute_pressure = true;
    }
    if (m_compute_pressure && !m_has_pbc) {
        if (m_verbosity >= 1)
            CurcumaLogger::warn("compute_pressure: no unit cell set, no pressure is computed");
        m_compute_pressure = false;
    }
    if (m_compute_pressure) {
        if (constraintsActive()) {
            CurcumaLogger::error(fmt::format("{}: pressure with constraints not implemented (rattle, hold_bonds)", pressure_user));
            return false;
        }
        if (m_config.get<bool>("cleanenergy", false)) {
            CurcumaLogger::error(fmt::format("{}: not available with cleanenergy (per-step energy calculator)", pressure_user));
            return false;
        }
        // N1: GFN-FF; WP-PERIODIC-XTB P4: native gfn1/gfn2 with a cell (EnergyCalculator::setWantVirial dispatches)
        if (!m_periodic_energy || !m_interface->Interface()) {
            CurcumaLogger::error(fmt::format("{}: needs a periodic native CPU energy (gfnff with a unit cell and coulomb_ewald, or gfn1/gfn2 with a unit cell)", pressure_user));
            return false;
        }
        try {
            m_interface->setWantVirial(true);
        } catch (const std::exception& e) {
            CurcumaLogger::error(fmt::format("{}: {}", pressure_user, e.what()));
            return false;
        }
        const Eigen::Matrix3d cell = m_molecule.getUnitCell();
        m_cell_volume_ang3 = std::abs(cell.determinant());
        m_cell_edge_ang = std::min({ cell.col(0).norm(), cell.col(1).norm(), cell.col(2).norm() });
        m_total_mass_amu = 0.0;
        for (int i = 0; i < m_natoms; ++i)
            m_total_mass_amu += Elements::AtomicMass[m_atomtype[i]];
        if (m_verbosity >= 1)
            CurcumaLogger::info(fmt::format("compute_pressure: atomic virial of the periodic energy; V = {:.3f} A^3, mass {:.3f} amu, density {:.4f} g/cm^3",
                m_cell_volume_ang3, m_total_mass_amu,
                CurcumaUnit::Pressure::amu_per_angstrom3_to_gcm3(m_total_mass_amu, m_cell_volume_ang3)));
    }
    // Claude Generated (Dec 2026): a barostat scales every position, held atoms included.
    if (m_barostat_type != BarostatType::None && !m_held_list.empty()) {
        CurcumaLogger::error("barostat: not available with held atoms (hold_atoms); the cell scaling would move them");
        return false;
    }
    if (m_barostat_type != BarostatType::None && !setupBarostat())
        return false;
    // Iterative mode: raise SCF display threshold by one level so system verbosity
    // controls output (silent at default=1, visible at -v 2). Claude Generated.
    m_interface->setIterativeMode(true);
    // Warm-start: reuse converged shell charges from the previous geometry step.
    // Reduces SCF iterations for native GFN1/GFN2 in MD; no-op for other methods.
    if (m_method == "gfn1" || m_method == "gfn2")
        m_interface->setWarmStart(true);
    // m_interface->setGeometryFile(Basename() + ".xyz"); TODO this does not really work
    // m_interface->setBasename(Basename()); TODO this does not really work
    if (m_writeUnique) {
        // Claude Generated: Replace static RMSDTrajJson with ParameterRegistry
        json rmsdtraj = ParameterRegistry::getInstance().getDefaultJson("rmsdtraj");
        rmsdtraj["writeUnique"] = true;
        rmsdtraj["rmsd"] = m_rmsd;
        rmsdtraj["writeRMSD"] = false;
        m_unqiue = new RMSDTraj(rmsdtraj, true);
        m_unqiue->setBaseName(outputPath(Basename() + ".xyz"));
        m_unqiue->Initialise();
    }
    m_dof = 3 * m_natoms;
    InitialiseWalls();
    if (m_restart) {
        // Claude Generated (Nov 2026, F-MD): a restart skipped InitConstrainedBonds(), so m_dof stayed 3N (no
        // COM/rotation and no constraint correction): reported and regulated T were off by 3/(3N-3) or
        // 6/(3N-6) (box 0.08 %, droplet 1 %). The constraint list comes from the file (not rebuilt from the
        // restart geometry); the count uses the same rules as a fresh start. Then seed m_rng (see above).
        if (m_rattle && m_bond_constrained.empty() && m_bond_13_constrained.empty())
            CurcumaLogger::warn("Restart with RATTLE: the restart state holds no constraints, RATTLE constrains nothing");
        // Claude Generated (Dec 2026): held atoms keep zero velocity also when the restart file has another one;
        // held bonds come from this run's hold_bonds (at the restart geometry's length, unless already listed).
        for (int i : m_held_list)
            m_eigen_velocities.row(i).setZero();
        if (m_rattle) { // Claude Generated (Dec 2026): the topology list for changeHolds() (held bonds of the file included)
            m_topo_bond_12 = m_bond_constrained;
            m_topo_bond_13 = m_bond_13_constrained;
        }
        applyHeldToConstraints();
        countDegreesOfFreedom(-1);
        seedRandomEngine();
    } else {

        InitConstrainedBonds();
        InitVelocities(m_scale_velo);
        m_xi.resize(m_chain_length, 0.0);
        m_Q.resize(m_chain_length, 100); // Setze eine geeignete Masse für jede Kette
        for (int i = 0; i < m_chain_length; ++i) {
            m_xi[i] = pow(10.0, static_cast<double>(i)) - 1;
            m_Q[i] = pow(10, i) * kb_Eh * m_T0 * m_dof * 100;
        }
        m_eta = 0.0;
    }
    if (m_writeinit) {
        json init = WriteRestartInformation();
        std::ofstream result_file;
        result_file.open(snapshotPath(Basename() + ".init.json"));
        result_file << init;
        result_file.close();
    }
    /* Initialising MTD RMSD Threads */
    if (m_rmsd_mtd) {
        m_bias_pool = new CxxThreadPool;
        m_bias_pool->setProgressBar(CxxThreadPool::ProgressBarType::None);
        m_bias_pool->setActiveThreadCount(m_threads);
        m_molecule.GetFragments();
        m_rmsd_indicies = m_molecule.FragString2Indicies(m_rmsd_atoms);

        for(auto i : m_rmsd_indicies)
        {
            m_rmsd_mtd_molecule.addPair(m_molecule.Atom(i));
        }
        m_rmsd_fragment_count = m_rmsd_mtd_molecule.GetFragments().size();

        json config = ParameterRegistry::getInstance().getDefaultJson("rmsd");  // Claude Generated 2025: Use ParameterRegistry instead of RMSDJson
        config["silent"] = true;
        config["reorder"] = false;

        // Claude Generated (Apr 2026): Initialize shared pool RMSDDriver for parallel ConfSearch
        m_shared_pool_driver = RMSDDriver(config, true);
        m_shared_pool_driver.setReference(m_rmsd_mtd_molecule);
        m_shared_pool_target = m_rmsd_mtd_molecule;

        // Claude Generated (Jul 2026): reset the per-walker Gaussian-cutoff screen cache. Descriptors
        // are keyed by BiasStructure::index, which is stable only within a single MD run (a fresh
        // Initialise() precedes each ConfSearch MD run), so we clear it here.
        m_hill_sigma.clear();
        m_hill_centered.clear();
        m_hill_desc_ok.clear();

        for (int i = 0; i < m_threads; ++i) {
            auto* thread = new BiasThread(m_rmsd_mtd_molecule, config, m_nocolvarfile, m_nohillsfile, outputPath("COLVAR"));
            thread->setDT(m_rmsd_DT);
            thread->setk(m_k_rmsd);
            thread->setalpha(m_alpha_rmsd);
            thread->setEnergyConv(m_rmsd_econv);
            thread->setWTMTD(m_wtmtd);
            thread->setScreen(m_rmsd_mtd_screen);         // Claude Generated (Jul 2026)
            thread->setCutoffTol(m_rmsd_mtd_cutoff_tol);
            thread->setScreenMargin(m_rmsd_mtd_screen_margin);
            thread->setSoftCounter(m_rmsd_mtd_scheme != "legacy");  // Claude Generated (Jul 2026)
            m_bias_threads.push_back(thread);
            m_bias_pool->addThread(thread);
        }
        // Claude Generated (Jul 2026): resolve the hills file before touching FileIterator, which
        // THROWS on a missing file -- an uncaught std::runtime_error here aborted the whole MD run.
        // A restart written before Jul 2026 (or copied to another directory) records a bare
        // "<basename>.mtd.xyz" while the file sits in the BMT directory, so try the recorded path
        // first, then the two canonical locations. An unresolvable file is a warning, not a crash:
        // the run continues with an empty bias pool, which is exactly what a fresh run does.
        auto resolveBiasFile = [this](const std::string& recorded) -> std::string {
            std::vector<std::string> candidates;
            if (!recorded.empty() && recorded != "none")
                candidates.push_back(recorded);
            candidates.push_back(outputPath(Basename() + ".mtd.xyz"));
            candidates.push_back(Basename() + ".mtd.xyz");
            for (const auto& c : candidates) {
                std::ifstream test(c);
                if (test.good())
                    return c;
            }
            return "";
        };

        if (m_restart) {
            const std::string bias_file = resolveBiasFile(m_rmsd_ref_file);
            if (bias_file.empty()) {
                // fmt::print (not CurcumaLogger) for the same reason as the neighbouring cout: the
                // global logger level is still clamped to 0 by the energy-method setup at this point,
                // so a warn_fmt here would be swallowed. Gated on m_verbosity to honour silent mode.
                if (m_verbosity >= 1)
                    fmt::print("[WARNING] RMSD-MTD restart: hills file '{}' not found -- continuing with an empty bias pool\n",
                        m_rmsd_ref_file.empty() ? std::string("none") : m_rmsd_ref_file);
            } else {
                if (m_verbosity >= 1) {
                    CurcumaLogger::raw("Reading structure files from ", bias_file);
                    for (const auto& i : m_bias_json)
                        CurcumaLogger::raw(i);
                }
                FileIterator file(bias_file);
                int index = 0;
                while (!file.AtEnd()) {
                    Molecule mol = file.Next();
                    // The bias metadata (counter/index/...) and the geometry file are two separate
                    // artefacts; a truncated or mismatched pair must not read out of bounds.
                    if (index >= static_cast<int>(m_bias_json.size())) {
                        if (m_verbosity >= 1)
                            fmt::print("[WARNING] RMSD-MTD restart: {} holds more structures than the restart metadata ({}) -- ignoring the surplus\n",
                                bias_file, static_cast<int>(m_bias_json.size()));
                        break;
                    }
                    if (m_verbosity >= 1)
                        CurcumaLogger::raw(m_bias_json[index]);
                    int thread_index = index % m_bias_threads.size();
                    m_bias_threads[thread_index]->addGeometry(mol.getGeometry(), m_bias_json[index]);
                    ++index;
                }
                m_bias_structure_count = index;
            }
        } else if (m_rmsd_ref_file != "none") {
            // User-supplied reference structures (-rmsd_mtd_ref_file): a missing file IS a user
            // error, so it stays loud -- but reported instead of an uncaught exception.
            std::ifstream test(m_rmsd_ref_file);
            if (!test.good()) {
                fmt::print("[ERROR] RMSD-MTD: reference file '{}' (-rmsd_mtd_ref_file) not found -- starting without preloaded hills\n",
                    m_rmsd_ref_file);
            } else {
                if (m_verbosity >= 1)
                    CurcumaLogger::raw("Reading structure files from ", m_rmsd_ref_file);
                int index = 0;
                FileIterator file(m_rmsd_ref_file);
                while (!file.AtEnd()) {
                    Molecule mol = file.Next();
                    int thread_index = index % m_bias_threads.size();
                    m_bias_threads[thread_index]->addGeometry(mol.getGeometry(), 0, 0, index);
                    ++index;
                }
                m_bias_structure_count = index;
            }
        }
    }

    // Claude Generated 2026: umbrella restraint on a distance difference (umbrella_q)
    if (!m_umbrella_q_spec.empty()) {
        std::string err;
        if (!parseUmbrellaQ(m_umbrella_q_spec, m_natoms, m_umbrella_q, err)) {
            CurcumaLogger::error("umbrella_q '" + m_umbrella_q_spec + "': " + err);
            return false;
        }
        if (m_extra_potential) {
            CurcumaLogger::error("umbrella_q: the extra potential is already in use (umbrella_q is for plain -md only)");
            return false;
        }
        const UmbrellaQ u = m_umbrella_q;
        m_extra_potential = [u](const Geometry& R, Geometry& g) { return umbrellaQEnergy(u, R, g); };
        m_umbrella_q_on = true;
        CurcumaLogger::result_fmt("umbrella_q: q = d({},{}) - d({},{}), q0 = {:.4f} A, kappa = {:.6f} Eh/A^2",
            u.i + 1, u.j + 1, u.i + 1, u.k + 1, u.q0, u.kappa);
    }

    // Claude Generated 2026: general umbrella restraint (umbrella_cv: diff | sum | dihedral)
    if (!m_umbrella_cv_spec.empty()) {
        if (m_umbrella_q_on) {
            CurcumaLogger::error("umbrella_cv and umbrella_q are mutually exclusive (one restraint per run)");
            return false;
        }
        std::string err;
        if (!parseUmbrellaCV(m_umbrella_cv_spec, m_natoms, m_umbrella_cv, err)) {
            CurcumaLogger::error("umbrella_cv '" + m_umbrella_cv_spec + "': " + err);
            return false;
        }
        if (m_extra_potential) {
            CurcumaLogger::error("umbrella_cv: the extra potential is already in use (umbrella_cv is for plain -md only)");
            return false;
        }
        if (m_umbrella_cv.type == UmbrellaCV::Com)
            setUmbrellaComMasses(m_umbrella_cv, [this](int i) { return atomMass(i); });
        const UmbrellaCV u = m_umbrella_cv;
        m_extra_potential = [u](const Geometry& R, Geometry& g) { return umbrellaCVEnergy(u, R, g); };
        m_umbrella_cv_on = true;
        const double deg = 180.0 / CurcumaUnit::Constants::PI;
        if (u.type == UmbrellaCV::Dihedral)
            CurcumaLogger::result_fmt("umbrella_cv: phi({},{},{},{}), phi0 = {:.3f} deg, kappa = {:.6f} Eh/rad^2",
                u.i + 1, u.j + 1, u.k + 1, u.l + 1, u.q0 * deg, u.kappa);
        else if (u.type == UmbrellaCV::Com)
            CurcumaLogger::result_fmt("umbrella_cv: q = distance of the mass-weighted centres of {} and {} atoms, q0 = {:.4f} A, kappa = {:.6f} Eh/A^2",
                u.ga.size(), u.gb.size(), u.q0, u.kappa);
        else if (u.type == UmbrellaCV::Sum)
            CurcumaLogger::result_fmt("umbrella_cv: q = d({},{}) + d({},{}), q0 = {:.4f} A, kappa = {:.6f} Eh/A^2",
                u.i + 1, u.j + 1, u.k + 1, u.l + 1, u.q0, u.kappa);
        else
            CurcumaLogger::result_fmt("umbrella_cv: q = d({},{}) - d({},{}), q0 = {:.4f} A, kappa = {:.6f} Eh/A^2",
                u.i + 1, u.j + 1, u.i + 1, u.k + 1, u.q0, u.kappa);
    }

    m_initialised = true;
    return true;
}

void SimpleMD::InitConstrainedBonds()
{
    int total_bonds = 0; // Claude Generated (Jun 2026): all 1-2 bonds in the topology (for the summary)
    if (m_rattle) {
        auto m = m_molecule.DistanceMatrix();
        m_topo_initial = m.second;
        for (int i = 0; i < m_molecule.AtomCount(); ++i) {
            for (int j = 0; j < i; ++j) {
                if (m.second(i, j)) {
                    ++total_bonds;
                    if (m_rattle == 2) {
                        if (m_molecule.Atom(i).first != 1 && m_molecule.Atom(j).first != 1)
                            continue;
                    }
                    std::pair<int, int> indicies(i, j);
                    std::pair<double, double> minmax(m_molecule.CalculateDistance(i, j) * m_molecule.CalculateDistance(i, j), m_molecule.CalculateDistance(i, j) * m_molecule.CalculateDistance(i, j));
                    std::pair<std::pair<int, int>, double> bond(indicies, m_molecule.CalculateDistance(i, j) * m_molecule.CalculateDistance(i, j));
                    if (m_rattle_12) {
                        m_bond_constrained.emplace_back(bond);
                    }

                    for (int k = 0; k < j; ++k) {
                        if (m.second(k, j)) {
                            std::pair<int, int> indicies(i, k);
                            std::pair<double, double> minmax(m_molecule.CalculateDistance(i, k) * m_molecule.CalculateDistance(i, k), m_molecule.CalculateDistance(i, k) * m_molecule.CalculateDistance(i, k));
                            std::pair<std::pair<int, int>, double> bond(indicies, m_molecule.CalculateDistance(i, k) * m_molecule.CalculateDistance(i, k));
                            if (m_rattle_13) {
                                m_bond_13_constrained.push_back(std::pair<std::pair<int, int>, double>(bond));
                            }
                        }
                    }
                }
                }
            }
        // M1 (Nov 2026, Claude Generated): the constraint list above is built from RAW distances
        // (DistanceMatrix, CalculateDistance) and Rattle() evaluates raw coordinate differences. The cell
        // wrap moves whole fragments, so a molecule that is whole at the start stays whole and its
        // constraints stay valid. A bond that already crosses a cell face in the INPUT (one atom wrapped
        // alone) is bonded for the periodic energy and for the fragment search (minimum image) but is
        // silently left unconstrained here, and stays torn for the whole run. Diagnostic only: count such
        // bonds and warn; nothing changes the constraint list (unwrapping the input is the user's fix).
        if (m_periodic_energy) {
            int crossing = 0;
            for (const auto& frag : m_molecule.GetFragments()) {
                for (std::size_t a = 0; a < frag.size(); ++a) {
                    for (std::size_t b = 0; b < a; ++b) {
                        const int i = std::max(frag[a], frag[b]), j = std::min(frag[a], frag[b]);
                        if (m.second(i, j))
                            continue;
                        if (m_rattle == 2 && m_molecule.Atom(i).first != 1 && m_molecule.Atom(j).first != 1)
                            continue;
                        const double cutoff = (Elements::CovalentRadius[m_molecule.Atom(i).first]
                                                  + Elements::CovalentRadius[m_molecule.Atom(j).first])
                            * m_molecule.getScaling();
                        if (m_molecule.CalculateDistancePBC(i, j) <= cutoff)
                            ++crossing;
                    }
                }
            }
            m_rattle_crossing_bonds = crossing;
            if (crossing > 0)
                CurcumaLogger::warn(fmt::format("RATTLE with a cell: {} bond(s) cross a cell face in the input geometry "
                                                "(bonded by minimum image, not by raw distance) and are NOT constrained; "
                                                "make the molecules whole in the input (unwrap) before using -rattle",
                    crossing));
        }
    }

    m_topo_bond_12 = m_bond_constrained; // Claude Generated (Dec 2026): unfiltered topology list for changeHolds()
    m_topo_bond_13 = m_bond_13_constrained;
    applyHeldToConstraints(); // Claude Generated (Dec 2026): held atoms / held bonds
    countDegreesOfFreedom(total_bonds);
}

void SimpleMD::countDegreesOfFreedom(int total_bonds)
{
    // Claude Generated (Nov 2026, F-MD): split off InitConstrainedBonds() unchanged; total_bonds < 0 = unknown
    // (restart: the topology was not scanned), only used in the report.
    // Claude Generated (Dec 2026): a held atom has no kinetic degrees of freedom (zero velocity for the
    // whole run), so the count starts from the mobile atoms. RATTLE pairs between two held atoms were
    // dropped in applyHeldToConstraints(); a pair with one held atom still removes one DOF.
    const int held = static_cast<int>(m_held_list.size());
    m_dof = 3 * (m_natoms - held);
    // Step 1: subtract RATTLE constraints (each bond/angle constraint = 1 DOF)
    int n_constraints = static_cast<int>(m_bond_constrained.size() + m_bond_13_constrained.size());
    const int total_dof = m_dof; // 3N before any correction
    m_dof -= n_constraints;
    if (m_dof < 1) m_dof = 1;
    const int dof_after_rattle = m_dof;

    // Step 2: subtract frozen COM/rotation modes. Both RemoveRotation() and
    // RemoveRotations() zero translation AND rotation simultaneously (the
    // mode labels in remove_com_mode are misleading — all non-zero modes
    // remove both). Frozen DOF must be subtracted so that
    //   T = 2*Ekin / (kB * m_dof)
    // reflects only the active internal modes, otherwise the thermostat
    // overdrives kinetic energy and the reported temperature is wrong.
    // Non-linear assumption for 3+ atoms (linear-check is too expensive here).
    int dof_com_removed = 0;
    if (m_rmrottrans > 0 && held > 0) {
        // With held atoms the total momentum is not conserved (the held atoms take up force) and neither
        // is the angular momentum about the COM; what the potential conserves is the angular momentum
        // about the held point (one held atom) or axis (collinear held atoms). removeComMotion() removes
        // exactly that rotation, so exactly those modes are subtracted here.
        dof_com_removed = heldRotationModes();
        m_dof -= dof_com_removed;
        if (m_dof < 1) m_dof = 1;
    } else if (m_rmrottrans > 0) {
        auto dof_for_fragment = [](size_t n) -> int {
            if (n == 1) return 3;  // translation only (no rotational DOF)
            if (n == 2) return 5;  // 3 trans + 2 rot (linear diatomic)
            return 6;              // 3 trans + 3 rot (non-linear)
        };
        if (m_rmrottrans == 1) {
            // With a cell and a periodic energy RemoveRotation() removes the translation only (see there);
            // a cell with a non-periodic energy (A6b: no wrap) is the vacuum case.
            dof_com_removed = m_periodic_energy ? 3 : dof_for_fragment(static_cast<size_t>(m_natoms));
        } else {
            for (const auto& frag : m_molecule.GetFragments())
                dof_com_removed += dof_for_fragment(frag.size());
        }
        m_dof -= dof_com_removed;
        if (m_dof < 1) m_dof = 1;
    }

    // Step 3 (Claude Generated 2026): a scalar (CV) constraint set BEFORE Initialise()
    // removes one more DOF. setScalarConstraint() handles the usual case (set after
    // prepareRun); this covers the reset of m_dof = 3N in Initialise().
    if (m_scalar_constraint && m_dof > 1)
        m_dof -= 1;

    // Report
    if (held > 0)
        CurcumaLogger::result_fmt("Held atoms: {} of {} | DOF -{}", held, m_natoms, 3 * held);
    if (!m_listed_bonds.empty())
        CurcumaLogger::result_fmt("Held bond lengths (RATTLE): {}", m_listed_bonds.size());
    if (constraintsActive()) {
        if (m_rattle)
            CurcumaLogger::result_fmt("RATTLE: {} constraints | {} of {} 1-2 bonds{} + {} 1-3 angles | DOF {} -> {} ({:+d})",
                n_constraints, m_bond_constrained.size(), total_bonds < 0 ? std::string("?") : std::to_string(total_bonds),
                m_rattle == 2 ? " (X-H only)" : "",
                m_bond_13_constrained.size(), total_dof, dof_after_rattle, dof_after_rattle - total_dof);
        else
            CurcumaLogger::result_fmt("RATTLE: {} held bond length(s) only | DOF {} -> {} ({:+d})",
                n_constraints, total_dof, dof_after_rattle, dof_after_rattle - total_dof);
        if (CurcumaLogger::get_verbosity() >= 3) {
            if (!m_bond_constrained.empty()) {
                std::string line = "  1-2:";
                int col = 0;
                for (const auto& b : m_bond_constrained) {
                    int i = b.first.first, j = b.first.second;
                    line += fmt::format(" {}{}-{}{}({:.3f})",
                        Elements::ElementAbbr[m_molecule.Atom(i).first], i,
                        Elements::ElementAbbr[m_molecule.Atom(j).first], j, std::sqrt(b.second));
                    if (++col % 5 == 0 && col < static_cast<int>(m_bond_constrained.size()))
                        line += "\n     ";
                }
                CurcumaLogger::result(line);
            }
            if (!m_bond_13_constrained.empty()) {
                std::string line = "  1-3:";
                int col = 0;
                for (const auto& b : m_bond_13_constrained) {
                    line += fmt::format(" {}-{}({:.3f})", b.first.first, b.first.second, std::sqrt(b.second));
                    if (++col % 6 == 0 && col < static_cast<int>(m_bond_13_constrained.size()))
                        line += "\n     ";
                }
                CurcumaLogger::result(line);
            }
        }
    }
    if (dof_com_removed > 0)
        CurcumaLogger::result_fmt("{} (mode {}): -{} DOF | effective DOF = {}",
            held > 0 ? "Rotation about the held atoms removed" : "COM/rot removal",
            m_rmrottrans, dof_com_removed, m_dof);
    else if (held > 0)
        CurcumaLogger::result_fmt("{} degrees of freedom (held atoms, no COM removal)", m_dof);
    else if (!constraintsActive())
        CurcumaLogger::result_fmt("{} degrees of freedom (no constraints)", m_dof);
}

/* Claude Generated (Dec 2026): held atoms and held bond lengths (docs/HOLD_ATOMS_BONDS.md).
 *
 * A held atom is given an infinite mass: its inverse mass is set to zero. Every update of the
 * integrators is "x += dt v - 1/2 dt^2 g / m" and "v -= 1/2 dt g / m", and RATTLE moves an atom by
 * "lambda / m"; with 1/m = 0 and v = 0 all of them add exactly 0.0, so the position stays bitwise the
 * same in every integrator path (Verlet, Rattle, the adaptive sub-steps) without a branch in the hot
 * loops. The velocity is zeroed once and stays zero (thermostats scale it, Andersen skips the atom),
 * and the gradient rows are zeroed so no output reports a force on an atom that cannot move.
 *
 * A held bond is an ordinary RATTLE 1-2 constraint (Andersen 1983; Ryckaert, Ciccotti, Berendsen 1977)
 * at the start length, added to the topology list of -rattle 1/2 or alone. It is exact (to
 * rattle_tol_12 on d^2) because RATTLE moves both atoms along the bond; a pair with one held atom is
 * corrected by the mobile partner alone (its weight 1/m_i / (1/m_i + 1/m_j) = 1). */
bool SimpleMD::resolveHeld()
{
    m_held.assign(m_natoms, 0);
    m_held_list.clear();
    m_listed_bonds.clear();

    std::string error;
    std::vector<int> held = HoldSelection::resolveAtoms(m_molecule, m_hold_atoms_spec, &error);
    if (!error.empty()) {
        CurcumaLogger::error("SimpleMD: " + error);
        return false;
    }
    for (int a : m_held_atoms_api) {
        if (a < 0 || a >= m_natoms) {
            CurcumaLogger::error(fmt::format("SimpleMD: held atom index {} outside 0..{}", a, m_natoms - 1));
            return false;
        }
        held.push_back(a);
    }
    for (int a : held)
        m_held[a] = 1;
    for (int a = 0; a < m_natoms; ++a)
        if (m_held[a])
            m_held_list.push_back(a);
    if (!m_held_list.empty() && static_cast<int>(m_held_list.size()) == m_natoms) {
        CurcumaLogger::error("SimpleMD: every atom is held (hold_atoms), nothing can move");
        return false;
    }
    if (m_held_list.empty())
        m_held.clear(); // isHeld() is a single empty() test in the common case

    m_listed_bonds = HoldSelection::parseBonds(m_hold_bonds_spec, m_natoms, &error);
    if (!error.empty()) {
        CurcumaLogger::error("SimpleMD: " + error);
        return false;
    }
    for (const auto& p : m_held_bonds_api) {
        if (p.first < 0 || p.second < 0 || p.first >= m_natoms || p.second >= m_natoms || p.first == p.second) {
            CurcumaLogger::error(fmt::format("SimpleMD: held bond {}-{} is not a pair of two atoms in 0..{}",
                p.first, p.second, m_natoms - 1));
            return false;
        }
        const std::pair<int, int> q(std::max(p.first, p.second), std::min(p.first, p.second));
        if (std::find(m_listed_bonds.begin(), m_listed_bonds.end(), q) == m_listed_bonds.end())
            m_listed_bonds.push_back(q);
    }

    for (int a : m_held_list) {
        m_eigen_inv_masses.data()[3 * a + 0] = 0.0;
        m_eigen_inv_masses.data()[3 * a + 1] = 0.0;
        m_eigen_inv_masses.data()[3 * a + 2] = 0.0;
    }

    // Held bonds need the RATTLE integrator also without -rattle.
    if (!m_listed_bonds.empty() && m_rattle == 0) {
        Integrator = [=]() {
            this->Rattle();
        };
    }
    if (m_verbosity >= 1 && (!m_held_list.empty() || !m_listed_bonds.empty()))
        CurcumaLogger::raw(fmt::format("Holding {} atom(s) in place and {} bond length(s) fixed", m_held_list.size(),
            m_listed_bonds.size()));
    return true;
}

void SimpleMD::applyHeldToConstraints()
{
    if (!m_held_list.empty()) {
        auto both_held = [this](const std::pair<std::pair<int, int>, double>& c) {
            return isHeld(c.first.first) && isHeld(c.first.second);
        };
        m_bond_constrained.erase(std::remove_if(m_bond_constrained.begin(), m_bond_constrained.end(), both_held),
            m_bond_constrained.end());
        m_bond_13_constrained.erase(std::remove_if(m_bond_13_constrained.begin(), m_bond_13_constrained.end(), both_held),
            m_bond_13_constrained.end());
    }
    for (const auto& p : m_listed_bonds) {
        const int i = p.first, j = p.second;
        if (isHeld(i) && isHeld(j))
            continue; // both ends held: the distance cannot change anyway
        bool listed = false;
        for (const auto& c : m_bond_constrained)
            if ((c.first.first == i && c.first.second == j) || (c.first.first == j && c.first.second == i))
                listed = true;
        if (listed)
            continue;
        const double dx = m_eigen_geometry.data()[3 * i + 0] - m_eigen_geometry.data()[3 * j + 0];
        const double dy = m_eigen_geometry.data()[3 * i + 1] - m_eigen_geometry.data()[3 * j + 1];
        const double dz = m_eigen_geometry.data()[3 * i + 2] - m_eigen_geometry.data()[3 * j + 2];
        m_bond_constrained.emplace_back(std::make_pair(i, j), dx * dx + dy * dy + dz * dz);
    }
}

double SimpleMD::projectConstraintVelocities()
{
    // Claude Generated (Dec 2026) - the velocity stage of RATTLE (Andersen, J. Comput. Phys. 52, 24 (1983)) on its
    // own: for every constraint |r_i - r_j|^2 = d0^2 remove the relative velocity along r_ij,
    //   mu = -(r_ij . v_ij) / ((1/m_i + 1/m_j) |r_ij|^2),  v_i += mu r_ij / m_i,  v_j -= mu r_ij / m_j,
    // iterated until every r_ij . v_ij is below the tolerance (coupled constraints share atoms). Momentum-
    // conserving for two mobile atoms; a held partner (1/m = 0) takes nothing. Returns the removed Ekin.
    auto ekin = [this]() {
        double e = 0.0;
        for (int i = 0; i < 3 * m_natoms; ++i)
            e += m_eigen_masses.data()[i] * m_eigen_velocities.data()[i] * m_eigen_velocities.data()[i];
        return 0.5 * e;
    };
    const double before = ekin();
    for (int iter = 0; iter < std::max(m_rattle_maxiter, 1); ++iter) {
        double worst = 0.0;
        for (const auto* list : { &m_bond_constrained, &m_bond_13_constrained }) {
            for (const auto& c : *list) {
                const int i = c.first.first, j = c.first.second;
                const double wi = m_eigen_inv_masses.data()[3 * i], wj = m_eigen_inv_masses.data()[3 * j];
                if (wi + wj <= 0.0)
                    continue;
                double r2 = 0.0, rv = 0.0;
                double d[3];
                for (int k = 0; k < 3; ++k) {
                    d[k] = m_eigen_geometry.data()[3 * i + k] - m_eigen_geometry.data()[3 * j + k];
                    r2 += d[k] * d[k];
                    rv += d[k] * (m_eigen_velocities.data()[3 * i + k] - m_eigen_velocities.data()[3 * j + k]);
                }
                if (r2 <= 0.0)
                    continue;
                const double mu = -rv / ((wi + wj) * r2);
                worst = std::max(worst, std::abs(rv));
                for (int k = 0; k < 3; ++k) {
                    m_eigen_velocities.data()[3 * i + k] += mu * d[k] * wi;
                    m_eigen_velocities.data()[3 * j + k] -= mu * d[k] * wj;
                }
            }
        }
        if (worst < 1e-12)
            break;
    }
    return before - ekin();
}

bool SimpleMD::changeHolds(const std::vector<int>& atoms, const std::vector<std::pair<int, int>>& bonds, std::string* error)
{
    // Claude Generated (Dec 2026) - see the header for what changes. Validation first: nothing is touched
    // before every check passed.
    auto fail = [error](const std::string& why) {
        if (error)
            *error = why;
        return false;
    };
    if (m_natoms <= 0 || m_free_inv_masses.size() != 3 * m_natoms)
        return fail("changeHolds: the MD is not initialised");
    std::vector<char> held(m_natoms, 0);
    for (int a : atoms) {
        if (a < 0 || a >= m_natoms)
            return fail(fmt::format("held atom index {} outside 0..{}", a, m_natoms - 1));
        held[a] = 1;
    }
    const int nheld = static_cast<int>(std::count(held.begin(), held.end(), 1));
    if (nheld == m_natoms)
        return fail("every atom would be held, nothing could move");
    std::vector<std::pair<int, int>> listed;
    for (const auto& p : bonds) {
        if (p.first < 0 || p.second < 0 || p.first >= m_natoms || p.second >= m_natoms || p.first == p.second)
            return fail(fmt::format("held bond {}-{} is not a pair of two atoms in 0..{}", p.first, p.second, m_natoms - 1));
        const std::pair<int, int> q(std::max(p.first, p.second), std::min(p.first, p.second));
        if (std::find(listed.begin(), listed.end(), q) == listed.end())
            listed.push_back(q);
    }
    if (!listed.empty() && m_topology_react)
        return fail("held bond lengths are not available with gfnff topology_mode=react (the bond topology changes)");
    if (!listed.empty() && m_compute_pressure && m_rattle == 0)
        return fail("held bond lengths are not available with compute_pressure or a barostat (constraint virial missing)");
    if (nheld > 0 && m_barostat_type != BarostatType::None)
        return fail("held atoms are not available with a barostat (the cell scaling would move them)");

    const double ekin_before = [this]() {
        double e = 0.0;
        for (int i = 0; i < 3 * m_natoms; ++i)
            e += m_eigen_masses.data()[i] * m_eigen_velocities.data()[i] * m_eigen_velocities.data()[i];
        return 0.5 * e;
    }();

    // Atoms: newly held -> inverse mass 0, at rest, no force; released -> mass back, at rest.
    for (int a = 0; a < m_natoms; ++a) {
        const bool was = isHeld(a), now = held[a] != 0;
        if (was == now)
            continue;
        for (int k = 0; k < 3; ++k) {
            m_eigen_inv_masses.data()[3 * a + k] = now ? 0.0 : m_free_inv_masses.data()[3 * a + k];
            m_eigen_velocities.data()[3 * a + k] = 0.0;
        }
        if (now)
            m_eigen_gradient.row(a).setZero();
    }
    m_held_list.clear();
    for (int a = 0; a < m_natoms; ++a)
        if (held[a])
            m_held_list.push_back(a);
    if (m_held_list.empty())
        m_held.clear();
    else
        m_held = held;

    // Constraints: topology list (pairs between two held atoms dropped by applyHeldToConstraints) + held bonds;
    // a held bond keeps its old target (squared length), a new one is taken at the current geometry.
    std::vector<std::pair<std::pair<int, int>, double>> previous = m_bond_constrained;
    m_bond_constrained = m_topo_bond_12;
    m_bond_13_constrained = m_topo_bond_13;
    m_listed_bonds = listed;
    applyHeldToConstraints();
    for (auto& c : m_bond_constrained) {
        for (const auto& old : previous) {
            const bool same = (old.first.first == c.first.first && old.first.second == c.first.second)
                || (old.first.first == c.first.second && old.first.second == c.first.first);
            if (same) {
                c.second = old.second;
                break;
            }
        }
    }

    // Integrator: held bonds need RATTLE also without -rattle; without them plain Verlet again.
    if (m_rattle == 0) {
        if (m_listed_bonds.empty())
            Integrator = [=]() { this->Verlet(); };
        else
            Integrator = [=]() { this->Rattle(); };
    }

    projectConstraintVelocities();

    // Thermal regions: held atoms leave every region (ramps keep their progress).
    if (!m_thermal_regions.empty()) {
        std::vector<char> covered(m_natoms, 0);
        for (auto& reg : m_thermal_regions) {
            reg.atoms.clear();
            for (int a : m_molecule.FragString2Indicies(reg.atoms_spec)) {
                if (a < 0 || a >= m_natoms || covered[a] || isHeld(a))
                    continue;
                covered[a] = 1;
                reg.atoms.push_back(a);
            }
            reg.dof = 3 * static_cast<int>(reg.atoms.size());
        }
        m_default_region_atoms.clear();
        for (int a = 0; a < m_natoms; ++a)
            if (!covered[a] && !isHeld(a))
                m_default_region_atoms.push_back(a);
        m_default_region_dof = 3 * static_cast<int>(m_default_region_atoms.size());
    }

    countDegreesOfFreedom(-1);

    double ekin = 0.0;
    for (int i = 0; i < 3 * m_natoms; ++i)
        ekin += m_eigen_masses.data()[i] * m_eigen_velocities.data()[i] * m_eigen_velocities.data()[i];
    ekin *= 0.5;
    m_hold_change_ekin = ekin_before - ekin;
    m_Ekin = ekin;
    m_T = 2.0 * ekin / (kb_Eh * m_dof);
    if (m_verbosity >= 1)
        CurcumaLogger::info_fmt("Hold changed during the run: {} atom(s), {} bond length(s), DOF {}, Ekin removed {:.3e} Eh",
            m_held_list.size(), m_listed_bonds.size(), m_dof, m_hold_change_ekin);
    if (error)
        error->clear();
    return true;
}

int SimpleMD::heldRotationModes() const
{
    if (m_held_list.empty() || m_periodic_energy)
        return 0;
    // Held atoms define a point (one atom) or a line (collinear atoms); three non-collinear ones fix
    // every rotation. Tolerance 1e-6 A on the distance from the line.
    const Eigen::Vector3d p0 = m_eigen_geometry.row(m_held_list.front()).transpose();
    Eigen::Vector3d axis = Eigen::Vector3d::Zero();
    for (int a : m_held_list) {
        const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
        if (d.norm() > 1e-6) {
            axis = d.normalized();
            break;
        }
    }
    if (axis.squaredNorm() > 0.0) {
        for (int a : m_held_list) {
            const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
            if ((d - d.dot(axis) * axis).norm() > 1e-6)
                return 0;
        }
    }
    // Rank of the mobile atoms' inertia tensor about the point / about the axis.
    bool off_axis = false;
    Eigen::Vector3d line = axis;
    for (int a = 0; a < m_natoms; ++a) {
        if (isHeld(a))
            continue;
        const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
        if (line.squaredNorm() == 0.0) {
            if (d.norm() > 1e-6)
                line = d.normalized(); // single held atom: first direction found defines a candidate line
            continue;
        }
        if ((d - d.dot(line) * line).norm() > 1e-6) {
            off_axis = true;
            break;
        }
    }
    if (axis.squaredNorm() > 0.0) // collinear held atoms: only the rotation about their axis is free
        return off_axis ? 1 : 0;
    return off_axis ? 3 : 2;      // one held atom: 3 rotations, 2 if everything is on one line through it
}

void SimpleMD::RemoveHeldRotation()
{
    // Rigid rotation of the mobile atoms about the held point p (one held atom) or the held axis: the
    // angular momentum L = sum_i m_i (r_i - p) x v_i about p is conserved by the potential (the held
    // atom's constraint force acts AT p and exerts no torque about it), so it is removed like the COM
    // angular momentum in vacuum: omega = I^+ L, v_i -= omega x (r_i - p). For an axis u only the
    // component L.u is conserved: omega = (L.u / I_u) u.
    const int modes = heldRotationModes();
    if (modes == 0)
        return;
    const Eigen::Vector3d p0 = m_eigen_geometry.row(m_held_list.front()).transpose();
    Eigen::Vector3d axis = Eigen::Vector3d::Zero();
    for (int a : m_held_list) {
        const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
        if (d.norm() > 1e-6) {
            axis = d.normalized();
            break;
        }
    }
    Eigen::Vector3d L = Eigen::Vector3d::Zero();
    Eigen::Matrix3d inertia = Eigen::Matrix3d::Zero();
    for (int a = 0; a < m_natoms; ++a) {
        if (isHeld(a))
            continue;
        const double m = m_eigen_masses.data()[3 * a];
        const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
        const Eigen::Vector3d v = m_eigen_velocities.row(a).transpose();
        L += m * d.cross(v);
        inertia += m * (d.squaredNorm() * Eigen::Matrix3d::Identity() - d * d.transpose());
    }
    Eigen::Vector3d omega = Eigen::Vector3d::Zero();
    if (axis.squaredNorm() > 0.0) {
        const double Iu = axis.dot(inertia * axis);
        if (Iu > 1e-12)
            omega = (L.dot(axis) / Iu) * axis;
    } else {
        Eigen::JacobiSVD<Eigen::Matrix3d> svd(inertia, Eigen::ComputeFullU | Eigen::ComputeFullV);
        const double sv0 = svd.singularValues()(0);
        const double sv_tol = 1e-12 * std::max(sv0, 1e-300);
        Eigen::Vector3d inv_sv = Eigen::Vector3d::Zero();
        for (int k = 0; k < 3; ++k) {
            const double sv = svd.singularValues()(k);
            inv_sv(k) = (sv > sv_tol) ? 1.0 / sv : 0.0;
        }
        omega = svd.matrixV() * inv_sv.asDiagonal() * svd.matrixU().transpose() * L;
    }
    for (int a = 0; a < m_natoms; ++a) {
        if (isHeld(a))
            continue;
        const Eigen::Vector3d d = m_eigen_geometry.row(a).transpose() - p0;
        const Eigen::Vector3d dv = omega.cross(d);
        m_eigen_velocities(a, 0) -= dv(0);
        m_eigen_velocities(a, 1) -= dv(1);
        m_eigen_velocities(a, 2) -= dv(2);
    }
}

void SimpleMD::removeComMotion()
{
    if (m_rmrottrans <= 0)
        return;
    if (!m_held_list.empty()) {
        RemoveHeldRotation();
        return;
    }
    if (m_rmrottrans == 1)
        RemoveRotation();
    else if (m_rmrottrans == 2)
        RemoveRotations();
    else if (m_rmrottrans == 3) {
        RemoveRotations();
        RemoveRotation();
    }
}

void SimpleMD::zeroHeldGradient()
{
    for (int a : m_held_list)
        m_eigen_gradient.row(a).setZero();
}

bool SimpleMD::printDue() const
{
    if (m_step == 0)
        return false;
    if (m_print <= 0)
        return true; // every step (before F-MD: integer modulus by 0, SIGFPE)
    const int p = static_cast<int>(m_print);
    if (static_cast<double>(p) == m_print) {
        // integer fs: the pre-F-MD test unchanged. With dt < 1 fs it prints a grid time on every step whose truncated
        // time equals it (dt 0.5: steps 100 and 101 both give the 50 fs row). Kept on purpose: gfnff_d4_fused_c6
        // counts one row per step at dt 0.5 / print 1 and the project parsers tolerate the repeats (F-MD item 2).
        return static_cast<int>(m_step * m_dT) % p == 0;
    }
    // fractional fs: print when the step enters a new grid interval [k p, (k+1) p)
    return std::floor(m_step * m_dT / m_print) != std::floor((m_step - 1) * m_dT / m_print);
}

void SimpleMD::seedRandomEngine()
{
    // Claude Generated (Sep 2026): see the m_rng comment in the header. The geometry enters the
    // seed so that the walkers of a search differ without needing per-walker seed bookkeeping,
    // while a rerun of the SAME structure with the SAME -seed reproduces exactly. Coordinates are
    // quantised to 1e-6 Angstrom first: bitwise noise from a re-read file must not change the seed.
    std::size_t h = 1469598103934665603ULL;
    for (int i = 0; i < 3 * m_natoms; ++i) {
        const long long q = std::llround(m_eigen_geometry.data()[i] * 1e6);
        h ^= static_cast<std::size_t>(q) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    }
    m_rng.seed(static_cast<std::mt19937::result_type>(static_cast<std::size_t>(m_seed) ^ h));
}

void SimpleMD::InitVelocities(double scaling)
{
    seedRandomEngine();
    for (size_t i = 0; i < m_natoms; ++i) {
        // Claude Generated (Dec 2026): a held atom has an infinite mass, its velocity stays zero (a normal
        // distribution of width 0 is undefined behaviour in <random>, so it is not drawn at all).
        if (isHeld(static_cast<int>(i))) {
            m_eigen_velocities.row(i).setZero();
            continue;
        }
        // Claude Generated (Jun 2026): sample from m_T_init (initial
        // temperature) rather than m_T0 (thermostat target) so callers can
        // anneal into the target temperature or start cold/warm without
        // touching the thermostat target. m_T_init defaults to m_T0 when
        // -initial_temperature is not set (backward compatible).
        std::normal_distribution<double> distribution(0.0, std::sqrt(kb_Eh * m_T_init * m_eigen_inv_masses.data()[3 * i]));
        m_eigen_velocities.data()[3 * i + 0] = distribution(m_rng);
        m_eigen_velocities.data()[3 * i + 1] = distribution(m_rng);
        m_eigen_velocities.data()[3 * i + 2] = distribution(m_rng);
    }

    // Match per-step removal logic exactly so initial velocities are
    // consistent with what the integrator loop enforces each step.
    removeComMotion();
    EKin();
    // Normalize initial velocities to the requested sampling temperature.
    // When T_init == T0 (default): use two tight Berendson steps to remove
    // statistical fluctuations from the MB draw (original behavior).
    // When T_init != T0: simple velocity rescaling to exactly T_init — the
    // thermostat will then drive toward T0 during the run. Calling Berendson
    // here (which targets m_T0) would immediately destroy the T_init setting.
    if (m_T_init == m_T0) {
        double coupling = m_coupling;
        m_coupling = m_dT;
        Berendson();
        Berendson();
        EKin();
        m_coupling = coupling;
    } else if (m_T > 0.0) {
        double scale = std::sqrt(m_T_init / m_T);
        for (int i = 0; i < m_natoms; ++i) {
            m_eigen_velocities.data()[3 * i + 0] *= scale;
            m_eigen_velocities.data()[3 * i + 1] *= scale;
            m_eigen_velocities.data()[3 * i + 2] *= scale;
        }
        EKin();
    }

    // If RATTLE is active, project velocities onto constraint manifold
    // and rescale to target temperature using reduced DOF.
    // This prevents the initial temperature drop caused by SHAKE
    // removing kinetic energy from constrained DOF.
    if (constraintsActive()) {
        // Apply RATTLE velocity constraint: project out r_ij · v_ij for each constraint
        double max_mu = 10;
        int iter = 0;
        while (iter < m_rattle_maxiter) {
            iter++;
            int active = 0;
            for (auto bond : m_bond_constrained) {
                int i = bond.first.first, j = bond.first.second;
                double dx = m_eigen_geometry.data()[3 * i + 0] - m_eigen_geometry.data()[3 * j + 0];
                double dy = m_eigen_geometry.data()[3 * i + 1] - m_eigen_geometry.data()[3 * j + 1];
                double dz = m_eigen_geometry.data()[3 * i + 2] - m_eigen_geometry.data()[3 * j + 2];
                double dvx = m_eigen_velocities.data()[3 * i + 0] - m_eigen_velocities.data()[3 * j + 0];
                double dvy = m_eigen_velocities.data()[3 * i + 1] - m_eigen_velocities.data()[3 * j + 1];
                double dvz = m_eigen_velocities.data()[3 * i + 2] - m_eigen_velocities.data()[3 * j + 2];
                double distance_sq = dx * dx + dy * dy + dz * dz;
                double r = dx * dvx + dy * dvy + dz * dvz;
                double mu = -r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * distance_sq);
                while (std::abs(mu) > max_mu) mu /= 2;
                if (std::abs(mu) > m_rattle_tol_12) {
                    active = 1;
                    m_eigen_velocities.data()[3 * i + 0] += dx * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 1] += dy * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 2] += dz * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * j + 0] -= dx * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 1] -= dy * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 2] -= dz * mu * m_eigen_inv_masses.data()[3 * j];
                }
            }
            for (auto bond : m_bond_13_constrained) {
                int i = bond.first.first, j = bond.first.second;
                double dx = m_eigen_geometry.data()[3 * i + 0] - m_eigen_geometry.data()[3 * j + 0];
                double dy = m_eigen_geometry.data()[3 * i + 1] - m_eigen_geometry.data()[3 * j + 1];
                double dz = m_eigen_geometry.data()[3 * i + 2] - m_eigen_geometry.data()[3 * j + 2];
                double dvx = m_eigen_velocities.data()[3 * i + 0] - m_eigen_velocities.data()[3 * j + 0];
                double dvy = m_eigen_velocities.data()[3 * i + 1] - m_eigen_velocities.data()[3 * j + 1];
                double dvz = m_eigen_velocities.data()[3 * i + 2] - m_eigen_velocities.data()[3 * j + 2];
                double distance_sq = dx * dx + dy * dy + dz * dz;
                double r = dx * dvx + dy * dvy + dz * dvz;
                double mu = -r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * distance_sq);
                while (std::abs(mu) > max_mu) mu /= 2;
                if (std::abs(mu) > m_rattle_tol_13) {
                    active = 1;
                    m_eigen_velocities.data()[3 * i + 0] += dx * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 1] += dy * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 2] += dz * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * j + 0] -= dx * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 1] -= dy * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 2] -= dz * mu * m_eigen_inv_masses.data()[3 * j];
                }
            }
            if (active == 0) break;
        }
        // Rescale velocities to target temperature using reduced DOF
        EKin();
        double scale = std::sqrt(m_T0 / m_T);
        for (int i = 0; i < 3 * m_natoms; ++i) {
            m_eigen_velocities.data()[i] *= scale;
        }
        EKin();
    }
}

void SimpleMD::InitialiseWalls()
{
    /*
    { "wall_xl", 0},
    { "wall_yl", 0},
    { "wall_zl", 0},
    { "wall_x_min", 0},
    { "wall_x_max", 0},
    { "wall_y_min", 0},
    { "wall_y_max", 0},
    { "wall_z_min", 0},
    { "wall_z_max", 0},*/
    // Claude Generated 2025: Wall Boundary Parameters
    m_wall_spheric_radius = m_config.get<double>("wall_radius");
    m_wall_temp = m_config.get<double>("wall_temp");
    m_wall_beta = m_config.get<double>("wall_beta");

    m_wall_x_min = m_config.get<double>("wall_x_min");
    m_wall_x_max = m_config.get<double>("wall_x_max");
    m_wall_y_min = m_config.get<double>("wall_y_min");
    m_wall_y_max = m_config.get<double>("wall_y_max");
    m_wall_z_min = m_config.get<double>("wall_z_min");
    m_wall_z_max = m_config.get<double>("wall_z_max");
    // Claude Generated: Intelligent auto-sizing - only when boundaries are undefined or invalid
    double radius = 0;
    bool auto_configured = false;

    // Only auto-configure if bounds are completely undefined (0,0) or clearly invalid (max <= min)
    bool x_needs_config = (m_wall_x_min == 0 && m_wall_x_max == 0) || (m_wall_x_max <= m_wall_x_min);
    bool y_needs_config = (m_wall_y_min == 0 && m_wall_y_max == 0) || (m_wall_y_max <= m_wall_y_min);
    bool z_needs_config = (m_wall_z_min == 0 && m_wall_z_max == 0) || (m_wall_z_max <= m_wall_z_min);
    bool sphere_needs_config = (m_wall_spheric_radius == 0);

    if (x_needs_config || y_needs_config || z_needs_config || sphere_needs_config) {
        auto_configured = true;

        // Find actual molecular extent by analyzing all atom positions
        double min_x = 1e10, max_x = -1e10;
        double min_y = 1e10, max_y = -1e10;
        double min_z = 1e10, max_z = -1e10;
        double max_distance_from_origin = 0;

        for (int i = 0; i < m_natoms; ++i) {
            double x = m_eigen_geometry.data()[3 * i + 0];
            double y = m_eigen_geometry.data()[3 * i + 1];
            double z = m_eigen_geometry.data()[3 * i + 2];

            // Track coordinate ranges
            min_x = std::min(min_x, x);
            max_x = std::max(max_x, x);
            min_y = std::min(min_y, y);
            max_y = std::max(max_y, y);
            min_z = std::min(min_z, z);
            max_z = std::max(max_z, z);

            // Track maximum distance from origin for spherical walls
            double distance = std::sqrt(x * x + y * y + z * z);
            max_distance_from_origin = std::max(max_distance_from_origin, distance);
        }

        // Add safety margins (20% + 5 Å minimum)
        double margin_x = std::max(0.2 * (max_x - min_x), 5.0);
        double margin_y = std::max(0.2 * (max_y - min_y), 5.0);
        double margin_z = std::max(0.2 * (max_z - min_z), 5.0);
        double margin_sphere = std::max(0.2 * max_distance_from_origin, 5.0);

        // Only set boundaries that actually need configuration
        if (x_needs_config) {
            m_wall_x_min = min_x - margin_x;
            m_wall_x_max = max_x + margin_x;
        }
        if (y_needs_config) {
            m_wall_y_min = min_y - margin_y;
            m_wall_y_max = max_y + margin_y;
        }
        if (z_needs_config) {
            m_wall_z_min = min_z - margin_z;
            m_wall_z_max = max_z + margin_z;
        }

        // Set spherical radius with margin
        if (sphere_needs_config) {
            radius = max_distance_from_origin + margin_sphere;
        }
    }

    // Fallback to old box-based method if molecule geometry isn't available
    if (m_natoms == 0 && auto_configured) {
        std::vector<double> box = m_molecule.GetBox();
        if (x_needs_config) {
            m_wall_x_min = -box[0] * 0.75;
            m_wall_x_max = -1 * m_wall_x_min;
            radius = std::max(radius, box[0]);
        }
        if (y_needs_config) {
            m_wall_y_min = -box[1] * 0.75;
            m_wall_y_max = -1 * m_wall_y_min;
            radius = std::max(radius, box[1]);
        }
        if (z_needs_config) {
            m_wall_z_min = -box[2] * 0.75;
            m_wall_z_max = -1 * m_wall_z_min;
            radius = std::max(radius, box[2]);
        }
        radius += 5;
    }

    if (sphere_needs_config && m_wall_spheric_radius < radius) {
        m_wall_spheric_radius = radius;
    }
    if (m_wall_render) {
        if (m_verbosity >= 1)
            CurcumaLogger::raw("render walls");
        if (m_wall_type == 1) {
            Position x0 = Position{ m_wall_spheric_radius, 0, 0 };
            Position x1 = Position{ -m_wall_spheric_radius, 0, 0 };
            Position y0 = Position{ 0, m_wall_spheric_radius, 0 };
            Position y1 = Position{ 0, -m_wall_spheric_radius, 0 };
            Position z0 = Position{ 0, 0, m_wall_spheric_radius };
            Position z1 = Position{ 0, 0, -m_wall_spheric_radius };
            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(x1);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(y1);
            m_molecule.addBorderPoint(z0);
            m_molecule.addBorderPoint(z1);

            double intermedia = 1 / sqrt(2.0) * m_wall_spheric_radius;
            x0 = Position{ intermedia, intermedia, 0 };
            y0 = Position{ 0, intermedia, intermedia };
            z0 = Position{ intermedia, 0, intermedia };

            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(z0);
            x0 = Position{ -intermedia, -intermedia, 0 };
            y0 = Position{ 0, -intermedia, -intermedia };
            z0 = Position{ -intermedia, 0, -intermedia };
            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(z0);
            x0 = Position{ -intermedia, intermedia, 0 };
            y0 = Position{ 0, -intermedia, intermedia };
            z0 = Position{ -intermedia, 0, intermedia };
            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(z0);
            x0 = Position{ intermedia, -intermedia, 0 };
            y0 = Position{ 0, intermedia, -intermedia };
            z0 = Position{ intermedia, 0, -intermedia };
            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(z0);
            intermedia = 1 / sqrt(3.0) * m_wall_spheric_radius;

            x0 = Position{ intermedia, intermedia, intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ -intermedia, intermedia, intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ intermedia, -intermedia, intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ intermedia, intermedia, -intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ -intermedia, intermedia, -intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ intermedia, -intermedia, -intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ -intermedia, -intermedia, intermedia };
            m_molecule.addBorderPoint(x0);
            x0 = Position{ -intermedia, -intermedia, -intermedia };
            m_molecule.addBorderPoint(x0);
        } else if (m_wall_type == 2) {
            Position x0 = Position{ m_wall_x_min, 0, 0 };
            Position x1 = Position{ m_wall_x_max, 0, 0 };
            Position y0 = Position{ 0, m_wall_y_min, 0 };
            Position y1 = Position{ 0, m_wall_y_max, 0 };
            Position z0 = Position{ 0, 0, m_wall_z_min };
            Position z1 = Position{ 0, 0, m_wall_z_max };

            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(x1);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(y1);
            m_molecule.addBorderPoint(z0);
            m_molecule.addBorderPoint(z1);

            x0 = Position{ m_wall_x_min, m_wall_y_min, 0 };
            x1 = Position{ m_wall_x_max, m_wall_y_max, 0 };
            y0 = Position{ m_wall_x_min, 0, m_wall_z_min };
            y1 = Position{ m_wall_x_max, 0, m_wall_z_min };
            z0 = Position{ 0, m_wall_y_min, m_wall_z_min };
            z1 = Position{ 0, m_wall_y_max, m_wall_z_max };

            m_molecule.addBorderPoint(x0);
            m_molecule.addBorderPoint(x1);
            m_molecule.addBorderPoint(y0);
            m_molecule.addBorderPoint(y1);
            m_molecule.addBorderPoint(z0);
            m_molecule.addBorderPoint(z1);

            x0 = Position{ m_wall_x_min, m_wall_y_min, m_wall_z_min };
            m_molecule.addBorderPoint(x0);
        }
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A6): one decision, one source of truth. The energy is
    // periodic only if the method says so after setMolecule() (EnergyCalculator::hasPeriodicEnergy(); a GPU
    // GFN-FF with a cell has already fallen back to the CPU method there). Then a box container with
    // wall_potential pbc needs no clearance test and no reflection: applyPeriodicBoundaryConditions() does the
    // wrap (one lattice vector per fragment) and wrapIntoContainer() is skipped. A sphere has no lattice and
    // keeps the container rule. Logging only below; the fallback path is unchanged bit for bit.
    {
        const bool periodic_energy = m_periodic_energy; // A6b: cached after setMolecule() in Initialise()
        m_wall_wrap_by_cell = m_wall_wrap && m_wall_type == 2 && periodic_energy;
        if (m_wall_wrap_by_cell) {
            const Eigen::Matrix3d cell = m_molecule.getUnitCell();
            const double tol = 1e-6; // Angstrom
            const bool box_is_cell = std::abs(m_wall_x_min) < tol && std::abs(m_wall_y_min) < tol && std::abs(m_wall_z_min) < tol
                && std::abs(m_wall_x_max - cell(0, 0)) < tol && std::abs(m_wall_y_max - cell(1, 1)) < tol
                && std::abs(m_wall_z_max - cell(2, 2)) < tol;
            if (m_verbosity >= 1) {
                CurcumaLogger::info(fmt::format("wall_potential pbc: energy of method {} is periodic in the unit cell; "
                                                "the wrap is the cell wrap (no clearance test, no reflection)",
                    m_method));
                if (!box_is_cell)
                    CurcumaLogger::warn(fmt::format(
                        "wall_potential pbc: container bounds [{:.4f},{:.4f}] x [{:.4f},{:.4f}] x [{:.4f},{:.4f}] A differ from "
                        "the unit cell [0,{:.4f}] x [0,{:.4f}] x [0,{:.4f}] A; the cell defines the periodicity, the bounds are ignored",
                        m_wall_x_min, m_wall_x_max, m_wall_y_min, m_wall_y_max, m_wall_z_min, m_wall_z_max,
                        cell(0, 0), cell(1, 1), cell(2, 2)));
            }
        } else if (m_wall_wrap && m_verbosity >= 1) {
            CurcumaLogger::warn(fmt::format("wall_potential pbc: energy of method {} is not periodic{}; "
                                            "wrap uses the clearance/reflection fallback",
                m_method,
                m_wall_type == 1 ? " (spherical container, no lattice)"
                                 : (m_has_pbc ? " (the method ignores the unit cell)" : " (no unit cell)")));
        }
        // A6b: with a cell and a non-periodic energy the cell wrap is skipped (the energy is translation
        // invariant, a wrap only risks landing on another molecule), and the COM/rotation removal is the
        // vacuum one (angular momentum is conserved without wraps). The container wrap above is unchanged.
        if (m_has_pbc && !periodic_energy && m_verbosity >= 1) {
            CurcumaLogger::warn(fmt::format("unit cell set but the energy of method {} is not periodic: coordinates "
                                            "are not wrapped into the cell",
                m_method));
        }
    }

    // Claude Generated: Store wall configuration info for PrintStatus() display
    // Claude Generated 2025: Wall Configuration
    m_wall_geometry = m_config.get<std::string>("wall_type");
    m_wall_potential_type = m_config.get<std::string>("wall_potential");
    m_wall_auto_configured = auto_configured;

    // Calculate molecular density within wall boundaries
    if (m_wall_geometry == "rect" && (m_wall_x_max > m_wall_x_min) && (m_wall_y_max > m_wall_y_min) && (m_wall_z_max > m_wall_z_min)) {
        double volume = (m_wall_x_max - m_wall_x_min) * (m_wall_y_max - m_wall_y_min) * (m_wall_z_max - m_wall_z_min);
        m_molecular_density = 1.0 / volume; // molecules per Å³
    } else if (m_wall_geometry == "spheric" && m_wall_spheric_radius > 0) {
        double volume = (4.0 / 3.0) * pi * m_wall_spheric_radius * m_wall_spheric_radius * m_wall_spheric_radius;
        m_molecular_density = 1.0 / volume; // molecules per Å³
    }
    // Claude Generated: Wall configuration summary in PrintStatus() - show once every 10000 steps
    if (m_wall_geometry != "none" && m_wall_geometry != "" && m_verbosity >= 1) {
        std::cout << "\n--- Wall Setup ---\n";
        std::cout << "Geometry: " << m_wall_geometry << " | Potential: " << m_wall_potential_type;
        if (m_wall_auto_configured)
            std::cout << " (auto-sized)";
        std::cout << "\n";

        if (m_wall_geometry == "spheric") {
            std::cout << "Radius: " << m_wall_spheric_radius << " Å";
            if (m_molecular_density > 0) {
                std::cout << " | Density: " << m_molecular_density * 1e3 << " molecules/nm" SYM_CUBE;
            }
        } else if (m_wall_geometry == "rect") {
            double volume = (m_wall_x_max - m_wall_x_min) * (m_wall_y_max - m_wall_y_min) * (m_wall_z_max - m_wall_z_min);
            std::cout << "Bounds: [" << m_wall_x_min << "," << m_wall_x_max << "] x ["
                      << m_wall_y_min << "," << m_wall_y_max << "] x ["
                      << m_wall_z_min << "," << m_wall_z_max << "] Å";
            std::cout << " | Vol: " << volume << " Å" SYM_CUBE;
            if (m_molecular_density > 0) {
                std::cout << " | Density: " << m_molecular_density * 1e3 << " molecules/nm" SYM_CUBE;
            }
        }

        if (m_wall_violation_count > 0) {
            std::cout << " | Violations: " << m_wall_violation_count << "/" << m_natoms << " atoms";
        }
        std::cout << "\n---------------------------------\n";
    }
}

nlohmann::json SimpleMD::WriteRestartInformation()
{
    nlohmann::json restart;
    restart["method"] = m_method;
    restart["thermostat"] = m_thermostat;
    restart["dT"] = m_dT;
    restart["MaxTime"] = m_maxtime;
    restart["T"] = m_T0;
    restart["currentStep"] = m_currentStep;
    restart["seed"] = m_seed;
    restart["velocities"] = Tools::Geometry2String(m_eigen_velocities);
    restart["geometry"] = Tools::Geometry2String(m_eigen_geometry);
    restart["gradient"] = Tools::Geometry2String(m_eigen_gradient);
    restart["rmrottrans"] = m_rmrottrans;
    restart["nocenter"] = m_nocenter;
    restart["COM"] = m_COM;
    restart["average_T"] = m_aver_Temp;
    restart["average_Epot"] = m_aver_Epot;
    restart["average_Ekin"] = m_aver_Ekin;
    restart["average_Etot"] = m_aver_Etot;
    restart["average_Virial"] = m_average_virial_correction;
    restart["average_Wall"] = m_average_wall_potential;
    // Nov 2026 (N2): cell and barostat state (the cell of the molecule, also without a barostat when one is set)
    if (m_has_pbc) {
        const Eigen::Matrix3d cell = m_molecule.getUnitCell();
        json c = json::array();
        for (int r = 0; r < 3; ++r)
            for (int k = 0; k < 3; ++k)
                c.push_back(cell(r, k));
        restart["cell"] = c;
    }
    if (m_barostat_type != BarostatType::None) {
        restart["barostat"] = m_barostat;
        restart["pressure"] = m_pressure0_bar;
        restart["tau_p"] = m_tau_p;
        restart["compressibility"] = m_compressibility;
        restart["pcoupl_interval"] = m_pcoupl_interval;
        restart["pcoupl_calls"] = m_pcoupl_calls;
        restart["pcoupl_events"] = m_pcoupl_events;
        restart["average_P"] = m_aver_pressure_bar;
    }

    restart["rattle"] = m_rattle;
    restart["rattle_maxiter"] = m_rattle_maxiter;
    restart["rattle_dynamic_tol_iter"] = m_rattle_dynamic_tol_iter;

    restart["coupling"] = m_coupling;
    restart["MaxTopoDiff"] = m_max_top_diff;
    restart["impuls"] = m_impuls;
    restart["impuls_scaling"] = m_impuls_scaling;
    restart["respa"] = m_respa;
    restart["rm_COM"] = m_rm_COM;
    restart["mtd"] = m_mtd;
    restart["rmsd_mtd"] = m_rmsd_mtd;
    restart["chainlength"] = m_chain_length;
    restart["eta"] = m_eta;
    restart["xi"] = Tools::DoubleVector2String(m_xi);
    restart["Q"] = Tools::DoubleVector2String(m_Q);

    if (m_rmsd_mtd) {
        restart["rmsd_mtd_scheme_version"] = 2;  // Claude Generated (Jul 2026): strided soft-counter format
        restart["rmsd_mtd_scheme"] = m_rmsd_mtd_scheme;
        restart["k_rmsd"] = m_k_rmsd;
        restart["alpha_rmsd"] = m_alpha_rmsd;
        restart["mtd_steps"] = m_mtd_steps;
        restart["rmsd_econv"] = m_rmsd_econv;
        restart["wtmtd"] = m_wtmtd;
        restart["rmsd_DT"] = m_rmsd_DT;
        // Claude Generated (Jul 2026): record the path the hills file was ACTUALLY written to.
        // Every writer of ".mtd.xyz" goes through outputPath(), so under BMT the file lives in
        // "<basename>.<keyword>.<timestamp>/". Storing the bare name here made every restart point
        // at a non-existent CWD path -> the reload in Initialise() threw an uncaught
        // std::runtime_error ("File not found") and the whole run aborted with exit 1.
        restart["rmsd_ref_file"] = outputPath(Basename() + ".mtd.xyz");
        restart["counter"] = m_bias_structure_count;
        restart["rmsd_atoms"] = m_rmsd_atoms;
        std::vector<json> bias(m_bias_structure_count);
        for (const auto & m_bias_thread : m_bias_threads) {
            for (const auto& stored_bias : m_bias_thread->getBias()) {
                bias[stored_bias["index"]] = stored_bias;
            }
        }
        json bias_restart;
        for (int i = 0; i < bias.size(); ++i) {
            bias_restart[i] = bias[i];
        }
        restart["bias"] = bias_restart;
    }
    if (m_rattle) {
        json constrains;
        if (m_rattle_12) {
            json constrains_12;
            for (int i = 0; i < m_bond_constrained.size(); ++i) {
                json element;
                element["i"] = m_bond_constrained[i].first.first;
                element["j"] = m_bond_constrained[i].first.second;
                element["d"] = m_bond_constrained[i].second;

                constrains_12[i] = element;
            }
            constrains["constrain_12"] = true;
            constrains["num_constrain_12"] = m_bond_constrained.size();
            constrains["constrains_12"] = constrains_12;
        }

        if (m_rattle_13) {
            json constrains_13;
            for (int i = 0; i < m_bond_13_constrained.size(); ++i) {
                json element;
                element["i"] = m_bond_13_constrained[i].first.first;
                element["j"] = m_bond_13_constrained[i].first.second;
                element["d"] = m_bond_13_constrained[i].second;

                constrains_13[i] = element;
            }
            constrains["constrain_13"] = true;
            constrains["num_constrain_13"] = m_bond_13_constrained.size();
            constrains["constrains_13"] = constrains_13;
        }
        restart["constrains"] = constrains;
    }
    return restart;
};

bool SimpleMD::LoadRestartInformation()
{
    if (!Restart())
        return false;
    StringList files = RestartFiles();
    int error = 0;
    for (const auto& f : files) {
        std::ifstream file(f);
        json restart;
        try {
            file >> restart;
        } catch ([[maybe_unused]] json::type_error& e) {
            error++;
            continue;
        } catch ([[maybe_unused]] json::parse_error& e) {
            error++;
            continue;
        }

        json md;
        try {
            md = restart[MethodName()[0]];
        } catch ([[maybe_unused]] json::type_error& e) {
            error++;
            continue;
        }
        return LoadRestartInformation(md);
    }
    return true;
};

bool SimpleMD::LoadRestartInformation(const json& state_in)
{
    // Claude Generated (Nov 2026): the reads below are state["key"] inside try/catch(type_error), which only works on a
    // NON-const json: a missing key then yields null and the conversion throws. On a const json, operator[] with a missing
    // key is undefined behaviour (it dereferences end()): hand-written restart files without e.g. "thermostat" crashed
    // at random (about 1 run in 20). Work on a local copy.
    json state = state_in;
    // Claude Generated 2025: Validate restart data before parsing
    auto validation = validateRestartData(state,
        {"method", "geometry", "velocities"},  // required fields
        {"geometry", "velocities", "xi", "Q"}); // fields to validate for doubles

    if (!validation.valid) {
        std::cerr << "\033[1;31m[ERROR]\033[0m Restart file validation failed: "
                  << validation.error_message << std::endl;
        std::cerr << "\033[1;33m[WARNING]\033[0m Starting fresh simulation instead." << std::endl;
        return false;
    }

    std::string geometry, velocities, constrains, xi, Q;

    try {
        m_method = state["method"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_dT = state["dT"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_maxtime = state["MaxTime"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_rmrottrans = state["rmrottrans"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_nocenter = state["nocenter"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_COM = state["COM"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_T0 = state["T"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_currentStep = state["currentStep"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_aver_Epot = state["average_Epot"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_aver_Ekin = state["average_Ekin"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_aver_Etot = state["average_Etot"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        m_aver_Temp = state["average_T"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_average_virial_correction = state["average_Virial"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_average_wall_potential = state["average_Wall"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    // Nov 2026 (N2): the cell of the saved state (a barostat run changes it) and the barostat state
    if (state.contains("cell") && state["cell"].is_array() && state["cell"].size() == 9) {
        Eigen::Matrix3d cell;
        for (int r = 0; r < 3; ++r)
            for (int k = 0; k < 3; ++k)
                cell(r, k) = state["cell"][3 * r + k].get<double>();
        m_molecule.setUnitCell(cell, true);
    }
    if (state.contains("barostat") && state["barostat"].is_string()) {
        m_barostat = state["barostat"].get<std::string>();
        m_pressure0_bar = state.value("pressure", m_pressure0_bar);
        m_tau_p = state.value("tau_p", m_tau_p);
        m_compressibility = state.value("compressibility", m_compressibility);
        m_pcoupl_interval = std::max(1, state.value("pcoupl_interval", m_pcoupl_interval));
        m_pcoupl_calls = state.value("pcoupl_calls", 0L);
        m_pcoupl_events = state.value("pcoupl_events", 0L);
        m_aver_pressure_bar = state.value("average_P", 0.0);
    }

    try {
        m_coupling = state["coupling"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_respa = state["respa"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_eta = state["eta"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_thermostat = state["thermostat"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        geometry = state["geometry"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        velocities = state["velocities"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        xi = state["xi"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    try {
        Q = state["Q"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_mtd = state["mtd"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    try {
        m_rattle = state["rattle"];
    } catch ([[maybe_unused]] json::type_error& e) {
    }
    if(m_rattle)
    {
        try {
            m_rattle_tol_12 = state["rattle_tol_12"];
        } catch ([[maybe_unused]] json::type_error& e) {
        }

        try {
            m_rattle_tol_13 = state["rattle_tol_13"];
        } catch (json::type_error& e) {
        }
        try {
            m_rattle_maxiter = state["rattle_maxiter"];
        } catch ([[maybe_unused]] json::type_error& e) {
        }

        try {
            m_rattle_dynamic_tol = state["rattle_dynamic_tol"];
        } catch ([[maybe_unused]] json::type_error& e) {
        }

        try {
            m_rattle_dynamic_tol_iter = state["rattle_dynamic_tol_iter"];
        } catch ([[maybe_unused]] json::type_error& e) {
        }
    }
    try {
        m_seed = state["seed"];
    } catch (json::type_error& e) {
    }
    try {
        m_rmsd_mtd = state["rmsd_mtd"];
        if (m_rmsd_mtd) {
            // Claude Generated (Jul 2026): reject a legacy (v1) bias when running the strided scheme --
            // old integer visit counters are not comparable to the strided soft counter, so drop the
            // old bias pool (the trajectory restart above still applies) rather than misinterpret it.
            int mtd_ver = state.value("rmsd_mtd_scheme_version", 1);
            if (m_rmsd_mtd_scheme != "legacy" && mtd_ver < 2) {
                CurcumaLogger::error("Restart holds a legacy (v1) counter-scheme RMSD-MTD bias, "
                    "incompatible with the strided soft counter; the old bias pool was NOT loaded. "
                    "Re-run with -rmsd_mtd_scheme legacy to reuse it, or continue with a fresh bias.");
                return false;
            }
            m_k_rmsd = state["k_rmsd"];
            m_alpha_rmsd = state["alpha_rmsd"];
            m_mtd_steps = state["mtd_steps"];
            m_rmsd_econv = state["rmsd_econv"];
            m_wtmtd = state["wtmtd"];
            m_rmsd_DT = state["rmsd_DT"];
            m_rmsd_ref_file = state["rmsd_ref_file"];
            m_bias_json = state["bias"];
        }
    } catch ([[maybe_unused]] json::type_error& e) {
    }

    // Claude Generated 2025: Robust parsing of restart data with error handling
    if (!geometry.empty()) {
        try {
            Tools::String2Geometry(m_eigen_geometry, geometry);
        } catch (const std::invalid_argument& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Malformed geometry data in restart file (e.g., truncated NaN values). Ignoring restart geometry." << std::endl;
            return false;
        } catch (const std::out_of_range& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Out-of-range geometry values in restart file. Ignoring restart geometry." << std::endl;
            return false;
        }
    }

    if (!velocities.empty()) {
        try {
            Tools::String2Geometry(m_eigen_velocities, velocities);
        } catch (const std::invalid_argument& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Malformed velocity data in restart file (e.g., truncated NaN values). Ignoring restart velocities." << std::endl;
            return false;
        } catch (const std::out_of_range& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Out-of-range velocity values in restart file. Ignoring restart velocities." << std::endl;
            return false;
        }
    }

    if (!xi.empty()) {
        try {
            m_xi = Tools::String2DoubleVec(xi, "|");
        } catch (const std::invalid_argument& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Malformed thermostat xi data in restart file. Ignoring restart xi." << std::endl;
            return false;
        }
    }

    if (!Q.empty()) {
        try {
            m_Q = Tools::String2DoubleVec(Q, "|");
        } catch (const std::invalid_argument& e) {
            std::cerr << "\033[1;33m[WARNING]\033[0m Malformed thermostat Q data in restart file. Ignoring restart Q." << std::endl;
            return false;
        }
    }

    try {
        if (state.contains("constrains")) {
            const json& constrains = state["constrains"];

            if (constrains.contains("constrain_12") && constrains["constrain_12"].get<bool>()) {
                m_bond_constrained.clear();
                int num_constrain_12 = constrains["num_constrain_12"];
                const json& constrains_12 = constrains["constrains_12"];

                for (int i = 0; i < num_constrain_12; ++i) {
                    int i_index = constrains_12[i]["i"].get<int>();
                    int j_index = constrains_12[i]["j"].get<int>();
                    double distance = constrains_12[i]["d"].get<double>();
                    m_bond_constrained.emplace_back(std::make_pair(i_index, j_index), distance);
                    std::cout << "1,2: " << i_index << " " << j_index << " " << distance << " ";
                }
            }

            if (constrains.contains("constrain_13") && constrains["constrain_13"].get<bool>()) {
                m_bond_13_constrained.clear();
                int num_constrain_13 = constrains["num_constrain_13"];
                const json& constrains_13 = constrains["constrains_13"];

                for (int i = 0; i < num_constrain_13; ++i) {
                    int i_index = constrains_13[i]["i"].get<int>();
                    int j_index = constrains_13[i]["j"].get<int>();
                    double distance = constrains_13[i]["d"].get<double>();
                    m_bond_13_constrained.emplace_back(std::make_pair(i_index, j_index), distance);
                    std::cout << "1,3: " << i_index << " " << j_index << " " << distance << " ";
                }
            }
        }
    } catch ([[maybe_unused]] json::type_error& e) {
        std::cerr << e.what() << '\n';
    }

    m_restart = !geometry.empty() && !velocities.empty();

    return true;
}

// Claude Generated 2026 - Stepwise MD refactor (Qurcuma interactive simulation)
// start() previously contained setup + loop + cleanup in one monolithic block.
// It is now split into prepareRun() / step() / finalizeRun() so external
// callers (e.g. the qurcuma GUI worker) can drive the MD integration one step
// at a time and inject per-step perturbations between steps.
void SimpleMD::start()
{
    prepareRun();
    if (!m_run_prepared)
        return;
    while (step()) {
        // step() returns false when the simulation should terminate
    }
    finalizeRun();
}

// Claude Generated (Sep 2026): plain-language reason for stopReason(), so a driver
// can tell the user whether the run finished or fell apart. ASCII only (see the
// no-UTF-symbols rule in CLAUDE.md).
std::string SimpleMD::stopReasonText() const
{
    switch (m_stop_reason) {
    case StopReason::Running:
        return "still running";
    case StopReason::NotPrepared:
        return "not started (prepareRun was not called)";
    case StopReason::MaxTime:
        return "simulation time reached";
    case StopReason::StopFile:
        return "a 'stop' file was found in the working directory";
    case StopReason::Unstable:
        return "dynamics became unstable (NaN or Inf in gradient, velocities or energy)";
    case StopReason::EpotAbort:
        return "aborted: the mean potential energy left its allowed window (epot_abort)";
    case StopReason::TempAbort:
        return "aborted: the mean temperature ran away from the target (temp_abort)";
    case StopReason::TopoCheck:
        return "aborted: the molecule broke into more fragments than it started with (topo_check)";
    }
    return "unknown";
}

void SimpleMD::prepareRun()
{
    if (m_initialised == false) {
        m_run_prepared = false;
        return;
    }
    m_run_aborted = false;
    m_stop_reason = StopReason::Running;
    m_run_states.clear();
    m_eeq_p2_implausible0 = EEQSolver::phase2ImplausibleCount();   // Dec 4, 2026: baseline of the EEQ reject counters
    m_eeq_p2_ratio0 = EEQSolver::phase2RatioRejectCount();

    auto unix_timestamp = std::chrono::seconds(std::time(nullptr));
    m_unix_started = std::chrono::milliseconds(unix_timestamp).count();

    // Claude Generated 2025: Thermostat selection - Enum-based switch
    auto thermo_it = thermostat_map.find(m_thermostat);
    ThermostatType thermo = (thermo_it != thermostat_map.end()) ? thermo_it->second : ThermostatType::CSVR;

    switch (thermo) {
        case ThermostatType::CSVR:
            CitationRegistry::cite("csvr");
            ThermostatFunction = [this] { CSVR(); };
            break;
        case ThermostatType::Berendsen:
            CitationRegistry::cite("berendsen");
            ThermostatFunction = [this] { Berendson(); };
            break;
        case ThermostatType::Andersen:
            if (m_verbosity >= 1)
                fmt::print(fg(fmt::color::green) | fmt::emphasis::bold, "\nUsing Andersen Thermostat\n ... \n\n");
            ThermostatFunction = [this] { Andersen(); };
            break;
        case ThermostatType::NoseHover:
            if (m_verbosity >= 1)
                fmt::print(fg(fmt::color::green) | fmt::emphasis::bold, "\nUsing Nosé-Hoover-Chain Thermostat\n ... \n\n");
            ThermostatFunction = [this] { NoseHover(); };
            break;
        case ThermostatType::None:
            // No thermostat
            break;
    }

    if (thermo == ThermostatType::None) {
        ThermostatFunction = [this] { None(); };
        if (m_verbosity >= 1)
            CurcumaLogger::raw("No Thermostat applied\n");
    }

    m_Epot = Energy();
    zeroHeldGradient(); // Claude Generated (Dec 2026)
    if (m_umbrella_q_on) { // Claude Generated 2026: the first half-kick sees the restraint too
        ApplyExtraPotential();
        m_umbrella_q_file.close();
        m_umbrella_q_file.open(outputPath(Basename() + ".umbrella_q.csv"));
        m_umbrella_q_file << "step,time_fs,q_A,d_ij_A,d_ik_A,W_Eh,Epot_Eh,Ekin_Eh\n";
    }
    if (m_umbrella_cv_on) { // Claude Generated 2026: as umbrella_q
        ApplyExtraPotential();
        m_umbrella_cv_file.close();
        m_umbrella_cv_file.open(outputPath(Basename() + ".umbrella_cv.csv"));
        if (m_umbrella_cv.type == UmbrellaCV::Dihedral)
            m_umbrella_cv_file << "step,time_fs,cv_deg,dphi_deg,W_Eh,Epot_Eh,Ekin_Eh\n";
        else if (m_umbrella_cv.type == UmbrellaCV::Com)
            m_umbrella_cv_file << "step,time_fs,cv_A,d_com_A,unused,W_Eh,Epot_Eh,Ekin_Eh\n";
        else if (m_umbrella_cv.type == UmbrellaCV::Sum)
            m_umbrella_cv_file << "step,time_fs,cv_A,d_ij_A,d_kl_A,W_Eh,Epot_Eh,Ekin_Eh\n";
        else
            m_umbrella_cv_file << "step,time_fs,cv_A,d_ij_A,d_ik_A,W_Eh,Epot_Eh,Ekin_Eh\n";
    }
    EKin();
    // Claude Generated (Sep 13, 2026): the conserved total is Epot + Ekin + Wall. Epot stays the
    // PURE force-field energy (ConfSearch, optimisers and energy printouts rank on it), so the
    // wall contribution is added here and never into Epot. At t=0 no wall energy has been
    // evaluated yet and the wall force is not part of the starting gradient either, so the wall
    // term of this row is 0 - the same number the table's Wall column prints.
    m_Etot = m_Epot + m_Ekin + m_wall_potential;
    AverageQuantities();
    m_step = 0;
    if (m_umbrella_q_on)
        WriteUmbrellaQ(0, m_currentStep);
    if (m_umbrella_cv_on)
        WriteUmbrellaCV(0, m_currentStep);

    // Claude Generated (2026): start the global ramp from the initial setpoint and resolve the
    // thermal regions (atom indices + default complement). A fresh prepareRun() clears any prior
    // manual override so a re-run honours the schedule.
    m_global_ramp.idx = 0;
    m_global_ramp.seg_start_step = 0;
    m_global_ramp.seg_start_T = m_T0;
    m_global_ramp.overridden = false;
    ResolveThermalRegions();
    if (!m_thermal_regions.empty()) {
        auto thermo_it_r = thermostat_map.find(m_thermostat);
        if (thermo_it_r != thermostat_map.end() && thermo_it_r->second == ThermostatType::NoseHover)
            CurcumaLogger::warn("Thermal regions: Nose-Hoover regional thermostatting is not supported; "
                                "applying the global Nose-Hoover chain to all atoms (region targets ignored).");
    }

    // Claude Generated (Jun 2026): reference state for the opt-in robustness gates.
    // epot_ref is the bare starting potential; the topology check interval defaults to dump.
    m_epot_ref = m_Epot;
    m_topo_check_every = (m_topo_check_interval > 0) ? m_topo_check_interval : m_dump;

    // Claude Generated (Jun 2026): when freezing inherited hill heights, record the counters of
    // every bias structure already in the shared pool at this run's start. Those structures then
    // contribute at a fixed height for the whole run (and are not bumped by it), so only this run's
    // own deposits grow -> the cumulative bias force no longer escalates run after run.
    m_frozen_height.clear();
    if (m_shared_pool && m_freeze_inherited) {
        for (const auto& bs : m_shared_pool->snapshot())
            m_frozen_height[bs.index] = bs.counter;
    }

    // WP-S2 (May 2026): open per-step diagnostics JSONL file
    if (m_md_diagnostics) {
        m_diag_writer = std::make_unique<MDDiagnosticsWriter>(Basename() + ".diag.jsonl");
        if (!m_diag_writer->isOpen()) {
            CurcumaLogger::warn("MD diagnostics requested but JSONL file could not be opened - disabled");
            m_md_diagnostics = false;
            m_diag_writer.reset();
        }
    }

    if (m_hb_log_frequency > 0)
        SetupHydrogenBondLog();

    // WP-P1 (May 2026): force per-phase timing collection when diagnostics-timing is on
    if (m_md_diagnostics && m_md_diagnostics_timing && m_interface) {
        m_interface->setForcePhaseTiming(true);
    }

    WriteGeometry();
#ifdef USE_Plumed
    // Claude Generated 2026: Rewrite FILE= paths in plumed.dat content to route output into BMT/plumed-files.
    // PLUMED's FILE= directives (e.g. FILE=COLVAR, FILE=HILLS) write to CWD by default.
    // When BMT is active and -no_plumed_redirect is not set, this function prepends the
    // plumed-files subdirectory path to each FILE= value, so all PLUMED output lands in
    // BMT/Basename.plumed_files/ instead of cluttering CWD.
    // Absolute paths and paths already containing '/' are left unchanged.
    auto rewritePlumedDatPaths = [](const std::string& content, const std::string& plumed_dir) -> std::string {
        if (plumed_dir.empty())
            return content;

        std::string result;
        std::istringstream stream(content);
        std::string line;
        while (std::getline(stream, line)) {
            size_t pos = 0;
            while ((pos = line.find("FILE=", pos)) != std::string::npos) {
                // Don't match FILE= inside a word (e.g. PROFILE=)
                if (pos > 0 && std::isalpha(static_cast<unsigned char>(line[pos - 1]))) {
                    pos += 5; // skip past "FILE=" and continue searching
                    continue;
                }
                size_t value_start = pos + 5; // past "FILE="
                // Handle quoted values: FILE="name"
                bool quoted = false;
                if (value_start < line.size() && line[value_start] == '"') {
                    quoted = true;
                    value_start++;
                }
                // Find end of filename (whitespace, comma, closing quote, or end of line)
                size_t value_end = value_start;
                while (value_end < line.size() &&
                       line[value_end] != ' ' && line[value_end] != '\t' &&
                       line[value_end] != ',' && line[value_end] != '\n' &&
                       (!quoted || line[value_end] != '"')) {
                    value_end++;
                }
                std::string filename = line.substr(value_start, value_end - value_start);
                // Don't rewrite absolute paths or paths already containing directory separators
                if (!filename.empty() && filename[0] != '/' && filename.find('/') == std::string::npos) {
                    std::string new_path = plumed_dir + "/" + filename;
                    if (quoted) {
                        line.replace(value_start - 1, value_end - value_start + 2, "\"" + new_path + "\"");
                    } else {
                        line.replace(value_start, value_end - value_start, new_path);
                    }
                    // One FILE= rewrite per line is sufficient for typical plumed.dat syntax
                    break;
                }
                pos = value_end;
            }
            result += line;
            result += '\n';
        }
        return result;
    };
    if (m_mtd) {
        m_plumedmain = plumed_create();
        int real_precision = 8;
        double energyUnits = 2625.5;
        // Bug fix (Sep 2026): was 10 (inverted Bohr-scale guess); curcuma's MD geometry/gradient
        // arrays are Angstrom-based, and PLUMED expects the code->nm conversion factor here, i.e.
        // Angstrom->nm = 0.1, not its reciprocal. Confirmed empirically: a DISTANCE COLVAR was
        // off by exactly 10x vs the coordinate-derived value before this fix.
        double lengthUnits = CurcumaUnit::Length::angstrom_to_nm(1.0); // = 0.1
        double timeUnits = 1e-3;
        double massUnits = 1;
        double chargeUnit = 1;
        int restart = m_restart;
        plumed_cmd(m_plumedmain, "setRealPrecision", &real_precision); // Pass a pointer to an integer containing the size of a real number (4 or 8)
        plumed_cmd(m_plumedmain, "setMDEnergyUnits", &energyUnits); // Pass a pointer to the conversion factor between the energy unit used in your code and kJ mol-1
        plumed_cmd(m_plumedmain, "setMDLengthUnits", &lengthUnits); // Pass a pointer to the conversion factor between the length unit used in your code and nm
        plumed_cmd(m_plumedmain, "setMDTimeUnits", &timeUnits); // Pass a pointer to the conversion factor between the time unit used in your code and ps
        plumed_cmd(m_plumedmain, "setNatoms", &m_natoms); // Pass a pointer to the number of atoms in the system to plumed
        plumed_cmd(m_plumedmain, "setMDEngine", "curcuma");
        plumed_cmd(m_plumedmain, "setMDMassUnits", &massUnits); // Pass a pointer to the conversion factor between the mass unit used in your code and amu
        plumed_cmd(m_plumedmain, "setMDChargeUnits", &chargeUnit);
        plumed_cmd(m_plumedmain, "setTimestep", &m_dT); // Pass a pointer to the molecular dynamics timestep to plumed                       // Pass the name of your md engine to plumed (now it is just a label)
        // Claude Generated (Oct 2026): PLUMED expects kB*T in MD energy units, not kB; with kB alone
        // every action that takes its temperature from the engine (METAD without TEMP) saw T = 1 K.
        double kbt = kb_Eh * m_T0;
        plumed_cmd(m_plumedmain, "setKbT", &kbt);
        // Claude Generated 2026: Route PLUMED log into BMT/plumed-files subdirectory
        std::string plumed_log_path = plumedPath("plumed_log.out");
        plumed_cmd(m_plumedmain, "setLogFile", plumed_log_path.c_str()); // Pass the file on which to write out the plumed log
        plumed_cmd(m_plumedmain, "setRestart", &restart); // Pointer to an integer saying if we are restarting (zero means no, one means yes)
        plumed_cmd(m_plumedmain, "init", NULL);
        // Claude Generated 2026: When BMT is active, rewrite FILE= paths in plumed.dat
        // so PLUMED output (COLVAR, HILLS, etc.) lands in BMT/plumed-files/ instead of CWD.
        // readInputLines must be called AFTER init (per PLUMED API requirement).
        if (!m_plumed_dir.empty()) {
            // Read plumed.dat content, rewrite FILE= paths, pass modified content to PLUMED
            std::ifstream plumed_file(m_plumed);
            if (!plumed_file.is_open()) {
                CurcumaLogger::error_fmt("Cannot open PLUMED input file: {}", m_plumed);
            }
            std::string content((std::istreambuf_iterator<char>(plumed_file)),
                                std::istreambuf_iterator<char>());
            std::string modified = rewritePlumedDatPaths(content, m_plumed_dir);
            plumed_cmd(m_plumedmain, "readInputLines", modified.c_str());
            // Save modified plumed.dat to BMT directory for provenance
            std::string provenance_path = outputPath(Basename() + ".plumed.dat");
            std::ofstream prov_file(provenance_path);
            if (prov_file.is_open()) {
                prov_file << modified;
            }
        } else {
            // No BMT or redirect disabled: read plumed.dat as-is from disk
            plumed_cmd(m_plumedmain, "read", m_plumed.c_str());
        }
        plumed_cmd(m_plumedmain, "setStep", &m_step);
        plumed_cmd(m_plumedmain, "setPositions", &m_eigen_geometry.data()[0]);
        plumed_cmd(m_plumedmain, "setEnergy", &m_Epot);
        plumed_cmd(m_plumedmain, "setForces", &m_eigen_gradient.data()[0]);
        plumed_cmd(m_plumedmain, "setVirial", &m_virial[0]);
        plumed_cmd(m_plumedmain, "setMasses", &m_eigen_masses.data()[0]);
        performPlumedCalc();
    }
#endif
    std::vector<double> charge(0, m_natoms);

    // Claude Generated (May 2026): unified MD table header — matches the data rows
    // printed below. Drops the #ifdef GCC branches (the GCC-only fmt::format path was
    // dead because no compiler defines `GCC`; only `__GNUC__`) and the 5-column
    // tab-separated fallback that didn't line up with the 15+ column data.
    {
        std::string header = fmt::format(
            "{1: ^{0}} {2: ^{0}} {3: ^{0}} {4: ^{0}} {5: ^{0}} {6: ^{0}} {7: ^{0}} "
            "{8: ^{0}} {9: ^{0}} {10: ^{0}} {11: ^{0}} {12: ^{0}} {13: ^{0}} {14: ^{0}} "
            "{15: ^{0}}",
            15,
            "Time", "Epot", "<Epot>", "Ekin", "<Ekin>", "Etot", "<Etot>",
            "T", "<T>", "Wall", "<Wall>", "Virial", "<Virial>", "Remaining", "dt");
        std::string units = fmt::format(
            "{1: ^{0}} {2: ^{0}} {3: ^{0}} {4: ^{0}} {5: ^{0}} {6: ^{0}} {7: ^{0}} "
            "{8: ^{0}} {9: ^{0}} {10: ^{0}} {11: ^{0}} {12: ^{0}} {13: ^{0}} {14: ^{0}} "
            "{15: ^{0}}",
            15,
            "ps", "Eh", "Eh", "Eh", "Eh", "Eh", "Eh",
            "K", "K", "Eh", "Eh", "Eh", "Eh", "s", "ps");
        if (m_dipole) {
            header += fmt::format(" {: ^15}", "Dipole");
            units  += fmt::format(" {: ^15}", "Debye");
        }
        if (m_compute_pressure) {  // N1 (Nov 2026): instantaneous pressure, its running mean, cell volume, mass density
            header += fmt::format(" {: ^15} {: ^15} {: ^15} {: ^15}", "P", "<P>", "V", "rho");
            units  += fmt::format(" {: ^15} {: ^15} {: ^15} {: ^15}", "bar", "bar", "A^3", "g/cm^3");
        }
        if (m_barostat_type != BarostatType::None) {  // N2 (Nov 2026): shortest cell edge
            header += fmt::format(" {: ^15}", "L");
            units  += fmt::format(" {: ^15}", "A");
        }
        if (m_rmsd_mtd) {
            header += fmt::format(" {: ^15}", "nBias");
            units  += fmt::format(" {: ^15}", "#");
        } else if (m_writeUnique) {
            header += fmt::format(" {: ^15}", "nUnique");
            units  += fmt::format(" {: ^15}", "#");
        }
        if (m_verbosity >= 1)
            std::cout << header << "\n" << units << "\n";
    }
    if (m_rmsd_mtd) {
        CurcumaLogger::result_fmt("RMSD-MTD: k={} Eh, alpha={} Bohr^-2, pace={} steps",
            m_k_rmsd, m_alpha_rmsd, m_mtd_steps);
        CurcumaLogger::result_fmt("RMSD-MTD: Econv={}, max_gaussians={}",
            m_rmsd_econv, m_max_rmsd_N);
        if (m_wtmtd)
            CurcumaLogger::result_fmt("RMSD-MTD: Well-tempered (dT={})", m_rmsd_DT);
        else
            CurcumaLogger::result("RMSD-MTD: Well-tempered Off");
        if (m_shared_pool)
            CurcumaLogger::result_fmt("RMSD-MTD: Shared bias pool active ({} structures)",
                m_shared_pool->biasStructureCount());
    }

    // Claude Generated 2026: CSV status output — header mirrors the console table.
    // Written to <basename>.md.csv in the BMT output directory (or CWD with -no_bmt).
    if (m_write_csv) {
        m_csv_file.open(outputPath(Basename() + ".md.csv"));
        if (!m_csv_file.is_open()) {
            CurcumaLogger::warn("Could not open CSV status file, continuing without it.");
        } else {
            m_csv_file << "\xEF\xBB\xBF";  // UTF-8 BOM
            m_csv_file << "step" << m_csv_delimiter << "time_ps" << m_csv_delimiter
                       << "epot" << m_csv_delimiter << "epot_avg" << m_csv_delimiter
                       << "ekin" << m_csv_delimiter << "ekin_avg" << m_csv_delimiter
                       << "etot" << m_csv_delimiter << "etot_avg" << m_csv_delimiter
                       << "temperature" << m_csv_delimiter << "temperature_avg" << m_csv_delimiter
                       << "wall_potential" << m_csv_delimiter << "wall_potential_avg" << m_csv_delimiter
                       << "virial_correction" << m_csv_delimiter << "virial_correction_avg" << m_csv_delimiter
                       << "remaining" << m_csv_delimiter << "dt";
            if (m_dipole)
                m_csv_file << m_csv_delimiter << "dipole_debye";
            if (m_writeUnique)
                m_csv_file << m_csv_delimiter << "n_unique";
            m_csv_file << "\n";
        }
    }
    PrintStatus();
    m_run_prepared = true;
}

/* Claude Generated 2026 - Parse a schedule string into a vector of RampSegments.
 * Grammar: "target:mode:value [; target:mode:value ...]"
 *   target [K], mode = steps|reach, value = step count (steps) or tolerance K (reach).
 * Whitespace around tokens is tolerated. Returns false (and clears `out`) on any malformed
 * segment (fail-safe: a constant-T run is safer than a wrong ramp). `ctx` labels warnings. */
bool SimpleMD::ParseSchedule(const std::string& spec, std::vector<RampSegment>& out, const std::string& ctx)
{
    out.clear();

    auto trim = [](std::string s) -> std::string {
        const char* ws = " \t\r\n";
        const auto b = s.find_first_not_of(ws);
        if (b == std::string::npos)
            return std::string();
        const auto e = s.find_last_not_of(ws);
        return s.substr(b, e - b + 1);
    };

    std::stringstream segments(spec);
    std::string seg;
    while (std::getline(segments, seg, ';')) {
        seg = trim(seg);
        if (seg.empty())
            continue;
        std::stringstream fields(seg);
        std::string t_str, mode_str, v_str;
        if (!std::getline(fields, t_str, ':') || !std::getline(fields, mode_str, ':')
            || !std::getline(fields, v_str, ':')) {
            CurcumaLogger::warn_fmt("{}: malformed segment '{}', schedule disabled.", ctx, seg);
            out.clear();
            return false;
        }
        mode_str = trim(mode_str);
        RampSegment rs;
        try {
            rs.target = std::stod(trim(t_str));
            rs.value = std::stod(trim(v_str));
        } catch (...) {
            CurcumaLogger::warn_fmt("{}: non-numeric value in segment '{}', schedule disabled.", ctx, seg);
            out.clear();
            return false;
        }
        if (mode_str == "steps")
            rs.mode = RampSegment::Steps;
        else if (mode_str == "reach")
            rs.mode = RampSegment::Reach;
        else {
            CurcumaLogger::warn_fmt("{}: unknown mode '{}' (use steps|reach), schedule disabled.", ctx, mode_str);
            out.clear();
            return false;
        }
        out.push_back(rs);
    }

    return !out.empty();
}

/* Claude Generated 2026 - Advance one schedule (global or per-region) by one step, writing the
 * current setpoint into T0. `measuredT` is the realized temperature used by the "reach" mode.
 * On segment completion the next segment is anchored at the current step/setpoint and logged.
 * Segment modes:
 *   Steps: linearly interpolate the setpoint from the segment's start value to its target over
 *          `value` integration steps, then advance.
 *   Reach: hold the setpoint at the target and advance once `measuredT` is within `value` K. */
void SimpleMD::StepRamp(RampState& rs, double& T0, double measuredT)
{
    if (!rs.enabled || rs.overridden || rs.schedule.empty())
        return;
    if (rs.idx >= static_cast<int>(rs.schedule.size()))
        return;  // schedule finished: hold the last setpoint

    const RampSegment& seg = rs.schedule[rs.idx];
    bool advance = false;
    if (seg.mode == RampSegment::Steps) {
        const double span = std::max(1.0, seg.value);
        const double frac = std::min(1.0, (m_step - rs.seg_start_step) / span);
        T0 = rs.seg_start_T + (seg.target - rs.seg_start_T) * frac;
        advance = (frac >= 1.0);
    } else {  // Reach: jump the setpoint, then wait for the system to equilibrate
        T0 = seg.target;
        const bool warmed = (m_step - rs.seg_start_step) > 10;
        advance = warmed && std::abs(measuredT - seg.target) < std::max(1e-6, seg.value);
    }

    if (advance) {
        rs.idx++;
        rs.seg_start_step = m_step;
        rs.seg_start_T = T0;
        if (rs.idx < static_cast<int>(rs.schedule.size())) {
            const RampSegment& next = rs.schedule[rs.idx];
            CurcumaLogger::info_fmt("Temperature ramp: segment {} target {:.0f} K ({}).",
                rs.idx, next.target, next.mode == RampSegment::Steps ? "steps" : "reach");
        } else {
            CurcumaLogger::info_fmt("Temperature ramp: schedule complete, holding {:.0f} K.", T0);
        }
    }
}

/* Claude Generated 2026 - Drive the global setpoint and every region setpoint one step.
 * Called at the top of step() (before the integrator/thermostat). The global ramp uses the
 * running-mean temperature for "reach"; each region uses its own instantaneous temperature. */
void SimpleMD::UpdateTemperatureRamp()
{
    StepRamp(m_global_ramp, m_T0, m_aver_Temp);
    for (auto& reg : m_thermal_regions)
        StepRamp(reg.ramp, reg.T0, RegionTemperature(reg.atoms, reg.dof));
}

/* Claude Generated 2026 - Instantaneous temperature [K] of an atom subset from its kinetic
 * energy and `dof` degrees of freedom (= 3*N_subset; inter-region constraints not subtracted). */
double SimpleMD::RegionTemperature(const std::vector<int>& atoms, int dof) const
{
    if (dof <= 0)
        return 0.0;
    double ekin = 0.0;
    for (int i : atoms) {
        ekin += m_eigen_masses.data()[3 * i]
            * (m_eigen_velocities.data()[3 * i + 0] * m_eigen_velocities.data()[3 * i + 0]
                + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1]
                + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    ekin *= 0.5;
    return 2.0 * ekin / (kb_Eh * dof);
}

/* Claude Generated 2026 - Read the temp_regions JSON array from the merged controller.
 * Each element: {atoms (FragString2Indicies grammar), temperature, temp_schedule?}. Only the
 * specs are stored here; atom indices are resolved in prepareRun() once the molecule is known. */
// Claude Generated 2026 - Read the configured external potentials. A malformed
// entry is an error the run should not start with: a bias that silently does
// nothing is worse than one that refuses.
void SimpleMD::ParseExternalPotentials()
{
    m_external_potentials.clear();
    json cfg = m_config.exportConfig();
    if (!cfg.contains("external_potentials"))
        return;

    std::string error;
    std::vector<curcuma::ExternalPotential> parsed
        = curcuma::parseExternalPotentials(cfg["external_potentials"], m_molecule, &error);
    if (!error.empty()) {
        CurcumaLogger::error("external_potentials: " + error);
        return;
    }
    m_external_potentials = std::move(parsed);
    if (!m_external_potentials.empty() && m_verbosity >= 1) {
        CurcumaLogger::info("external potentials: "
            + std::to_string(m_external_potentials.size()) + " configured");
    }
}

// Claude Generated 2026 - Energy and gradient of the configured potentials, in the
// same place the walls are applied and with the same sign convention. A pending
// replacement is taken up here, so a change reaches the very next step.
void SimpleMD::ApplyExternalPotentials()
{
    {
        std::lock_guard<std::mutex> lock(m_external_potential_mutex);
        if (m_pending_external_potentials_valid) {
            m_external_potentials = std::move(m_pending_external_potentials);
            m_pending_external_potentials.clear();
            m_pending_external_potentials_valid = false;
        }
    }
    if (m_external_potentials.empty()) {
        m_external_potential_energy = 0.0;
        return;
    }

    std::lock_guard<std::mutex> lock(m_external_potential_mutex);
    m_external_potential_energy = curcuma::applyExternalPotentials(
        m_external_potentials, m_eigen_geometry, m_previous_geometry, m_eigen_gradient);
    m_previous_geometry = m_eigen_geometry;
}

bool SimpleMD::setExternalPotentials(const json& list, std::string* error)
{
    std::string message;
    std::vector<curcuma::ExternalPotential> parsed
        = curcuma::parseExternalPotentials(list, m_molecule, &message);
    if (!message.empty()) {
        if (error)
            *error = message;
        return false;
    }
    std::lock_guard<std::mutex> lock(m_external_potential_mutex);
    m_pending_external_potentials = std::move(parsed);
    m_pending_external_potentials_valid = true;
    if (error)
        error->clear();
    return true;
}

double SimpleMD::externalWork() const
{
    std::lock_guard<std::mutex> lock(m_external_potential_mutex);
    double work = 0.0;
    for (const curcuma::ExternalPotential& potential : m_external_potentials)
        work += potential.work;
    return work;
}

json SimpleMD::externalPotentials() const
{
    std::lock_guard<std::mutex> lock(m_external_potential_mutex);
    return curcuma::describeExternalPotentials(m_external_potentials);
}

void SimpleMD::ParseThermalRegions()
{
    m_thermal_regions.clear();
    json cfg = m_config.exportConfig();
    if (!cfg.contains("temp_regions") || !cfg["temp_regions"].is_array())
        return;

    for (const auto& el : cfg["temp_regions"]) {
        if (!el.is_object())
            continue;
        ThermalRegion reg;
        reg.atoms_spec = el.value("atoms", std::string("-1"));
        reg.T0 = el.value("temperature", m_T0);
        const std::string sched = el.value("temp_schedule", std::string(""));
        if (!sched.empty())
            reg.ramp.enabled = ParseSchedule(sched, reg.ramp.schedule, "temp_regions[" + reg.atoms_spec + "]");
        m_thermal_regions.push_back(reg);
    }
    if (!m_thermal_regions.empty())
        CurcumaLogger::info_fmt("Thermal regions: {} region(s) configured.", m_thermal_regions.size());
}

/* Claude Generated 2026 - Resolve region atom indices (needs the molecule) and the default
 * complement (atoms in no region, thermostatted to the global setpoint). First-region-wins
 * dedup for overlapping selections so the per-region DOF accounting stays consistent. */
void SimpleMD::ResolveThermalRegions()
{
    m_default_region_atoms.clear();
    m_default_region_dof = 0;
    if (m_thermal_regions.empty())
        return;

    std::vector<char> covered(m_natoms, 0);
    for (auto& reg : m_thermal_regions) {
        reg.atoms.clear();
        for (int a : m_molecule.FragString2Indicies(reg.atoms_spec)) {
            if (a < 0 || a >= m_natoms || covered[a])  // skip out-of-range + already-claimed atoms
                continue;
            if (isHeld(a)) // Claude Generated (Dec 2026): held atoms have no kinetic DOF and no thermostat
                continue;
            covered[a] = 1;
            reg.atoms.push_back(a);
        }
        reg.dof = 3 * static_cast<int>(reg.atoms.size());
        reg.ramp.idx = 0;
        reg.ramp.seg_start_step = 0;
        reg.ramp.seg_start_T = reg.T0;
        CurcumaLogger::info_fmt("Thermal region '{}': {} atoms, T0={:.0f} K{}.",
            reg.atoms_spec, reg.atoms.size(), reg.T0, reg.ramp.enabled ? " (ramped)" : "");
    }
    for (int a = 0; a < m_natoms; ++a)
        if (!covered[a] && !isHeld(a))
            m_default_region_atoms.push_back(a);
    m_default_region_dof = 3 * static_cast<int>(m_default_region_atoms.size());
}

/* Claude Generated 2026 - Thermostat dispatch. With no regions defined this calls the unchanged
 * global ThermostatFunction() so single-thermostat runs stay byte-identical. With regions, each
 * region (and the default complement) is thermostatted to its own setpoint. Nosé-Hoover (global
 * chain state) and None fall back to the global path. */
void SimpleMD::ApplyThermostat()
{
    // Claude Generated (Sep 2026): with the step-rejecting integrator the drift criterion has to
    // subtract the work the bath did in this step, otherwise legitimate thermostat coupling looks
    // like an integration failure. m_Ekin_exchange only covers CSVR (and is an analytic expression
    // there, not a measurement), so measure it generically here - but only when the feature is on,
    // so every existing run keeps its exact code path and its reported heat exchange.
    double ekin_before = 0.0;
    if (m_adaptive_step) {
        for (int i = 0; i < m_natoms; ++i)
            ekin_before += m_eigen_masses.data()[3 * i]
                * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i]
                    + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1]
                    + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
        ekin_before *= 0.5;
    }
    ApplyThermostatImpl();
    if (m_adaptive_step) {
        double ekin_after = 0.0;
        for (int i = 0; i < m_natoms; ++i)
            ekin_after += m_eigen_masses.data()[3 * i]
                * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i]
                    + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1]
                    + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
        ekin_after *= 0.5;
        m_thermostat_work += ekin_after - ekin_before;
    }
}

void SimpleMD::ApplyThermostatImpl()
{
    if (m_thermal_regions.empty()) {
        ThermostatFunction();
        return;
    }
    auto it = thermostat_map.find(m_thermostat);
    const ThermostatType type = (it != thermostat_map.end()) ? it->second : ThermostatType::CSVR;
    if (type == ThermostatType::NoseHover || type == ThermostatType::None) {
        ThermostatFunction();  // regional NH unsupported (see prepareRun warning); None = no-op
        return;
    }
    for (auto& reg : m_thermal_regions)
        ApplyThermostatRegion(reg.atoms, reg.T0, reg.dof, type);
    if (!m_default_region_atoms.empty())
        ApplyThermostatRegion(m_default_region_atoms, m_T0, m_default_region_dof, type);
}

/* Claude Generated 2026 - Apply Berendsen / CSVR / Andersen to a single atom subset using its own
 * target temperature `T0` and `dof`. Velocity-only updates on the subset's entries; identical math
 * to the global thermostats (Berendson()/CSVR()/Andersen()) restricted to `atoms`. */
void SimpleMD::ApplyThermostatRegion(const std::vector<int>& atoms, double T0, int dof, ThermostatType type)
{
    if (atoms.empty() || dof <= 0)
        return;

    if (type == ThermostatType::Berendsen) {
        const double T = RegionTemperature(atoms, dof);
        if (T <= 1e-12)
            return;  // no kinetic energy yet: lambda would be singular
        const double lambda = std::sqrt(1.0 + (m_dT / 2.0 * (T0 - T)) / (T * m_coupling));
        for (int i : atoms) {
            m_eigen_velocities.data()[3 * i + 0] *= lambda;
            m_eigen_velocities.data()[3 * i + 1] *= lambda;
            m_eigen_velocities.data()[3 * i + 2] *= lambda;
        }
    } else if (type == ThermostatType::CSVR) {
        double Ekin = 0.0;
        for (int i : atoms) {
            Ekin += m_eigen_masses.data()[3 * i]
                * (m_eigen_velocities.data()[3 * i + 0] * m_eigen_velocities.data()[3 * i + 0]
                    + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1]
                    + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
        }
        Ekin *= 0.5;
        if (Ekin <= 1e-12)
            return;
        const double Ekin_target = 0.5 * kb_Eh * T0 * dof;
        const double c = std::exp(-(m_dT / 2.0 * m_respa) / m_coupling);
        std::normal_distribution<double> dnorm{ 0.0, 1.0 };
        // Claude Generated: Bussi 2007 (JCP 126, 014101) Eq. A7: R1 is drawn separately, the
        // remaining sum of squares is chi2(Nf-1), not chi2(Nf).
        std::chi_squared_distribution<double> dchi{ static_cast<double>(std::max(1, static_cast<int>(dof) - 1)) };
        const double R = dnorm(m_rng);
        const double SNf = dchi(m_rng);
        const double alpha2 = c + (1 - c) * (SNf + R * R) * Ekin_target / (dof * Ekin)
            + 2 * R * std::sqrt(c * (1 - c) * Ekin_target / (dof * Ekin));
        const double alpha = std::sqrt(std::max(0.0, alpha2));
        m_Ekin_exchange += Ekin * (alpha2 - 1.0);
        for (int i : atoms) {
            m_eigen_velocities.data()[3 * i + 0] *= alpha;
            m_eigen_velocities.data()[3 * i + 1] *= alpha;
            m_eigen_velocities.data()[3 * i + 2] *= alpha;
        }
    } else if (type == ThermostatType::Andersen) {
        const double probability = m_andersen * m_dT;
        std::uniform_real_distribution<double> uniform_dist(0.0, 1.0);
        for (int i : atoms) {
            if (uniform_dist(m_rng) < probability) {
                std::normal_distribution<double> distribution(0.0, std::sqrt(kb_Eh * T0 * m_eigen_inv_masses.data()[3 * i]));
                m_eigen_velocities.data()[3 * i + 0] = (m_eigen_velocities.data()[3 * i + 0] + distribution(m_rng)) / 2.0;
                m_eigen_velocities.data()[3 * i + 1] = (m_eigen_velocities.data()[3 * i + 1] + distribution(m_rng)) / 2.0;
                m_eigen_velocities.data()[3 * i + 2] = (m_eigen_velocities.data()[3 * i + 2] + distribution(m_rng)) / 2.0;
            }
        }
    }
}

/* Claude Generated 2026 - One iteration of the MD loop.
 * Returns true while the simulation should continue, false when it should end.
 * Termination reasons: max_time reached, CheckStop() (stop file), unstable
 * dynamics, or exhausted rescue budget. The step() body mirrors the original
 * while-loop body in start() verbatim. External-force injection happens at the
 * very top so the contribution is folded into the upcoming integrator step. */
bool SimpleMD::step()
{
    if (!m_run_prepared) {
        m_stop_reason = StopReason::NotPrepared;
        return false;
    }

    if (!(m_maxtime <= 0 || m_currentStep < m_maxtime)) {
        m_stop_reason = StopReason::MaxTime;
        return false;
    }

    auto step0 = std::chrono::system_clock::now();
    if (m_stepphase) {
        m_phase = StepPhaseTimes();
        m_phase_mark = std::chrono::steady_clock::now();
    }
    const auto phase_step0 = m_phase_mark;

    if (CheckStop() == true) {
        TriggerWriteRestart();
        m_run_aborted = true;
        m_stop_reason = StopReason::StopFile;
#ifdef USE_Plumed
        if (m_mtd) {
            plumed_finalize(m_plumedmain);
        }
#endif
        return false;
    }

    // Claude Generated 2026 - Inject queued external forces before integration.
    // The contribution is re-applied by Verlet()/Rattle() after WallPotential() so the
    // external (e.g. NEB-MD spring) force acts on BOTH velocity half-kicks, making the
    // scheme time-symmetric for a constant external force. It is cleared after the
    // integrator returns (below). Callers must re-apply each step.
    if (m_external_forces_pending) {
        m_eigen_gradient += m_external_forces;
        zeroHeldGradient(); // Claude Generated (Dec 2026): a grab on a held atom does nothing
    }

    // Claude Generated 2026 - advance the multi-stage temperature ramp BEFORE the
    // integrator/thermostat runs this step, so the thermostat tracks the updated m_T0.
    // No-op unless temp_ramp is enabled; a live setTargetTemperature() overrides it.
    UpdateTemperatureRamp();
    phaseLap(m_phase.after);  // CheckStop, external forces, ramp

    if (m_rm_COM_step > 0 && m_step % m_rm_COM_step == 0)
        removeComMotion();
    phaseLap(m_phase.com);

    // WP-P1 (May 2026): wall-clock the integrator step for MD diagnostics
    double integrator_ms = 0.0;
    if (m_md_diagnostics_timing) {
        auto t0 = std::chrono::high_resolution_clock::now();
        IntegratorStep();
        auto t1 = std::chrono::high_resolution_clock::now();
        integrator_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    } else {
        IntegratorStep();
    }
    m_last_integrator_ms = integrator_ms;
    // Claude Generated 2026: clear the external-force buffer now that Verlet/Rattle
    // have consumed it at both half-kicks.
    if (m_external_forces_pending) {
        m_external_forces.setZero();
        m_external_forces_pending = false;
    }
    AverageQuantities();

    // Nov 2026 (N2): pressure coupling after the full step (positions x_{n+1}, their forces and virial, the
    // velocities after the thermostat; P of this step is in m_pressure_bar). Scales cell and positions
    // together; the next step's first half-kick uses the forces of the unscaled x_{n+1} (see applyBarostat()).
    if (m_barostat_type != BarostatType::None && !m_unstable) {
        ++m_pcoupl_calls;
        if (m_pcoupl_calls % m_pcoupl_interval == 0 && !applyBarostat()) {
            m_run_aborted = true;
            m_stop_reason = StopReason::CellLimit;
            return false;
        }
    }

    // Claude Generated (Jun 2026): ConfSearch robustness gates (opt-in, default off).
    // Both set m_run_aborted (like the stop-file path) so finalizeRun() still runs and
    // the bias pool / final frame are finalised cleanly.
    //
    // Early Epot abort: a sustained climb of the running-mean BARE potential (bias is
    // separate from m_Epot) means the walker left the relevant low-energy region. The
    // window must exceed the thermal baseline (~N_dof*kT/2) plus typical barriers, so a
    // single barrier crossing (transient spike) does not trip it. Warm up first so the
    // cumulative mean is not dominated by the initial transient.
    if (m_epot_abort && m_step > 100
        && (m_aver_Epot - m_epot_ref) * 2625.5 > m_epot_abort_window) {
        // fmt::print (not CurcumaLogger): abort diagnostics must stay visible even when the
        // global logger verbosity is clamped to 0 by the energy-setup path (see roadmap issue #3),
        // mirroring the "Simulation got unstable" message below.
        if (m_verbosity >= 1)
            fmt::print(fg(fmt::color::orange) | fmt::emphasis::bold,
                "MD aborted: <Epot> climbed {:.1f} kJ/mol above start (window {:.1f})\n",
                (m_aver_Epot - m_epot_ref) * 2625.5, m_epot_abort_window);
        m_run_aborted = true;
        m_stop_reason = StopReason::EpotAbort;
        return false;
    }
    // Claude Generated (Aug 2026): geometry sanity abort. Not a chemical criterion like topo_check
    // (which the user may deliberately leave off for reactive dynamics) but a "this is not a
    // molecule any more" test: once the largest coordinate span has grown past
    // geometry_abort_factor times its starting value, every further step is wasted and, worse,
    // every further deposit poisons the shared bias pool. Measured on a 107-atom peptide (span
    // 16 A) under an accumulated bias of 27-98 Eh: spans of 1000-9500 A, run continuing to the
    // last of 50000 steps. The floor of 50 A keeps small molecules from tripping on normal motion.
    if (m_geometry_abort_factor > 0 && m_step > 0 && m_eigen_geometry.rows() > 0) {
        const double extent = (m_eigen_geometry.colwise().maxCoeff() - m_eigen_geometry.colwise().minCoeff()).maxCoeff();
        const double limit = std::max(50.0, m_geometry_abort_factor * m_start_extent);
        if (extent > limit) {
            if (m_verbosity >= 1)
                fmt::print(fg(fmt::color::orange) | fmt::emphasis::bold,
                    "MD aborted: the structure spans {:.0f} A (start {:.1f} A, limit {:.0f} A) -- it has been "
                    "torn apart, not deformed. With RMSD-MTD this usually means the accumulated hills "
                    "(W = k*counter) outweigh the molecule; bound them with -rmsd_mtd_max_height or "
                    "lower -rmsd_mtd_k.\n",
                    extent, m_start_extent, limit);
            m_run_aborted = true;
            return false;
        }
    }
    // Temperature runaway abort: the shared bias pool's hills (W_i = k*counter_i) grow over
    // successive runs and pump energy in faster than the thermostat removes it -> the running-mean
    // temperature climbs above the target. Either an over-factor (relative) or over-delta (absolute)
    // threshold trips it; a threshold with value <= 0 is disabled. Warm up first so the cumulative
    // mean is not dominated by the initial transient. Claude Generated (Jun 2026).
    if (m_temp_abort && m_step > 100) {
        const bool over_factor = (m_temp_abort_factor > 0 && m_aver_Temp > m_temp_abort_factor * m_T0);
        const bool over_delta = (m_temp_abort_delta > 0 && m_aver_Temp > m_T0 + m_temp_abort_delta);
        if (over_factor || over_delta) {
            // fmt::print: stay visible despite the verbosity clamp (see epot_abort note above).
            if (m_verbosity >= 1)
                fmt::print(fg(fmt::color::orange) | fmt::emphasis::bold,
                    "MD aborted: <T>={:.0f} K ran away from target {:.0f} K (factor limit {}x, delta limit {} K)\n",
                    m_aver_Temp, m_T0, m_temp_abort_factor, m_temp_abort_delta);
            m_run_aborted = true;
            m_stop_reason = StopReason::TempAbort;
            return false;
        }
    }
    // Claude Generated (Jul 2026): novelty target -- end the run once the walker stands at least
    // rmsd_mtd_target Angstrom away from EVERY structure the bias pool has seen (including its own
    // start, which is hill 0). This makes "explore until you are somewhere genuinely new" the
    // termination criterion instead of a fixed number of femtoseconds: a run that escapes early
    // stops early and hands its budget to the next one, and a run that is still circling its start
    // keeps going until max_time.
    //
    // Why the distance to the POOL and not to the start: measured on a 107-atom peptide, the
    // conformers a search produces already sit 4-6 A from the input (117 of 141 in that shell) --
    // the radius is not the problem. What is missing is coverage of DIRECTIONS at that radius; the
    // closest structure to a reference conformer 5.4 A away was still 2.7 A off. Distance to the
    // nearest visited point measures exactly that, distance to the start does not.
    if (m_rmsd_mtd_target > 0 && m_rmsd_mtd && m_step > 0
        && std::isfinite(m_bias_min_rmsd) && m_bias_min_rmsd >= m_rmsd_mtd_target) {
        if (m_verbosity >= 1)
            fmt::print(fg(fmt::color::green) | fmt::emphasis::bold,
                "MD stopped: novelty target reached -- {:.2f} A from every visited structure "
                "(target {:.2f} A) after {:.0f} fs\n",
                m_bias_min_rmsd, m_rmsd_mtd_target, m_currentStep * m_time_step);
        m_novelty_reached = true;
        return false;
    }

    // Topology abort: a growth in the connected-component count means the molecule
    // fragmented. Only the fragment count is used (robust against transient bond-length
    // fluctuations at high T). m_eigen_geometry holds the current coordinates.
    if (m_topo_check && m_topo_check_every > 0 && m_step > 0 && m_step % m_topo_check_every == 0) {
        m_molecule.setGeometry(m_eigen_geometry);
        int nfrag = static_cast<int>(m_molecule.GetFragments().size());
        if (nfrag > m_start_fragment_count) {
            // fmt::print: stay visible despite the verbosity clamp (see epot_abort note above).
            if (m_verbosity >= 1)
                fmt::print(fg(fmt::color::orange) | fmt::emphasis::bold,
                    "MD aborted: topology broke (fragments {} -> {})\n",
                    m_start_fragment_count, nfrag);
            m_run_aborted = true;
            m_stop_reason = StopReason::TopoCheck;
            return false;
        }
    }

    if (m_mtd) {
        if (!m_eval_mtd) {
            if (std::abs(m_T0 - m_aver_Temp) < m_mtd_dT && m_step > 10) {
                m_eval_mtd = true;
                if (m_verbosity >= 1)
                    CurcumaLogger::raw("Starting with MetaDynamics ...");
            }
        }
    }

    /////////// Dipole
    if (m_dipole && m_method == "gfn2") {
        //linear Dipoles
        auto curr_dipoles_lin = m_molecule.CalculateDipoleMoments(m_scaling_vector_linear, m_start_fragments);
        std::ofstream file;
        file.open(outputPath(Basename() + "_dipole_linear.out"), std::ios_base::app);
        Position d = {0,0,0};
        for (const auto& dipole_lin : curr_dipoles_lin) {
            d += dipole_lin;
            file << dipole_lin[0] << " " << dipole_lin[1] << " " << dipole_lin[2] << " " << dipole_lin.norm() << ", ";
        }
        file << d[0] << " " << d[1] << " " << d[2] << ", " << m_molecule.getDipole()[0] << " " << m_molecule.getDipole()[1] << " " << m_molecule.getDipole()[2] << std::endl;
        file.close();
        //nonlinear Dipoles
        auto curr_dipoles_nlin = m_molecule.CalculateDipoleMoments(m_scaling_vector_nonlinear, m_start_fragments);
        std::ofstream file2;
        file2.open(outputPath(Basename() + "_dipole_nonlinear.out"), std::ios_base::app);
        Position sum = {0,0,0};
        for (const auto& dipole_nlin : curr_dipoles_nlin) {
            sum += dipole_nlin;
            file2 << dipole_nlin[0] << " " << dipole_nlin[1] << " " << dipole_nlin[2] << " " << dipole_nlin.norm() <<", ";
        }
        file2 << sum[0] << " " << sum[1] << " " << sum[2] << ", " << m_molecule.getDipole()[0] << " " << m_molecule.getDipole()[1] << " " << m_molecule.getDipole()[2] << std::endl;
        file2.close();
    }
    //////////// Dipole

    // Claude Generated 2026: positions, Epot, Ekin here belong to the end of step m_step + 1
    if (m_umbrella_q_on && (m_step + 1) % m_umbrella_q_frequency == 0)
        WriteUmbrellaQ(m_step + 1, m_currentStep + m_dT);
    if (m_umbrella_cv_on && (m_step + 1) % m_umbrella_cv_frequency == 0)
        WriteUmbrellaCV(m_step + 1, m_currentStep + m_dT);

    // Claude Generated (Oct 2026): hydrogen-bond log (opt-in; the test is one integer compare when off)
    if (m_hb_log_gfnff && m_step % m_hb_log_frequency == 0)
        LogHydrogenBonds();

    if (m_step % m_dump == 0) {
        if (bool write = WriteGeometry()) {
            // K6 (Oct 2026, Claude Generated): m_run_states is read only by the -rescue branch
            // below; without -rescue it was a 640 kB-per-dump copy (polymer_2x) that nobody read.
            // With -rescue, reuse the state WriteGeometry() -> TriggerWriteRestart() just built
            // (nothing changes the restart state in between) instead of building it twice.
            if (m_rescue) {
                if (m_last_dump_state.is_null())
                    m_last_dump_state = WriteRestartInformation();
                m_run_states.push_back(std::move(m_last_dump_state));
            }
            m_last_dump_state = json();
            m_current_rescue = 0;
            // WP-S2 (May 2026): append diagnostics record parallel to XYZ trajectory
            if (m_md_diagnostics && m_diag_writer) {
                // WP-P1 (May 2026): optional per-phase wall-clock breakdown
                json timing;
                if (m_md_diagnostics_timing) {
                    timing = m_interface->LastPrepTiming();
                    timing["ff_total"]    = m_last_ff_ms;
                    timing["integrator"]  = m_last_integrator_ms;
                    timing["hbxb_update"] = m_last_hbxb_ms;
                    auto t_now = std::chrono::system_clock::now();
                    timing["step_total"] = std::chrono::duration<double, std::milli>(t_now - step0).count();
                    json gpu_t = m_interface->StreamTimings();
                    if (!gpu_t.empty()) {
                        timing["gpu"] = gpu_t;
                    }
                }
                m_diag_writer->writeSnapshot(
                    m_step, m_currentStep,
                    m_interface->getEnergyDecomposition(),
                    m_interface->Charges(),
                    m_interface->CN(),
                    m_interface->Gradient(),
                    m_interface->HBCount(),
                    m_interface->XBCount(),
                    timing);
            }
        } else if (!write && m_rescue && m_run_states.size() > (1 - m_current_rescue)) {
            if (m_verbosity >= 1)
                CurcumaLogger::raw("Molecule exploded, resetting to previous state ...");
            LoadRestartInformation(m_run_states[m_run_states.size() - 1 - m_current_rescue]);
            Geometry geometry = m_molecule.getGeometry();
            for (int i = 0; i < m_natoms; ++i) {
                geometry(i, 0) = m_eigen_geometry.data()[3 * i + 0];
                geometry(i, 1) = m_eigen_geometry.data()[3 * i + 1];
                geometry(i, 2) = m_eigen_geometry.data()[3 * i + 2];
            }
            m_molecule.setGeometry(geometry);
            m_molecule.GetFragments();
            InitVelocities(-1);
            Energy();
            EKin();
            // The rescued state carries a freshly computed PURE force-field gradient (the wall
            // force is not applied to it), so the wall has done no work on this state. The wall
            // value still in m_wall_potential belongs to the geometry that exploded - carrying it
            // into Etot would be stale, so it is cleared before the total is assembled.
            m_wall_potential = 0.0;
            m_Etot = m_Epot + m_Ekin + m_wall_potential;
            m_current_rescue++;
            PrintStatus();
            m_time_step = 0;
        }
    }

    if (m_unstable || m_interface->Error() || m_interface->HasNan()) {
        PrintStatus();
        if (m_verbosity >= 1)
            fmt::print(fg(fmt::color::salmon) | fmt::emphasis::bold, "Simulation got unstable, exiting!\n");
        reportEEQPhase2Rejections();

        // Per-instance filename (Basename() carries the ConfSearch ".t<id>" suffix) so concurrent
        // MD workers do not clobber each other's crash dump during simultaneous instability cleanup.
        std::ofstream restart_file(snapshotPath(Basename() + ".unstable.json"));
        nlohmann::json restart;
        restart[MethodName()[0]] = WriteRestartInformation();
        restart_file << restart << std::endl;

        m_time_step = 0;
        m_run_aborted = true;
        m_stop_reason = StopReason::Unstable;

#ifdef USE_Plumed
        if (m_mtd) {
            plumed_finalize(m_plumedmain);
        }
#endif
        m_run_prepared = false;  // signal to start(): skip finalizeRun() cleanup
        return false;
    }

    if (m_writerestart > -1 && m_step % m_writerestart == 0) {
        std::ofstream restart_file(snapshotPath(Basename() + "_step_" + std::to_string(static_cast<int>(m_step * m_dT)) + ".json"));
        json restart;
        restart[MethodName()[0]] = WriteRestartInformation();
        restart_file << restart << std::endl;
    }
    if (printDue()) {  // merge (Nov 2026): print_frequency in fs (feature/bulk), wall energy in Etot (rev-gfnff)
        // Assembled fresh from the members (never accumulated into the previous Etot), so the wall
        // energy enters exactly once per printed row. m_wall_potential was set by WallPotential()
        // inside Verlet()/Rattle() during the step that has just been integrated, i.e. it belongs
        // to the printed geometry - same as m_Epot and m_Ekin.
        m_Etot = m_Epot + m_Ekin + m_wall_potential;
        PrintStatus();
        // Reset RATTLE diagnostics after printing
        m_rattle_max_err_12 = 0;
        m_rattle_max_err_13 = 0;
        m_rattle_max_err_count = 0;
        m_time_step = 0;
    }
    if (m_rattle && m_rattle_dynamic_tol) {
        m_aver_rattle_Temp += m_T;
        m_rattle_counter++;
        if (m_rattle_counter == m_rattle_dynamic_tol_iter)
            AdjustRattleTolerance();
    }
    // Temporarily disabled: impuls re-initialization overrides thermostat-controlled
    // temperature ramps in ConfSearch. Re-enable after testing temperature stability.
    /*
    if (m_impuls > m_T) {
        InitVelocities(m_scale_velo * m_impuls_scaling);
        EKin();
        m_time_step = 0;
    }
    */

    if (m_current_rescue >= m_max_rescue) {
        if (m_verbosity >= 1)
            fmt::print(fg(fmt::color::salmon) | fmt::emphasis::bold, "Nothing really helps");
        return false;
    }
    if (m_stepphase) {
        phaseLap(m_phase.after);  // averages, aborts, output, restart, status line
        m_phase.total = std::chrono::duration<double, std::milli>(m_phase_mark - phase_step0).count();
        const StepPhaseTimes& p = m_phase;
        fmt::print(stderr,
            "MDPHASE step={} com={:.3f} kick1={:.3f} geom={:.3f} energy={:.3f} grad={:.3f} bias={:.3f} kick2={:.3f} "
            "thermo={:.3f} wrap={:.3f} frag={:.3f} container={:.3f} after={:.3f} total={:.3f}\n",
            m_step, p.com, p.kick1, p.geom, p.energy, p.grad, p.bias, p.kick2, p.thermo, p.wrap, p.frag,
            p.container, p.after, p.total);
    }
    m_step++;
    m_currentStep += m_dT;
    m_time_step += std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now() - step0).count();
    return true;
}

/* Claude Generated (Dec 4, 2026): one line with the number of Phase-2 EEQ solves rejected during this run (the
 * "EEQ Phase 2: implausible charges" fallback to Phase-1 charges, and the Coulomb-energy-ratio fallback). Counter only;
 * GFN-FF family only (the counters stay 0 for every other method). Precursor of the short-contact EEQ pole
 * (docs/REV_GFNFF_H3O_COLLAPSE_2026-12-01.md). Process-wide counters: concurrent runs in one process add up. */
void SimpleMD::reportEEQPhase2Rejections() const
{
    if (m_verbosity < 1)
        return;
    const GFNFF* g = (m_interface && m_interface->Interface()) ? m_interface->Interface()->gfnffInstance() : nullptr;
    if (!g)
        return;
    const long long ni = EEQSolver::phase2ImplausibleCount() - m_eeq_p2_implausible0;
    const long long nr = EEQSolver::phase2RatioRejectCount() - m_eeq_p2_ratio0;
    CurcumaLogger::result(fmt::format("EEQ Phase-2 rejected solves: {} (implausible charges {}, Coulomb ratio {})", ni + nr, ni, nr));
}

/* Claude Generated 2026 - Post-loop cleanup. Writes final trajectory frame,
 * prints summary, finalises plumed/RMSD-metadynamics, writes curcuma_final.json.
 * Skipped by start() when step() triggered an early abort (unstable dynamics).
 * Always resets m_run_prepared so the object can be re-run. */
void SimpleMD::finalizeRun()
{
    if (!m_run_prepared) {
        // early-exit path (unstable) already did its own cleanup inside step()
        return;
    }

    // Claude Generated (October 2025): Write final frame to ensure at least 2 frames (t=0, t=max_time)
    // Fixes trajectory file generation for short simulations where dump_frequency > total_steps
    WriteGeometry();

    // Claude Generated (Sep 12, 2026): the final row used to print the Etot of the last periodic
    // print (stale by up to print_frequency); Epot/Ekin are refreshed every step in Verlet().
    // Claude Generated (Sep 13, 2026): + m_wall_potential - the wall energy of that same last
    // integrated step, so the row is Etot = Epot + Ekin + Wall like every other row.
    m_Etot = m_Epot + m_Ekin + m_wall_potential;

    PrintStatus();
    flushReactEvents();
    if (m_react_rebuilds > 0 && m_verbosity >= 1) {
        // Claude Generated (Sep 2026): one-line balance of the reactive run
        std::vector<double> j = m_react_dejump_kj;
        std::sort(j.begin(), j.end());
        const double median = j.empty() ? 0.0 : j[j.size() / 2];
        const double sum = std::accumulate(j.begin(), j.end(), 0.0);
        CurcumaLogger::result(fmt::format(
            "REACT summary: {} formed, {} broken, {} rebuilds, energy jumps ({} measured{}) median {:+.1f} / min {:+.1f} / max {:+.1f} / sum {:+.1f} kJ/mol",
            m_react_formed, m_react_broken, m_react_rebuilds, j.size(),
            m_react_dejump_unavailable > 0 ? fmt::format(", {} n/a", m_react_dejump_unavailable) : std::string(),
            median, j.empty() ? 0.0 : j.front(), j.empty() ? 0.0 : j.back(), sum));
    }
    reportEEQPhase2Rejections();
    if (m_thermostat == "csvr" && m_verbosity >= 1)
        CurcumaLogger::raw("Exchange with heat bath ", m_Ekin_exchange, "Eh");
    // Claude Generated (Sep 2026): report how often the adaptive integrator had to act
    if (m_adaptive_step && m_verbosity >= 1) {
        CurcumaLogger::result("Adaptive step: " + std::to_string(m_adaptive_rejections)
            + " step(s) redone subdivided, " + std::to_string(m_adaptive_failed)
            + " still above the tolerance of " + std::to_string(m_adaptive_step_tol) + " kcal/mol");
        if (m_adaptive_local)
            CurcumaLogger::result("Adaptive step: " + std::to_string(m_adaptive_local_rejections)
                + " of them caught by the hottest-atom criterion alone");
    }
    if (m_dipole && m_verbosity >= 1) {
        CurcumaLogger::raw("Calculated averaged dipole moment ", m_aver_dipol_linear * 2.5418, " Debye and ", m_aver_dipol_linear * 2.5418 * 3.3356, " Cm [e-30]");
    }

#ifdef USE_Plumed
    if (m_mtd) {
        plumed_finalize(m_plumedmain);
    }
#endif
    if (m_rmsd_mtd) {
        if (m_verbosity >= 1)
            CurcumaLogger::raw("Sum of Energy of COLVARs:");
        // Claude Generated (Jul 2026): the final hills dump must TRUNCATE on its first structure and
        // append afterwards. The old condition "i == j && i == 0" only truncates when bias thread 0
        // owns a structure at position 0 -- with an empty thread 0 (round-robin distribution) every
        // structure was appended, so a stale .mtd.xyz (e.g. from an earlier run sharing the same BMT
        // directory) silently got this run's hills appended to it and the restart reload then read a
        // mixture of two runs.
        bool first_hill_dump = true;
        for (int i = 0; i < m_bias_threads.size(); ++i) {
            auto structures = m_bias_threads[i]->getBiasStructure();
            for (int j = 0; j < structures.size(); ++j) {
                if (m_verbosity >= 1)
                    CurcumaLogger::raw(structures[j].rmsd_reference, "\t", structures[j].energy, "\t", structures[j].counter / static_cast<double>(m_colvar_incr) * 100);
                m_rmsd_mtd_molecule.setGeometry(structures[j].geometry);
                m_rmsd_mtd_molecule.setEnergy(structures[j].energy);
                m_rmsd_mtd_molecule.setName(std::to_string(structures[j].index) + " " + std::to_string(structures[j].rmsd_reference));
                if (first_hill_dump) {
                    m_rmsd_mtd_molecule.writeXYZFile(outputPath(Basename() + ".mtd.xyz"));
                    first_hill_dump = false;
                } else
                    m_rmsd_mtd_molecule.appendXYZFile(outputPath(Basename() + ".mtd.xyz"));
            }
        }
        // Claude Generated (Jul 2026): RMSD-MTD screen accounting -- how many bias hills the
        // Gaussian-cutoff screen skipped (Kabsch fits avoided) over the run. Direct measure of the
        // per-step bias-evaluation speedup for large pools. Printed once at run end.
        long long bias_total = m_bias_hills_evaluated + m_bias_hills_screened;
        double screen_pct = bias_total > 0 ? 100.0 * static_cast<double>(m_bias_hills_screened) / static_cast<double>(bias_total) : 0.0;
        if (m_verbosity >= 1)
            std::cout << fmt::format(
                "RMSD-MTD screen: {} hills computed, {} screened ({:.1f}% Kabsch fits skipped); MTD wall time {} ms",
                m_bias_hills_evaluated, m_bias_hills_screened, screen_pct, m_mtd_time) << std::endl;
        writeMtdProvenance();
    }
    // Claude Generated (Sep 2026): one line on the Rg flooding, so a log shows what the term did.
    if (m_rg_flood && m_verbosity >= 1)
        std::cout << fmt::format("Rg flooding: {} hill(s) deposited by this run (+{} seeded), sigma {:.3f} A, W0 {:.5f} Eh, "
                                 "Rg visited {:.3f}-{:.3f} A{}",
            m_rg_flood_deposits, static_cast<int>(m_rg_seed_hills.size()), m_rg_flood_sigma_eff, m_rg_flood_w0_eff,
            m_rg_seen_min, m_rg_seen_max,
            m_rg_flood_armed ? "" : " (never armed -- run shorter than rg_flood_warmup)") << std::endl;
    // Per-instance filename so concurrent MD workers don't overwrite each other's final dump.
    std::ofstream restart_file(snapshotPath(Basename() + ".final.json"));
    nlohmann::json restart;
    restart[MethodName()[0]] = WriteRestartInformation();
    restart_file << restart << std::endl;
    if (m_run_aborted == false)
        std::remove(snapshotPath("curcuma_restart.json").c_str());

    // Claude Generated 2026: close CSV status file (also closed by the ofstream
    // destructor if finalizeRun() is skipped on an early abort).
    if (m_csv_file.is_open())
        m_csv_file.close();

    m_run_prepared = false;
}

// Claude Generated (Jul 2026): RMSD-MTD provenance diagnostics. Writes, via the BMT output path,
// <base>.mtd_hills.csv (one row per deposited hill: where/why it was born + final height),
// <base>.mtd_coverage.csv (+ _statistics) with the nearest-neighbour RMSD spacing, and gnuplot
// scripts (deposition map + coverage histogram). Mirrors the scattering .csv/.gnu pattern and does
// NOT invoke gnuplot. See docs/RMSD_MTD_TEXTBOOK.md section 7.
void SimpleMD::writeMtdProvenance()
{
    if (!m_rmsd_mtd || !m_rmsd_mtd_diag || m_verbosity < 1 || m_mtd_deposits.empty())
        return;

    // Final hill set (index, counter, geometry) from whichever path was active this run.
    std::vector<BiasStructure> final_hills;
    if (m_shared_pool) {
        final_hills = m_shared_pool->snapshot();
    } else {
        for (auto* t : m_bias_threads) {
            auto s = t->getBiasStructure();
            final_hills.insert(final_hills.end(), s.begin(), s.end());
        }
    }
    std::unordered_map<int, double> final_counter;
    for (const auto& h : final_hills)
        final_counter[h.index] = h.counter;

    const std::string base = Basename();

    // 1. Provenance table: one row per deposited hill.
    {
        std::ofstream f(outputPath(base + ".mtd_hills.csv"));
        f << "# index,step,time_fs,energy_Eh,rmsd_ref,trigger,counter_final,cycle,persistent\n";
        for (const auto& d : m_mtd_deposits) {
            auto it = final_counter.find(d.index);
            double cf = (it != final_counter.end()) ? it->second : 0.0;
            const char* trig = d.trigger == 'I' ? "initial"
                : (d.trigger == 'D' ? "displacement" : "bias_below_vmin");
            f << d.index << ',' << static_cast<long long>(d.step) << ',' << d.time_fs << ','
              << d.energy << ',' << d.rmsd_ref << ',' << trig << ',' << cf << ','
              << d.cycle << ',' << (d.persistent ? 1 : 0) << '\n';
        }
    }

    // 2. Coverage: nearest-neighbour best-fit RMSD among the final hills (doubles as a spacing check).
    std::vector<double> nn;
    if (final_hills.size() >= 2) {
        RMSDDriver driver;
        Molecule a(m_molecule), b(m_molecule);
        std::ofstream f(outputPath(base + ".mtd_coverage.csv"));
        f << "# index,nn_rmsd\n";
        for (size_t i = 0; i < final_hills.size(); ++i) {
            a.setGeometry(final_hills[i].geometry);
            driver.setReference(a);
            double best = -1.0;
            for (size_t j = 0; j < final_hills.size(); ++j) {
                if (i == j)
                    continue;
                b.setGeometry(final_hills[j].geometry);
                driver.setTarget(b);
                double r = driver.BestFitRMSD();
                if (best < 0 || r < best)
                    best = r;
            }
            if (best >= 0) {
                nn.push_back(best);
                f << final_hills[i].index << ',' << best << '\n';
            }
        }
    }
    if (!nn.empty()) {
        double mn = nn[0], mx = nn[0], sum = 0.0;
        int above = 0;
        for (double v : nn) {
            mn = std::min(mn, v);
            mx = std::max(mx, v);
            sum += v;
            if (v > m_r_dep)
                ++above;
        }
        std::ofstream f(outputPath(base + ".mtd_coverage_statistics.csv"));
        f << "# n,min,mean,max,r_dep,count_above_r_dep\n";
        f << nn.size() << ',' << mn << ',' << (sum / static_cast<double>(nn.size())) << ',' << mx
          << ',' << m_r_dep << ',' << above << '\n';
    }

    // 3. gnuplot scripts (leave .gnu + .csv; do not invoke gnuplot, like the scattering handler).
    {
        std::ofstream g(outputPath(base + ".mtd_hills.gnu"));
        g << "set terminal pngcairo size 1000,700\n";
        g << "set output '" << base << ".mtd_hills_plot.png'\n";
        g << "set datafile separator ','\n";
        g << "set title 'RMSD-MTD deposition map: origin of stored structures'\n";
        g << "set xlabel 'MD step'\n";
        g << "set ylabel 'RMSD to reference (A)'\n";
        g << "set cblabel 'final counter (hill height / k)'\n";
        g << "plot '" << base << ".mtd_hills.csv' using 2:5:7 with points pt 7 ps 1.2 palette title 'hills'\n";
    }
    if (!nn.empty()) {
        std::ofstream g(outputPath(base + ".mtd_coverage.gnu"));
        g << "set terminal pngcairo size 900,600\n";
        g << "set output '" << base << ".mtd_coverage_plot.png'\n";
        g << "set datafile separator ','\n";
        g << "binw=0.05\n";
        g << "bin(x)=binw*floor(x/binw)\n";
        g << "set title 'Nearest-neighbour hill spacing (target r_dep=" << m_r_dep << " A)'\n";
        g << "set xlabel 'nearest-neighbour RMSD (A)'\n";
        g << "set ylabel 'count'\n";
        g << "set boxwidth binw\n";
        g << "set style fill solid 0.5\n";
        g << "set arrow from " << m_r_dep << ", graph 0 to " << m_r_dep << ", graph 1 nohead lc rgb 'red' lw 2\n";
        g << "plot '" << base << ".mtd_coverage.csv' using (bin($2)):(1.0) smooth freq with boxes title 'nn RMSD'\n";
    }

    if (m_verbosity >= 1)
        std::cout << "RMSD-MTD provenance: " << m_mtd_deposits.size() << " deposits written to "
                  << base << ".mtd_hills.csv (+ coverage, gnuplot)" << std::endl;
    // Claude Generated (Aug 2026): a run that keeps proposing hills on a molecule which has come
    // apart is not exploring any more -- say so, even though the deposits themselves are refused.
    if (m_deposits_rejected > 0 && m_verbosity >= 1)
        fmt::print(fg(fmt::color::orange),
            "RMSD-MTD: {} deposit(s) refused -- the molecule had fragmented at that point "
            "(they would have biased a structure that no longer exists).\n",
            m_deposits_rejected);
}

/* Claude Generated 2026 - Queue external per-atom force contribution for the
 * next step() call. Forces are in Hartree/Bohr (same units as m_eigen_gradient).
 * The contribution is added additively and then cleared, so callers must re-queue
 * each step while a user drag is active. Shape check: forces must match (natoms, 3). */
void SimpleMD::ApplyExtraPotential()
{
    // Claude Generated 2026: additional potential W(R) set by the caller (setExtraPotential()).
    // Added to the gradient BEFORE m_gradient_true is stored, so trueGradient() = d(E + walls + W)/dR,
    // i.e. the gradient of the potential the dynamics actually samples.
    if (!m_extra_potential)
        return;
    Geometry g;
    m_extra_energy = m_extra_potential(m_eigen_geometry, g);
    if (g.rows() == m_eigen_gradient.rows() && g.cols() == m_eigen_gradient.cols()) {
        m_eigen_gradient += g;
        m_extra_gradient = g; // same step as m_gradient_true, see extraPotentialGradient()
    } else {
        m_extra_gradient.resize(0, 3);
    }
}

/* Claude Generated 2026: umbrella restraint on a distance difference (docs/UMBRELLA_Q.md).
 *   q = |R_i - R_j| - |R_i - R_k|,   W = kappa/2 (q - q0)^2
 *   dW/dR_i = kappa (q - q0) [ (R_i - R_j)/d_ij - (R_i - R_k)/d_ik ]
 *   dW/dR_j = -kappa (q - q0) (R_i - R_j)/d_ij,   dW/dR_k = +kappa (q - q0) (R_i - R_k)/d_ik
 * Units: R in Angstrom, kappa in Eh/A^2, W in Eh, gradient in Eh/A (SimpleMD internal units). */
double SimpleMD::umbrellaQEnergy(const UmbrellaQ& u, const Geometry& R, Geometry& grad, double* q, double* dij, double* dik)
{
    const Eigen::RowVector3d rij = R.row(u.i) - R.row(u.j), rik = R.row(u.i) - R.row(u.k);
    const double d1 = rij.norm(), d2 = rik.norm(), dq = (d1 - d2) - u.q0;
    grad = Geometry::Zero(R.rows(), 3);
    grad.row(u.i) = u.kappa * dq * (rij / d1 - rik / d2);
    grad.row(u.j) = -u.kappa * dq * rij / d1;
    grad.row(u.k) = u.kappa * dq * rik / d2;
    if (q) *q = d1 - d2;
    if (dij) *dij = d1;
    if (dik) *dik = d2;
    return 0.5 * u.kappa * dq * dq;
}

bool SimpleMD::parseUmbrellaQ(const std::string& spec, int natoms, UmbrellaQ& out, std::string& error)
{
    std::vector<std::string> f;
    std::stringstream ss(spec);
    for (std::string t; std::getline(ss, t, ',');)
        f.push_back(t);
    if (f.size() != 5) {
        error = "expected 5 comma-separated fields i,j,k,q0,kappa, got " + std::to_string(f.size());
        return false;
    }
    int idx[3];
    double q0 = 0.0, kappa = 0.0;
    try {
        for (int n = 0; n < 3; ++n) {
            std::size_t pos = 0;
            idx[n] = std::stoi(f[n], &pos);
            if (f[n].find_first_not_of(" ", pos) != std::string::npos) throw std::invalid_argument(f[n]);
        }
        std::size_t p1 = 0, p2 = 0;
        q0 = std::stod(f[3], &p1);
        kappa = std::stod(f[4], &p2);
        if (f[3].find_first_not_of(" ", p1) != std::string::npos || f[4].find_first_not_of(" ", p2) != std::string::npos)
            throw std::invalid_argument("trailing text");
    } catch (const std::exception&) {
        error = "non-numeric field";
        return false;
    }
    for (int n = 0; n < 3; ++n)
        if (idx[n] < 1 || idx[n] > natoms) {
            error = "atom index " + std::to_string(idx[n]) + " out of range 1.." + std::to_string(natoms);
            return false;
        }
    if (idx[0] == idx[1] || idx[0] == idx[2] || idx[1] == idx[2]) {
        error = "atom indices must be distinct";
        return false;
    }
    if (!(kappa > 0.0) || !std::isfinite(q0) || !std::isfinite(kappa)) {
        error = "kappa must be > 0 (kcal/mol/A^2)";
        return false;
    }
    out.i = idx[0] - 1;
    out.j = idx[1] - 1;
    out.k = idx[2] - 1;
    out.q0 = q0;
    out.kappa = CurcumaUnit::Energy::kcalmol_to_hartree(kappa); // kcal/mol/A^2 -> Eh/A^2
    return true;
}

void SimpleMD::WriteUmbrellaQ(int step, double time_fs)
{
    Geometry g;
    double q = 0.0, dij = 0.0, dik = 0.0;
    const double W = umbrellaQEnergy(m_umbrella_q, m_eigen_geometry, g, &q, &dij, &dik);
    m_umbrella_q_file << fmt::format("{},{:.4f},{:.8f},{:.8f},{:.8f},{:.10e},{:.10f},{:.10f}\n",
        step, time_fs, q, dij, dik, W, m_Epot, m_Ekin);
}

/* Claude Generated 2026: signed dihedral phi(i,j,k,l), IUPAC / Klyne-Prelog sign convention:
 * looking along j -> k, phi > 0 when the front bond j-i turns clockwise (< 180 deg) onto the back
 * bond k-l; cis 0, gauche +-60, trans 180. Identical to gfnff_geometry.h calculateDihedralAngle
 * (checked in test_umbrella_q). Molecule::CalculateDihedral is NOT this convention (0..2pi, and it
 * clamps the unnormalised normal dot product), do not compare against it.  With F = R_i - R_j, G = R_j - R_k, H = R_l - R_k, A = F x G, B = H x G:
 *   cos phi = A.B / (|A||B|),   sin phi = (B x A).G / (|A||B||G|),   phi = atan2(sin, cos)
 * Gradient (Blondel & Karplus, J. Comput. Chem. 17, 1132 (1996); Bekker et al.):
 *   dphi/dR_i = -|G|/|A|^2 A
 *   dphi/dR_j = +|G|/|A|^2 A + (F.G)/(|A|^2|G|) A - (H.G)/(|B|^2|G|) B
 *   dphi/dR_k = +(H.G)/(|B|^2|G|) B - (F.G)/(|A|^2|G|) A - |G|/|B|^2 B
 *   dphi/dR_l = +|G|/|B|^2 B
 * |A| = |F||G| sin(angle ijk) and |B| = |H||G| sin(angle jkl): a linear bond angle makes phi
 * undefined, so |sin| < 1e-6 throws instead of dividing by zero. */
double SimpleMD::dihedralAngle(const Geometry& R, int i, int j, int k, int l, Eigen::Matrix<double, 4, 3>* dphi)
{
    const Eigen::Vector3d F = (R.row(i) - R.row(j)).transpose();
    const Eigen::Vector3d G = (R.row(j) - R.row(k)).transpose();
    const Eigen::Vector3d H = (R.row(l) - R.row(k)).transpose();
    const Eigen::Vector3d A = F.cross(G), B = H.cross(G);
    const double nA = A.norm(), nB = B.norm(), nG = G.norm();
    if (nG == 0.0 || nA < 1e-6 * F.norm() * nG || nB < 1e-6 * H.norm() * nG)
        throw std::runtime_error(fmt::format("umbrella_cv dihedral {}-{}-{}-{}: bond angle {}-{}-{} or {}-{}-{} is linear "
                                             "(|sin| < 1e-6), the dihedral is undefined",
            i + 1, j + 1, k + 1, l + 1, i + 1, j + 1, k + 1, j + 1, k + 1, l + 1));
    const double phi = std::atan2(B.cross(A).dot(G) / (nA * nB * nG), A.dot(B) / (nA * nB));
    if (dphi) {
        const double fg = F.dot(G), hg = H.dot(G), a2 = nA * nA, b2 = nB * nB;
        dphi->row(0) = -nG / a2 * A;
        dphi->row(1) = nG / a2 * A + fg / (a2 * nG) * A - hg / (b2 * nG) * B;
        dphi->row(2) = hg / (b2 * nG) * B - fg / (a2 * nG) * A - nG / b2 * B;
        dphi->row(3) = nG / b2 * B;
    }
    return phi;
}

/* Claude Generated 2026: general umbrella restraint (docs/UMBRELLA_Q.md), W = kappa/2 (q - q0)^2.
 *   diff:     q = d_ij - d_ik                 -> umbrellaQEnergy (same code as umbrella_q)
 *   sum:      q = d_ij + d_kl,  dW/dR_i = kappa (q - q0) (R_i - R_j)/d_ij = -dW/dR_j,
 *                               dW/dR_k = kappa (q - q0) (R_k - R_l)/d_kl = -dW/dR_l
 *   dihedral: dq = phi - phi0 wrapped to [-pi, pi] (periodic), dW/dR = kappa dq dphi/dR
 * Units: R in Angstrom, kappa in Eh/A^2 (diff, sum) or Eh/rad^2 (dihedral), gradient in Eh/A.
 * When i == k or j == l in a sum, the row contributions add up (+=). */
double SimpleMD::umbrellaCVEnergy(const UmbrellaCV& u, const Geometry& R, Geometry& grad, double* cv, double* a1, double* a2)
{
    if (u.type == UmbrellaCV::Diff) {
        UmbrellaQ q;
        q.i = u.i;
        q.j = u.j;
        q.k = u.k;
        q.q0 = u.q0;
        q.kappa = u.kappa;
        return umbrellaQEnergy(q, R, grad, cv, a1, a2);
    }
    grad = Geometry::Zero(R.rows(), 3);
    if (u.type == UmbrellaCV::Com) { // Claude Generated Dec 2026: distance of two mass-weighted group centres
        Eigen::RowVector3d ca = Eigen::RowVector3d::Zero(), cb = Eigen::RowVector3d::Zero();
        for (std::size_t n = 0; n < u.ga.size(); ++n)
            ca += u.wa[n] * R.row(u.ga[n]);
        for (std::size_t n = 0; n < u.gb.size(); ++n)
            cb += u.wb[n] * R.row(u.gb[n]);
        const Eigen::RowVector3d r = ca - cb;
        const double d = r.norm(), dq = d - u.q0;
        const Eigen::RowVector3d e = d > 0.0 ? Eigen::RowVector3d(r / d) : Eigen::RowVector3d::Zero();
        for (std::size_t n = 0; n < u.ga.size(); ++n)
            grad.row(u.ga[n]) += u.kappa * dq * u.wa[n] * e;
        for (std::size_t n = 0; n < u.gb.size(); ++n)
            grad.row(u.gb[n]) -= u.kappa * dq * u.wb[n] * e;
        if (cv) *cv = d;
        if (a1) *a1 = d;
        if (a2) *a2 = 0.0;
        return 0.5 * u.kappa * dq * dq;
    }
    if (u.type == UmbrellaCV::Sum) {
        const Eigen::RowVector3d rij = R.row(u.i) - R.row(u.j), rkl = R.row(u.k) - R.row(u.l);
        const double d1 = rij.norm(), d2 = rkl.norm(), dq = (d1 + d2) - u.q0;
        grad.row(u.i) += u.kappa * dq * rij / d1;
        grad.row(u.j) -= u.kappa * dq * rij / d1;
        grad.row(u.k) += u.kappa * dq * rkl / d2;
        grad.row(u.l) -= u.kappa * dq * rkl / d2;
        if (cv) *cv = d1 + d2;
        if (a1) *a1 = d1;
        if (a2) *a2 = d2;
        return 0.5 * u.kappa * dq * dq;
    }
    const double pi = CurcumaUnit::Constants::PI;
    Eigen::Matrix<double, 4, 3> dphi;
    const double phi = dihedralAngle(R, u.i, u.j, u.k, u.l, &dphi);
    const double dq = std::remainder(phi - u.q0, 2.0 * pi); // wrapped to [-pi, pi]
    grad.row(u.i) = u.kappa * dq * dphi.row(0);
    grad.row(u.j) = u.kappa * dq * dphi.row(1);
    grad.row(u.k) = u.kappa * dq * dphi.row(2);
    grad.row(u.l) = u.kappa * dq * dphi.row(3);
    if (cv) *cv = phi;
    if (a1) *a1 = dq;
    if (a2) *a2 = 0.0;
    return 0.5 * u.kappa * dq * dq;
}

bool SimpleMD::parseUmbrellaCV(const std::string& spec, int natoms, UmbrellaCV& out, std::string& error)
{
    const std::size_t comma = spec.find(',');
    std::string type = spec.substr(0, comma);
    type.erase(0, type.find_first_not_of(' '));
    type.erase(type.find_last_not_of(' ') + 1);
    const std::string rest = comma == std::string::npos ? "" : spec.substr(comma + 1);
    if (type == "diff") { // synonym of umbrella_q
        UmbrellaQ q;
        if (!parseUmbrellaQ(rest, natoms, q, error))
            return false;
        out = UmbrellaCV();
        out.type = UmbrellaCV::Diff;
        out.i = q.i;
        out.j = q.j;
        out.k = q.k;
        out.q0 = q.q0;
        out.kappa = q.kappa;
        return true;
    }
    if (type == "com") { // Claude Generated Dec 2026: com,A,B,q0,kappa with A, B atom lists joined by '+'
        std::vector<std::string> f;
        std::stringstream ss(rest);
        for (std::string t; std::getline(ss, t, ',');)
            f.push_back(t);
        if (comma == std::string::npos || f.size() != 4) {
            error = "expected com,A,B,q0,kappa (5 fields; A and B atom lists joined by '+', e.g. 1-146)";
            return false;
        }
        UmbrellaCV c;
        c.type = UmbrellaCV::Com;
        std::vector<int>* groups[2] = { &c.ga, &c.gb };
        try {
            for (int g = 0; g < 2; ++g) {
                std::stringstream gs(f[g]);
                for (std::string t; std::getline(gs, t, '+');) {
                    t.erase(std::remove(t.begin(), t.end(), ' '), t.end());
                    if (t.empty()) throw std::invalid_argument("empty list entry");
                    const std::size_t dash = t.find('-');
                    std::size_t pos = 0;
                    const int lo = std::stoi(t, &pos);
                    int hi = lo;
                    if (dash != std::string::npos) {
                        if (pos != dash) throw std::invalid_argument(t);
                        std::size_t pos2 = 0;
                        hi = std::stoi(t.substr(dash + 1), &pos2);
                        if (dash + 1 + pos2 != t.size()) throw std::invalid_argument(t);
                    } else if (pos != t.size())
                        throw std::invalid_argument(t);
                    if (lo < 1 || hi < lo || hi > natoms) {
                        error = "atom range " + t + " outside 1.." + std::to_string(natoms);
                        return false;
                    }
                    for (int a = lo; a <= hi; ++a)
                        groups[g]->push_back(a - 1);
                }
                if (groups[g]->empty()) throw std::invalid_argument("empty group");
            }
            std::size_t p0 = 0, p1 = 0;
            c.q0 = std::stod(f[2], &p0);
            const double kcal = std::stod(f[3], &p1);
            if (f[2].find_first_not_of(" ", p0) != std::string::npos || f[3].find_first_not_of(" ", p1) != std::string::npos)
                throw std::invalid_argument("trailing characters");
            if (!(kcal > 0.0) || !std::isfinite(kcal) || !std::isfinite(c.q0) || c.q0 < 0.0) {
                error = "kappa must be > 0 (kcal/mol/A^2) and q0 >= 0 (A)";
                return false;
            }
            c.kappa = CurcumaUnit::Energy::kcalmol_to_hartree(kcal);
        } catch (const std::exception&) {
            error = "non-numeric or empty field";
            return false;
        }
        std::vector<int> all = c.ga;
        all.insert(all.end(), c.gb.begin(), c.gb.end());
        std::sort(all.begin(), all.end());
        if (std::adjacent_find(all.begin(), all.end()) != all.end()) {
            error = "groups A and B must be disjoint and without repeated atoms";
            return false;
        }
        c.wa.assign(c.ga.size(), 1.0 / c.ga.size());
        c.wb.assign(c.gb.size(), 1.0 / c.gb.size());
        out = c;
        return true;
    }
    if (type != "sum" && type != "dihedral") {
        error = "unknown type '" + type + "' (expected diff, sum, dihedral or com)";
        return false;
    }
    std::vector<std::string> f;
    std::stringstream ss(rest);
    for (std::string t; std::getline(ss, t, ',');)
        f.push_back(t);
    if (comma == std::string::npos || f.size() != 6) {
        error = "expected " + type + ",i,j,k,l," + (type == "sum" ? "q0" : "phi0") + ",kappa (7 fields)";
        return false;
    }
    int idx[4];
    double v[2];
    try {
        for (int n = 0; n < 4; ++n) {
            std::size_t pos = 0;
            idx[n] = std::stoi(f[n], &pos);
            if (f[n].find_first_not_of(" ", pos) != std::string::npos) throw std::invalid_argument(f[n]);
        }
        for (int n = 0; n < 2; ++n) {
            std::size_t pos = 0;
            v[n] = std::stod(f[4 + n], &pos);
            if (f[4 + n].find_first_not_of(" ", pos) != std::string::npos) throw std::invalid_argument(f[4 + n]);
        }
    } catch (const std::exception&) {
        error = "non-numeric field";
        return false;
    }
    for (int n = 0; n < 4; ++n)
        if (idx[n] < 1 || idx[n] > natoms) {
            error = "atom index " + std::to_string(idx[n]) + " out of range 1.." + std::to_string(natoms);
            return false;
        }
    if (type == "sum" && (idx[0] == idx[1] || idx[2] == idx[3])) {
        error = "sum needs i != j and k != l";
        return false;
    }
    if (type == "dihedral")
        for (int a = 0; a < 4; ++a)
            for (int b = a + 1; b < 4; ++b)
                if (idx[a] == idx[b]) {
                    error = "dihedral atom indices must be distinct";
                    return false;
                }
    if (!(v[1] > 0.0) || !std::isfinite(v[0]) || !std::isfinite(v[1])) {
        error = std::string("kappa must be > 0 (kcal/mol/") + (type == "sum" ? "A^2)" : "rad^2)");
        return false;
    }
    out = UmbrellaCV();
    out.type = type == "sum" ? UmbrellaCV::Sum : UmbrellaCV::Dihedral;
    out.i = idx[0] - 1;
    out.j = idx[1] - 1;
    out.k = idx[2] - 1;
    out.l = idx[3] - 1;
    // q0: Angstrom (sum) or degrees -> rad (dihedral); kappa: kcal/mol per A^2 or rad^2 -> Eh
    out.q0 = type == "sum" ? v[0] : v[0] * CurcumaUnit::Constants::PI / 180.0;
    out.kappa = CurcumaUnit::Energy::kcalmol_to_hartree(v[1]);
    return true;
}

void SimpleMD::setUmbrellaComMasses(UmbrellaCV& u, const std::function<double(int)>& mass)
{
    auto fill = [&](const std::vector<int>& g, std::vector<double>& w) {
        double tot = 0.0;
        for (int a : g)
            tot += mass(a);
        w.resize(g.size());
        for (std::size_t n = 0; n < g.size(); ++n)
            w[n] = tot > 0.0 ? mass(g[n]) / tot : 1.0 / g.size();
    };
    fill(u.ga, u.wa);
    fill(u.gb, u.wb);
}

void SimpleMD::WriteUmbrellaCV(int step, double time_fs)
{
    Geometry g;
    double cv = 0.0, a1 = 0.0, a2 = 0.0;
    const double W = umbrellaCVEnergy(m_umbrella_cv, m_eigen_geometry, g, &cv, &a1, &a2);
    if (m_umbrella_cv.type == UmbrellaCV::Dihedral) {
        const double deg = 180.0 / CurcumaUnit::Constants::PI;
        m_umbrella_cv_file << fmt::format("{},{:.4f},{:.6f},{:.6f},{:.10e},{:.10f},{:.10f}\n",
            step, time_fs, cv * deg, a1 * deg, W, m_Epot, m_Ekin);
    } else
        m_umbrella_cv_file << fmt::format("{},{:.4f},{:.8f},{:.8f},{:.8f},{:.10e},{:.10f},{:.10f}\n",
            step, time_fs, cv, a1, a2, W, m_Epot, m_Ekin);
}

void SimpleMD::applyExternalForces(const Geometry& forces)
{
    if (forces.rows() != m_natoms || forces.cols() != 3)
        return;

    if (m_external_forces.rows() != m_natoms || m_external_forces.cols() != 3)
        m_external_forces = Geometry::Zero(m_natoms, 3);

    m_external_forces = forces;
    m_external_forces_pending = true;
}

void SimpleMD::AdjustRattleTolerance()
{
    m_aver_rattle_Temp /= static_cast<double>(m_rattle_counter);


    if (m_aver_rattle_Temp > m_T0)
        m_rattle_tol_12 -= 0.01;
    else if (m_aver_rattle_Temp < m_T0)
        m_rattle_tol_12 += 0.01;
    if (m_verbosity >= 1)
        CurcumaLogger::raw(m_rattle_counter, " ", m_aver_rattle_Temp, " ", m_rattle_tol_12);
    m_rattle_tol_12 = std::abs(m_rattle_tol_12);
    m_rattle_counter = 0;
    m_aver_rattle_Temp = 0;
}

// Claude Generated (Sep 2026): wall_potential = pbc — see the header for the
// rationale and the limitation. Whole fragments are relocated, never single atoms.
void SimpleMD::wrapIntoContainer()
{
    // A6: with a cell and a periodic energy the cell wrap (applyPeriodicBoundaryConditions) is the wrap.
    if (!m_wall_wrap || m_wall_wrap_by_cell)
        return;

    // Cheap O(N) gate: only pay for the fragment analysis when something actually
    // left. In a well-sized container that is rare.
    bool any_outside = false;
    for (int i = 0; i < m_natoms && !any_outside; ++i) {
        const double x = m_eigen_geometry(i, 0), y = m_eigen_geometry(i, 1), z = m_eigen_geometry(i, 2);
        if (m_wall_type == 1) {
            any_outside = (std::sqrt(x * x + y * y + z * z) > m_wall_spheric_radius);
        } else {
            any_outside = (x < m_wall_x_min || x > m_wall_x_max
                || y < m_wall_y_min || y > m_wall_y_max
                || z < m_wall_z_min || z > m_wall_z_max);
        }
    }
    if (!any_outside)
        return;

    // Fragments from the CURRENT geometry: in a reactive run molecules combine and
    // split, so a list cached at start-up would move the wrong atoms together.
    m_molecule.setGeometry(m_eigen_geometry);
    const std::vector<std::vector<int>> fragments = m_molecule.GetFragments();

    // Clearance a wrapped fragment must find at its destination (Angstrom): below a
    // covalent bond length, so a wrap into a gap is still allowed, but a direct hit
    // is not.
    constexpr double kWrapClearance = 1.8;

    int wrapped = 0, reflected = 0;
    for (const std::vector<int>& fragment : fragments) {
        if (fragment.empty())
            continue;
        // Claude Generated (Dec 2026): a fragment with a held atom stays where it is.
        if (std::any_of(fragment.begin(), fragment.end(), [this](int a) { return isHeld(a); }))
            continue;

        // Centre of mass decides for the whole fragment.
        double mass_sum = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
        for (int a : fragment) {
            const double m = Elements::AtomicMass[m_atomtype[a]];
            mass_sum += m;
            cx += m * m_eigen_geometry(a, 0);
            cy += m * m_eigen_geometry(a, 1);
            cz += m * m_eigen_geometry(a, 2);
        }
        if (mass_sum <= 0.0)
            continue;
        cx /= mass_sum; cy /= mass_sum; cz /= mass_sum;

        double dx = 0.0, dy = 0.0, dz = 0.0;
        double nx = 0.0, ny = 0.0, nz = 0.0;  // outward normal of the crossed boundary
        if (m_wall_type == 1) {
            // Sphere: leave at r, re-enter at the antipodal point, the same distance
            // inside the boundary. A sphere does not tile space, so this is a
            // container rule rather than a lattice translation.
            const double r = std::sqrt(cx * cx + cy * cy + cz * cz);
            if (r <= m_wall_spheric_radius || r < 1e-12)
                continue;
            const double scale = (r - 2.0 * m_wall_spheric_radius) / r;
            dx = cx * scale - cx;
            dy = cy * scale - cy;
            dz = cz * scale - cz;
            nx = cx / r; ny = cy / r; nz = cz / r;
        } else {
            // Box: ordinary per-axis wrap by one box length.
            const double lx = m_wall_x_max - m_wall_x_min;
            const double ly = m_wall_y_max - m_wall_y_min;
            const double lz = m_wall_z_max - m_wall_z_min;
            if (lx <= 0.0 || ly <= 0.0 || lz <= 0.0)
                continue;
            if (cx < m_wall_x_min) { dx = lx * std::ceil((m_wall_x_min - cx) / lx); nx = -1.0; }
            else if (cx > m_wall_x_max) { dx = -lx * std::ceil((cx - m_wall_x_max) / lx); nx = 1.0; }
            if (cy < m_wall_y_min) { dy = ly * std::ceil((m_wall_y_min - cy) / ly); ny = -1.0; }
            else if (cy > m_wall_y_max) { dy = -ly * std::ceil((cy - m_wall_y_max) / ly); ny = 1.0; }
            if (cz < m_wall_z_min) { dz = lz * std::ceil((m_wall_z_min - cz) / lz); nz = -1.0; }
            else if (cz > m_wall_z_max) { dz = -lz * std::ceil((cz - m_wall_z_max) / lz); nz = 1.0; }
            if (dx == 0.0 && dy == 0.0 && dz == 0.0)
                continue;
            const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (nn > 0.0) { nx /= nn; ny /= nn; nz /= nn; }
        }

        // Would the wrapped fragment land on something? Without a minimum-image
        // convention in the energy the destination is genuinely occupied space, and
        // dropping a molecule into it produces an overlap the force field answers
        // with a diverging repulsion (measured: a 0.02 A contact, then NaN one step
        // later). Only wrap into free space. Claude Generated (Sep 2026).
        bool destination_free = true;
        for (int a : fragment) {
            const double px = m_eigen_geometry(a, 0) + dx;
            const double py = m_eigen_geometry(a, 1) + dy;
            const double pz = m_eigen_geometry(a, 2) + dz;
            for (int b = 0; b < m_natoms && destination_free; ++b) {
                if (std::find(fragment.begin(), fragment.end(), b) != fragment.end())
                    continue;
                const double ddx = px - m_eigen_geometry(b, 0);
                const double ddy = py - m_eigen_geometry(b, 1);
                const double ddz = pz - m_eigen_geometry(b, 2);
                if (ddx * ddx + ddy * ddy + ddz * ddz < kWrapClearance * kWrapClearance)
                    destination_free = false;
            }
            if (!destination_free)
                break;
        }

        if (!destination_free) {
            ++m_container_refused;
            // Occupied: reflect the fragment elastically instead. Reversing the
            // outward component of its centre-of-mass velocity keeps it in the
            // container and conserves kinetic energy exactly, so this fallback does
            // not heat the system either. Internal motion is untouched.
            double vn = 0.0;
            for (int a : fragment) {
                const double m = Elements::AtomicMass[m_atomtype[a]];
                vn += m * (m_eigen_velocities(a, 0) * nx + m_eigen_velocities(a, 1) * ny
                    + m_eigen_velocities(a, 2) * nz);
            }
            vn /= mass_sum;
            if (vn > 0.0) {  // only when it is actually leaving
                for (int a : fragment) {
                    m_eigen_velocities(a, 0) -= 2.0 * vn * nx;
                    m_eigen_velocities(a, 1) -= 2.0 * vn * ny;
                    m_eigen_velocities(a, 2) -= 2.0 * vn * nz;
                }
                ++reflected;
                ++m_container_reflections;
            }
            continue;
        }

        // One common translation keeps the fragment's internal geometry and its
        // velocities untouched, so the wrap adds no energy.
        for (int a : fragment) {
            m_eigen_geometry(a, 0) += dx;
            m_eigen_geometry(a, 1) += dy;
            m_eigen_geometry(a, 2) += dz;
        }
        ++wrapped;
        ++m_container_wraps;
    }

    if (wrapped > 0)
        m_molecule.setGeometry(m_eigen_geometry);
    if ((wrapped > 0 || reflected > 0) && m_verbosity >= 2)
        CurcumaLogger::info(fmt::format(
            "Container: {} molecule(s) re-entered on the opposite side, {} reflected (destination occupied)",
            wrapped, reflected));
}

// Claude Generated (Oct 2025, changed Nov 2026 for WP-PERIODIC-NONBONDED A1): Apply Periodic
// Boundary Conditions. Wraps whole fragments by their centre of mass into the central cell.
// The former per-atom wrap into fractional [0,1) tore every molecule that crossed a face, and
// the bonded terms use raw coordinate differences, so a torn bond became a ~L long bond.
// Fragments come from the covalent-radius bond graph of Molecule::GetFragments() (with a cell
// it uses minimum-image distances), as in wrapIntoContainer(). Systems with CG beads
// (m_is_cg_system) keep the per-bead wrap: a CG bead has a 2 A "covalent radius", so the bond graph would merge a dense melt into
// one fragment and nothing would ever be wrapped.
void SimpleMD::applyPeriodicBoundaryConditions()
{
    // A6b (Nov 2026): only a periodic energy (cell AND EnergyCalculator::hasPeriodicEnergy()) is wrapped.
    // For every other method the energy does not read the cell, so a wrap changes nothing but can put a
    // fragment onto another one (no clearance test here); it also fought the container wrap (+L/-L per step).
    if (!m_periodic_energy) return;

    const Eigen::Matrix3d cell = m_molecule.getUnitCell();
    const Eigen::Matrix3d cell_inv = m_molecule.getUnitCellInverse();

    // Cheap O(N) gate, as in wrapIntoContainer(): the O(N^2) fragment analysis only runs when
    // some atom is outside fractional [0,1). (A molecule straddling a face keeps it running.)
    bool any_outside = false;
    for (int i = 0; i < m_natoms && !any_outside; ++i) {
        const Eigen::Vector3d frac = cell_inv * Eigen::Vector3d(m_eigen_geometry(i, 0), m_eigen_geometry(i, 1), m_eigen_geometry(i, 2));
        any_outside = (frac.minCoeff() < 0.0 || frac.maxCoeff() >= 1.0);
    }
    if (!any_outside)
        return;

    std::vector<std::vector<int>> fragments;
    if (m_is_cg_system) {
        fragments.resize(m_natoms);
        for (int i = 0; i < m_natoms; ++i)
            fragments[i] = { i };
    } else {
        // Fragments from the CURRENT geometry (reactive runs combine and split molecules).
        phaseLap(m_phase.wrap);
        m_molecule.setGeometry(m_eigen_geometry);
        fragments = m_molecule.GetFragments();
        phaseLap(m_phase.frag);
    }
    std::vector<double> masses(m_natoms);
    for (int i = 0; i < m_natoms; ++i)
        masses[i] = Elements::AtomicMass[m_atomtype[i]];

    // Claude Generated (Dec 2026): a fragment with a held atom is never moved (also not by a lattice vector).
    if (!m_held_list.empty())
        fragments.erase(std::remove_if(fragments.begin(), fragments.end(), [this](const std::vector<int>& f) {
            return std::any_of(f.begin(), f.end(), [this](int a) { return isHeld(a); });
        }), fragments.end());
    const int moved = PBCUtils::wrapFragmentsIntoCell(m_eigen_geometry, masses, fragments, cell, cell_inv);
    m_cell_wraps += moved;

    // Update molecule geometry after PBC wrapping
    if (moved > 0)
        m_molecule.setGeometry(m_eigen_geometry);
}

/* Claude Generated (Sep 2026): threshold of the step-rejection criterion, in Hartree.
 *
 * An absolute per-step tolerance is not usable as a default. The energy error of velocity-Verlet
 * is not a drift but a bounded oscillation whose amplitude is the sum over all modes, so it grows
 * with the system: measured at 300 K and dt = 1 fs, the median per-step |dE| is 0.30 kcal/mol for
 * a single water, 2.7 for 40 waters and 136 for a healthy 1410-atom polymer. A fixed number would
 * reject every step of the polymer or no step of the water.
 *
 * What IS system-independent is the spread within a run. Over the same three systems plus two
 * water clusters, the largest |dE| of a healthy phase is 1.7 to 3.4 times the median of that
 * phase, while the step that destroys a trajectory is 2600 to 5000 times it. Three orders of
 * magnitude separate the two, so the threshold is taken as a multiple of the RUNNING MEDIAN of
 * the steps accepted so far (adaptive_step_factor) - self-calibrating, with no number the user
 * has to know about their system.
 *
 * Until enough steps have been accepted to form that median, and as a ceiling afterwards, the
 * thermal energy N_dof * kB * T / 2 is used (adaptive_step_tol as a fraction of it); the healthy
 * maximum measured over all five systems is 0.65 of it, the destructive steps 124 and 134.
 */
double SimpleMD::adaptiveStepTolerance() const
{
    const double T_ref = std::max(m_T0, 1.0);
    const double cap = m_adaptive_step_tol * 0.5 * kb_Eh * T_ref * static_cast<double>(m_dof);
    if (static_cast<int>(m_drift_history.size()) < m_adaptive_warmup)
        return cap;
    std::vector<double> sorted(m_drift_history.begin(), m_drift_history.end());
    const std::size_t mid = sorted.size() / 2;
    std::nth_element(sorted.begin(), sorted.begin() + mid, sorted.end());
    return std::min(cap, m_adaptive_step_factor * sorted[mid]);
}

/*! \brief Claude Generated (Sep 2026): kinetic energy of the hottest atom over the per-atom
 *  mean. See hottestAtomRatio() in the header for why this is the observable that keeps its
 *  contrast at 7320 atoms where the total energy does not. */
double SimpleMD::hottestAtomRatio() const
{
    double total = 0.0, hottest = 0.0;
    for (int i = 0; i < m_natoms; ++i) {
        const double vx = m_eigen_velocities.data()[3 * i + 0];
        const double vy = m_eigen_velocities.data()[3 * i + 1];
        const double vz = m_eigen_velocities.data()[3 * i + 2];
        const double e = m_eigen_masses.data()[3 * i] * (vx * vx + vy * vy + vz * vz);
        total += e;
        if (e > hottest)
            hottest = e;
    }
    const int mobile = m_natoms - static_cast<int>(m_held_list.size()); // Claude Generated (Dec 2026)
    if (!(total > 0.0) || mobile <= 1)
        return 0.0;
    return hottest / (total / static_cast<double>(mobile));
}

/* Claude Generated (Sep 2026): one integration step, optionally with step rejection.
 *
 * Velocity-Verlet is accurate only while dt stays well inside the period of the stiffest mode,
 * and that mode is a property of the CURRENT geometry rather than of the molecule: a GFN-FF O-H
 * bond stiffens from 3817 to 10758 cm^-1 when it is compressed to 0.70 A (docs/MD_LARGE_SYSTEMS.md).
 * With thousands of hydrogens such a compression happens somewhere eventually, and the one
 * violating step injects energy that the thermostat then spreads over the whole system - the
 * heating this file's users reported on 7320-atom systems.
 *
 * The remedy is ordinary numerics, not a constraint and not a mass modification: measure the
 * quantity the step is supposed to conserve, and if the step violated it, discard the step and
 * redo it with a subdivided time step. The physics is unchanged - a smaller step is still
 * velocity-Verlet on the same potential - and the cost is paid only where it is needed.
 *
 * Conserved quantity: E_pot + E_kin with the kinetic energy taken BEFORE the thermostat
 * (m_ekin_pre_thermostat), because the thermostat legitimately changes E_kin and must not count
 * as a violation; the bath work over the step is measured in ApplyThermostat() and subtracted,
 * so the criterion is exact for every thermostat. The threshold is adaptiveStepTolerance().
 */
void SimpleMD::IntegratorStep()
{
    if (!m_adaptive_step) {
        Integrator();
        return;
    }

    const double E_before = m_Epot + m_Ekin;
    const Geometry geo_save = m_eigen_geometry;
    const Geometry vel_save = m_eigen_velocities;
    const Geometry grad_save = m_eigen_gradient;
    const double epot_save = m_Epot, ekin_save = m_Ekin, temp_save = m_T;
    const double ekin_exchange_save = m_Ekin_exchange;
    const double exchange_save = m_thermostat_work;
    const std::vector<double> xi_save = m_xi;

    Integrator();

    const double tol = adaptiveStepTolerance();
    static const bool debug = std::getenv("CURCUMA_ADAPTIVE_DEBUG") != nullptr;
    int substeps = m_adaptive_substeps;
    for (int retry = 0; retry <= m_adaptive_max_retry; ++retry) {
        const double bath_work = m_thermostat_work - exchange_save;
        const double drift = std::abs((m_Epot + m_ekin_pre_thermostat) - E_before - bath_work);

        // Local channel: the hottest atom relative to the per-atom mean. Its own running
        // median calibrates it, exactly as the drift does above, so no absolute energy enters.
        double hot = 0.0, hot_tol = 0.0;
        bool hot_violation = false;
        if (m_adaptive_local) {
            hot = hottestAtomRatio();
            // No fixed ceiling during the warm-up: the healthy value of this ratio depends on
            // the setup (thermal regions hold different temperatures, so one atom may legally
            // sit far above the GLOBAL per-atom mean), and a ceiling that a run starts above
            // would reject every step forever without the median ever filling. Until there is
            // enough history the local channel only observes; the global one still guards.
            if (static_cast<int>(m_hot_history.size()) >= m_adaptive_warmup) {
                std::vector<double> sorted(m_hot_history.begin(), m_hot_history.end());
                const std::size_t mid = sorted.size() / 2;
                std::nth_element(sorted.begin(), sorted.begin() + mid, sorted.end());
                hot_tol = m_adaptive_hot_factor * sorted[mid];
                hot_violation = !std::isfinite(hot) || hot > hot_tol;
            }
        }

        if (debug)
            std::cerr << "ADAPT " << m_step << " retry " << retry << " drift "
                      << drift * 627.5094740631 << " kcal/mol  tol "
                      << tol * 627.5094740631 << "  hot " << hot << "  hot_tol " << hot_tol
                      << std::endl;
        if (!m_unstable && std::isfinite(drift) && drift <= tol && !hot_violation) {
            // Only a step accepted on the FIRST attempt calibrates the running median. A
            // subdivided step has a smaller drift than the one it replaced but still a larger
            // one than an ordinary step, so feeding those back would let a degenerating
            // trajectory raise its own threshold - measured on a 100-water cluster: doing so
            // left +1.50 Eh over 200 fs with 89 rejections, against -0.01 Eh with 8 when the
            // threshold stayed anchored.
            if (retry == 0) {
                m_drift_history.push_back(drift);
                if (static_cast<int>(m_drift_history.size()) > m_adaptive_history)
                    m_drift_history.pop_front();
                if (m_adaptive_local) {
                    m_hot_history.push_back(hot);
                    if (static_cast<int>(m_hot_history.size()) > m_adaptive_history)
                        m_hot_history.pop_front();
                }
            }
            return;
        }
        if (retry == m_adaptive_max_retry) {
            ++m_adaptive_failed;  // keep the last attempt; normal instability handling follows
            return;
        }
        ++m_adaptive_rejections;
        if (hot_violation && std::isfinite(drift) && drift <= tol)
            ++m_adaptive_local_rejections;  // the global channel would have let this one pass

        m_eigen_geometry = geo_save;
        m_eigen_velocities = vel_save;
        m_eigen_gradient = grad_save;
        m_Epot = epot_save;
        m_Ekin = ekin_save;
        m_T = temp_save;
        m_Ekin_exchange = ekin_exchange_save;
        m_thermostat_work = exchange_save;
        m_xi = xi_save;
        m_unstable = false;

        const double dT_full = m_dT;
        m_dT = dT_full / substeps;
        m_in_adaptive_substep = true;
        for (int s = 0; s < substeps && !m_unstable; ++s)
            Integrator();
        m_in_adaptive_substep = false;
        m_dT = dT_full;
        substeps *= m_adaptive_substeps;
    }
}

void SimpleMD::Verlet()
{
    // CRITICAL FIX (Feb 2026): Check gradient for NaN/Inf BEFORE integration
    // Aromatic systems (benzene) can produce gradient singularities at φ=180° or ω=0
    // Early detection prevents NaN propagation through velocity/position updates
    for (int i = 0; i < 3 * m_natoms; ++i) {
        if (!std::isfinite(m_eigen_gradient.data()[i])) {
            CurcumaLogger::error("NaN/Inf gradient at coordinate " + std::to_string(i) +
                               " (atom " + std::to_string(i/3) + ") before integration");
            m_unstable = true;
            return;
        }
    }

    // Claude Generated (Sep 2026): -md.time_step, -md.MaxTime and every reported time are REAL
    // femtoseconds. The integrator works in Angstrom / amu / Hartree, whose own time unit is
    // sqrt(amu*A^2/Eh) = 1.9516144 fs (CurcumaUnit::Constants::MD_TIME_UNIT_FS). This is one of
    // the three places where a user time meets the integrator (Verlet, Rattle, NoseHover), so the
    // conversion belongs here and nowhere else: every other use of m_dT (m_currentStep, m_maxtime,
    // the m_coupling/m_dT ratios of Berendsen/CSVR/Andersen, print/dump cadence, rm_COM, the MTD
    // deposit stride, COLVAR and restart) only counts or schedules time and stays in femtoseconds.
    // Before this conversion existed, -md.time_step 1.0 integrated 1.9516 fs; the error is silent
    // in the energy, because a consistent integrator conserves energy in ANY time unit.
    const double dt = m_dT * CurcumaUnit::Constants::FS_TO_MD_TIME;
    const double dt2 = dt * dt;

    double ekin = 0;
    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_geometry.data()[3 * i + 0] = m_eigen_geometry.data()[3 * i + 0] + dt * m_eigen_velocities.data()[3 * i + 0] - 0.5 * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0] * dt2;
        m_eigen_geometry.data()[3 * i + 1] = m_eigen_geometry.data()[3 * i + 1] + dt * m_eigen_velocities.data()[3 * i + 1] - 0.5 * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1] * dt2;
        m_eigen_geometry.data()[3 * i + 2] = m_eigen_geometry.data()[3 * i + 2] + dt * m_eigen_velocities.data()[3 * i + 2] - 0.5 * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2] * dt2;

        m_eigen_velocities.data()[3 * i + 0] = m_eigen_velocities.data()[3 * i + 0] - 0.5 * dt * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0];
        m_eigen_velocities.data()[3 * i + 1] = m_eigen_velocities.data()[3 * i + 1] - 0.5 * dt * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1];
        m_eigen_velocities.data()[3 * i + 2] = m_eigen_velocities.data()[3 * i + 2] - 0.5 * dt * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2];
        ekin += m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }

    // CRITICAL FIX (Feb 2026): Check velocities AFTER integration
    // Catch NaN/Inf that may result from extreme gradient values
    for (int i = 0; i < 3 * m_natoms; ++i) {
        if (!std::isfinite(m_eigen_velocities.data()[i])) {
            CurcumaLogger::error("NaN/Inf velocity at coordinate " + std::to_string(i) +
                               " (atom " + std::to_string(i/3) + ") after integration");
            m_unstable = true;
            return;
        }
    }
    ekin *= 0.5;
    m_T = 2.0 * ekin / (kb_Eh * m_dof);
    m_Ekin = ekin;
    phaseLap(m_phase.kick1);
    // Thermostat NOT applied here — half-step velocities not representative.
    // Apply thermostat only after full velocity update (second half-step).
    m_Epot = Energy();
    if (m_rmsd_mtd) {
        if (m_step % m_mtd_steps == 0) {
            ApplyHeldBias();
        }
    }
#ifdef USE_Plumed
    if (m_mtd) {
        plumed_cmd(m_plumedmain, "setStep", &m_step);

        plumed_cmd(m_plumedmain, "setPositions", &m_eigen_geometry.data()[0]);

        plumed_cmd(m_plumedmain, "setEnergy", &m_Epot);
        plumed_cmd(m_plumedmain, "setForces", &m_eigen_gradient.data()[0]);
        plumed_cmd(m_plumedmain, "setVirial", &m_virial[0]);

        plumed_cmd(m_plumedmain, "setMasses", &m_eigen_masses.data()[0]);
        if (m_eval_mtd) {
            performPlumedCalc();
        } else {
            if (std::abs(m_T0 - m_aver_Temp) < m_mtd_dT && m_step > 10) {
                m_eval_mtd = true;
                if (m_verbosity >= 1)
                    CurcumaLogger::raw("Starting with MetaDynamics ...");
            }
        }
    }
#endif
    WallPotential();
    ApplyExtraPotential(); // Claude Generated 2026: e.g. NEB-MD z wall; part of trueGradient()
    ApplyExternalPotentials();
    m_gyration_potential = ApplyGyrationBias();
    m_rg_flood_potential = ApplyRgFlood();
    m_restraint_potential = ApplyDistanceRestraints();
    phaseLap(m_phase.bias);
    // Claude Generated 2026: re-apply the external force so the second velocity half-kick
    // sees it too (time-symmetric for a constant external force; see step()).
    // Claude Generated 2026: remember the PURE gradient at the new position (potential +
    // walls, no external force) for trueGradient(). gradient() alone is contaminated by
    // the external force applied in this very step, which NEB-MD's mean-force estimators
    // and its nudged-force projection must not see.
    m_gradient_true = m_eigen_gradient;
    m_gradient_true_valid = true;
    if (m_external_forces_pending)
        m_eigen_gradient += m_external_forces;
    zeroHeldGradient(); // Claude Generated (Dec 2026): held atoms feel no force (inverse mass 0 as well)
    ekin = 0.0;

    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_velocities.data()[3 * i + 0] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0];
        m_eigen_velocities.data()[3 * i + 1] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1];
        m_eigen_velocities.data()[3 * i + 2] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2];

        ekin += m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    ekin *= 0.5;
    double T = 2.0 * ekin / (kb_Eh * m_dof);
    m_unstable = T > 10000 * m_T || std::isnan(T);
    m_T = T;
    m_Ekin = ekin;
    m_ekin_pre_thermostat = ekin;  // Claude Generated (Sep 2026): step-rejection reference
    phaseLap(m_phase.kick2);
    ApplyThermostat();
    EKin();
    phaseLap(m_phase.thermo);

    // Claude Generated (Oct 2025): Apply PBC wrapping after integration step
    applyPeriodicBoundaryConditions();
    phaseLap(m_phase.wrap);
    wrapIntoContainer();
    phaseLap(m_phase.container);
}

void SimpleMD::Rattle()
{
    /* this part was adopted from
     * Numerische Simulation in der Moleküldynamik
     * by
     * Griebel, Knapek, Zumbusch, Caglar
     * 2003, Springer-Verlag
     * and from
     * Molecular Simulation of Fluids
     * by Richard J. Sadus
     * some suff was just ignored or corrected
     * like dT^3 -> dT^2 and
     * updated velocities of the second atom (minus instead of plus)
     * and adjusted to some needs
     */
    TriggerWriteRestart();

    auto* coord = new double[3 * m_natoms];
    // Claude Generated (Sep 2026): see Verlet(). -md.time_step is in real femtoseconds; the
    // integrator's own time unit is sqrt(amu*A^2/Eh) = 1.9516144 fs. The RATTLE velocity
    // correction divides by the SAME converted step, so constraint forces stay consistent
    // with the position update they correct.
    const double dt = m_dT * CurcumaUnit::Constants::FS_TO_MD_TIME;
    const double dt2 = dt * dt;
    double m_dT_inverse = 1 / dt;
    std::set<int> constrained_atoms;
    bool move = false;
    double max_mu = 10;
    double max_err_12 = 0, max_err_13 = 0;
    for (int i = 0; i < m_natoms; ++i) {
        coord[3 * i + 0] = m_eigen_geometry.data()[3 * i + 0] + dt * m_eigen_velocities.data()[3 * i + 0] - 0.5 * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0] * dt2;
        coord[3 * i + 1] = m_eigen_geometry.data()[3 * i + 1] + dt * m_eigen_velocities.data()[3 * i + 1] - 0.5 * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1] * dt2;
        coord[3 * i + 2] = m_eigen_geometry.data()[3 * i + 2] + dt * m_eigen_velocities.data()[3 * i + 2] - 0.5 * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2] * dt2;

        m_eigen_velocities.data()[3 * i + 0] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0];
        m_eigen_velocities.data()[3 * i + 1] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1];
        m_eigen_velocities.data()[3 * i + 2] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2];
    }

    double iter = 0;
    double max_violation_12 = 0, max_violation_13 = 0;
    while (iter < m_rattle_maxiter) {
        iter++;
        int active = 0;
        max_violation_12 = 0;
        max_violation_13 = 0;

        for (auto bond : m_bond_constrained) {
            int i = bond.first.first, j = bond.first.second;
            double distance = bond.second;
            double distance_current = ((coord[3 * i + 0] - coord[3 * j + 0]) * (coord[3 * i + 0] - coord[3 * j + 0])
                + (coord[3 * i + 1] - coord[3 * j + 1]) * (coord[3 * i + 1] - coord[3 * j + 1])
                + (coord[3 * i + 2] - coord[3 * j + 2]) * (coord[3 * i + 2] - coord[3 * j + 2]));
            double violation_12 = std::abs(distance - distance_current);
            if (violation_12 > max_violation_12) max_violation_12 = violation_12;
            if (violation_12 > m_rattle_tol_12) {
                if (violation_12 > max_err_12) max_err_12 = violation_12;
                move = true;
                double r = distance - distance_current;
                double dx = m_eigen_geometry.data()[3 * i + 0] - m_eigen_geometry.data()[3 * j + 0];
                double dy = m_eigen_geometry.data()[3 * i + 1] - m_eigen_geometry.data()[3 * j + 1];
                double dz = m_eigen_geometry.data()[3 * i + 2] - m_eigen_geometry.data()[3 * j + 2];

                double scalarproduct = (dx) * (coord[3 * i + 0] - coord[3 * j + 0])
                    + (dy) * (coord[3 * i + 1] - coord[3 * j + 1])
                    + (dz) * (coord[3 * i + 2] - coord[3 * j + 2]);

                constrained_atoms.insert(i);
                constrained_atoms.insert(j);
                active++;

                if (std::abs(scalarproduct) < m_rattle_min) {
                    if (scalarproduct < 0)
                        scalarproduct = -1 * m_rattle_min;
                    else
                        scalarproduct = m_rattle_min;
                }

                double lambda = r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * scalarproduct);
                if ((std::isinf(lambda) || std::isnan(lambda)) && m_verbosity >= 1) {
                    std::cout << "RATTLE 1-2: " << i << " " << j << " lambda=" << lambda
                              << " r=" << r << " sp=" << scalarproduct << " dc=" << distance_current << std::endl;
                }

                while (std::abs(lambda) > max_mu)
                    lambda /= 2;

                coord[3 * i + 0] += dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];
                coord[3 * i + 1] += dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];
                coord[3 * i + 2] += dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];

                coord[3 * j + 0] -= dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];
                coord[3 * j + 1] -= dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];
                coord[3 * j + 2] -= dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];

                m_eigen_velocities.data()[3 * i + 0] += dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;
                m_eigen_velocities.data()[3 * i + 1] += dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;
                m_eigen_velocities.data()[3 * i + 2] += dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;

                m_eigen_velocities.data()[3 * j + 0] -= dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
                m_eigen_velocities.data()[3 * j + 1] -= dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
                m_eigen_velocities.data()[3 * j + 2] -= dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
            }
        }

        for (auto bond : m_bond_13_constrained) {
            int i = bond.first.first, j = bond.first.second;
            double distance = bond.second;
            double distance_current = ((coord[3 * i + 0] - coord[3 * j + 0]) * (coord[3 * i + 0] - coord[3 * j + 0])
                + (coord[3 * i + 1] - coord[3 * j + 1]) * (coord[3 * i + 1] - coord[3 * j + 1])
                + (coord[3 * i + 2] - coord[3 * j + 2]) * (coord[3 * i + 2] - coord[3 * j + 2]));
            double violation_13 = std::abs(distance - distance_current);
            if (violation_13 > max_violation_13) max_violation_13 = violation_13;
            if (violation_13 > m_rattle_tol_13) {
                if (violation_13 > max_err_13) max_err_13 = violation_13;
                move = true;
                double r = distance - distance_current;
                double dx = m_eigen_geometry.data()[3 * i + 0] - m_eigen_geometry.data()[3 * j + 0];
                double dy = m_eigen_geometry.data()[3 * i + 1] - m_eigen_geometry.data()[3 * j + 1];
                double dz = m_eigen_geometry.data()[3 * i + 2] - m_eigen_geometry.data()[3 * j + 2];

                double scalarproduct = (dx) * (coord[3 * i + 0] - coord[3 * j + 0])
                    + (dy) * (coord[3 * i + 1] - coord[3 * j + 1])
                    + (dz) * (coord[3 * i + 2] - coord[3 * j + 2]);

                constrained_atoms.insert(i);
                constrained_atoms.insert(j);
                active++;

                if (std::abs(scalarproduct) < m_rattle_min) {
                    if (scalarproduct < 0)
                        scalarproduct = -1 * m_rattle_min;
                    else
                        scalarproduct = m_rattle_min;
                }

                double lambda = r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * scalarproduct);
                if ((std::isinf(lambda) || std::isnan(lambda)) && m_verbosity >= 1) {
                    std::cout << "RATTLE 1-3: " << i << " " << j << " lambda=" << lambda
                              << " r=" << r << " sp=" << scalarproduct << " dc=" << distance_current << std::endl;
                }

                while (std::abs(lambda) > max_mu)
                    lambda /= 2;

                coord[3 * i + 0] += dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];
                coord[3 * i + 1] += dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];
                coord[3 * i + 2] += dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i];

                coord[3 * j + 0] -= dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];
                coord[3 * j + 1] -= dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];
                coord[3 * j + 2] -= dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j];

                m_eigen_velocities.data()[3 * i + 0] += dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;
                m_eigen_velocities.data()[3 * i + 1] += dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;
                m_eigen_velocities.data()[3 * i + 2] += dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * i] * m_dT_inverse;

                m_eigen_velocities.data()[3 * j + 0] -= dx * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
                m_eigen_velocities.data()[3 * j + 1] -= dy * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
                m_eigen_velocities.data()[3 * j + 2] -= dz * lambda * 0.5 * m_eigen_inv_masses.data()[3 * j] * m_dT_inverse;
            }
        }
        if (active == 0)
            break;
    }

    if (iter >= m_rattle_maxiter) {
        CurcumaLogger::info("RATTLE 1st step: max iterations reached");
        m_rattle_max_err_count++;
    }
    m_rattle_iters_step1 = static_cast<int>(iter);
    m_rattle_constrained_atoms = static_cast<int>(constrained_atoms.size());

    // Optional constraint on a general scalar function of the geometry (Claude Generated
    // 2026). Classical SHAKE: the constraint force acts along grad(sigma) evaluated at the
    // START of the step, R(t) (= m_eigen_geometry, not yet overwritten), so the position
    // correction is dr = -mu * M^-1 * grad(sigma)(R(t)); only the multiplier mu is iterated
    // (Newton on sigma(R) = target, slope grad(sigma)(R_k) . M^-1 grad(sigma)(R(t))).
    // The same force is carried into the half-step velocity as dv = dr/dt - this term is
    // REQUIRED: it is the component of the constraint impulse that the later RATTLE
    // projection (along grad(sigma) at R(t+dt)) does not remove.
    // Oct 2026 fix: the direction used to be re-evaluated at each SHAKE iterate R_k (a mass-
    // weighted projection onto the constraint surface). That is not the symplectic RATTLE
    // map and gave an NVE drift ~dt^2 that grew with the curvature of the constraint
    // (ethane/GFN-FF, 2000 steps, dt 0.5 fs, 3 starts: C-H distance -4e-4..-6e-4 Eh,
    // C-C +9e-5..+3e-4 Eh; fixed direction: |drift| <= 2.6e-5 Eh, free run ~1e-5..7e-5).
    // It must happen HERE - before the kinetic energy is formed and before the thermostat
    // runs - otherwise the constraint silently heats the system.
    if (m_scalar_constraint) {
        Geometry R(m_natoms, 3);
        for (int a = 0; a < m_natoms; ++a)
            for (int c3 = 0; c3 < 3; ++c3)
                R(a, c3) = coord[3 * a + c3];
        Geometry grad(m_natoms, 3);
        Geometry grad_old(m_natoms, 3);
        m_scalar_constraint(m_eigen_geometry, grad_old); // constraint-force direction at R(t)
        const double inv_dT = 1.0 / dt; // dt = m_dT in the integrator time unit (FS_TO_MD_TIME), NOT fs
        int sit = 0;
        for (; sit < 100; ++sit) {
            const double sigma = m_scalar_constraint(R, grad);
            const double g = sigma - m_scalar_target;
            if (std::abs(g) < m_scalar_tol)
                break;
            double Z = 0.0;
            for (int a = 0; a < m_natoms; ++a)
                Z += grad.row(a).dot(grad_old.row(a)) * m_eigen_inv_masses.data()[3 * a];
            if (std::abs(Z) < 1e-30)
                break;
            const double mu = g / Z;
            for (int a = 0; a < m_natoms; ++a) {
                const double im = m_eigen_inv_masses.data()[3 * a];
                for (int c3 = 0; c3 < 3; ++c3) {
                    const double dr = -mu * im * grad_old(a, c3);
                    R(a, c3) += dr;
                    m_eigen_velocities.data()[3 * a + c3] += dr * inv_dT;
                }
            }
        }
        m_scalar_iters = sit;
        // Remove the half-step velocity component along grad(sigma)(R(t+dt)). Not part of
        // textbook RATTLE: with only the scalar constraint active it is redundant (the
        // projection after the second half-kick removes the same direction again; removing
        // it was measured to leave the drift unchanged to 6 digits, Oct 2026). Kept: removal
        // is not proven bit-identical, and with bond RATTLE also active it feeds into the
        // bond velocity stage (that combination is untested).
        m_scalar_constraint(R, grad);
        double Z = 0.0, vdot = 0.0;
        for (int a = 0; a < m_natoms; ++a) {
            Z += grad.row(a).squaredNorm() * m_eigen_inv_masses.data()[3 * a];
            for (int c3 = 0; c3 < 3; ++c3)
                vdot += m_eigen_velocities.data()[3 * a + c3] * grad(a, c3);
        }
        if (Z > 1e-30) {
            const double nu = vdot / Z;
            for (int a = 0; a < m_natoms; ++a)
                for (int c3 = 0; c3 < 3; ++c3)
                    m_eigen_velocities.data()[3 * a + c3] -= nu * m_eigen_inv_masses.data()[3 * a] * grad(a, c3);
        }
        for (int a = 0; a < m_natoms; ++a)
            for (int c3 = 0; c3 < 3; ++c3)
                coord[3 * a + c3] = R(a, c3);
    }

    double ekin = 0;

    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_geometry.data()[3 * i + 0] = coord[3 * i + 0];
        m_eigen_geometry.data()[3 * i + 1] = coord[3 * i + 1];
        m_eigen_geometry.data()[3 * i + 2] = coord[3 * i + 2];
        ekin += m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    ekin *= 0.5;
    m_T = 2.0 * ekin / (kb_Eh * m_dof);
    m_Ekin = ekin;
    // Thermostat NOT applied here — half-step velocities include SHAKE corrections.
    // Apply thermostat only after full RATTLE step (velocity constraints + 2nd half-step).
    m_Epot = Energy();

    if (m_rmsd_mtd) {
        if (m_step % m_mtd_steps == 0) {
            ApplyHeldBias();
        }
    }
#ifdef USE_Plumed
    if (m_mtd) {
        plumed_cmd(m_plumedmain, "setStep", &m_step);

        plumed_cmd(m_plumedmain, "setPositions", &m_eigen_geometry.data()[0]);

        plumed_cmd(m_plumedmain, "setEnergy", &m_Epot);
        plumed_cmd(m_plumedmain, "setForces", &m_eigen_gradient.data()[0]);
        plumed_cmd(m_plumedmain, "setVirial", &m_virial[0]);

        plumed_cmd(m_plumedmain, "setMasses", &m_eigen_masses.data()[0]);
        if (m_eval_mtd) {
            performPlumedCalc();
        } else {
            if (std::abs(m_T0 - m_aver_Temp) < m_mtd_dT && m_step > 10) {
                m_eval_mtd = true;
                if (m_verbosity >= 1)
                    CurcumaLogger::raw("Starting with MetaDynamics ...");
            }
        }
    }
#endif
    WallPotential();
    ApplyExtraPotential(); // Claude Generated 2026: e.g. NEB-MD z wall; part of trueGradient()
    ApplyExternalPotentials();
    m_gyration_potential = ApplyGyrationBias();
    m_rg_flood_potential = ApplyRgFlood();
    m_restraint_potential = ApplyDistanceRestraints();
    // Claude Generated 2026: re-apply the external force so the second velocity half-kick
    // sees it too (time-symmetric for a constant external force; see step()).
    // Claude Generated 2026: remember the PURE gradient at the new position (potential +
    // walls, no external force) for trueGradient(). gradient() alone is contaminated by
    // the external force applied in this very step, which NEB-MD's mean-force estimators
    // and its nudged-force projection must not see.
    m_gradient_true = m_eigen_gradient;
    m_gradient_true_valid = true;
    if (m_external_forces_pending)
        m_eigen_gradient += m_external_forces;
    zeroHeldGradient(); // Claude Generated (Dec 2026): held atoms feel no force (inverse mass 0 as well)

    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_velocities.data()[3 * i + 0] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 0] * m_eigen_inv_masses.data()[3 * i + 0];
        m_eigen_velocities.data()[3 * i + 1] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 1] * m_eigen_inv_masses.data()[3 * i + 1];
        m_eigen_velocities.data()[3 * i + 2] -= 0.5 * dt * m_eigen_gradient.data()[3 * i + 2] * m_eigen_inv_masses.data()[3 * i + 2];

    }
    m_virial_correction = 0;
    iter = 0;
    ekin = 0.0;

    while (iter < m_rattle_maxiter) {
        iter++;
        int active = 0;
        for (auto bond : m_bond_constrained) {
            int i = bond.first.first, j = bond.first.second;
            if (constrained_atoms.count(i) && constrained_atoms.count(j)) {
                double distance_current = ((coord[3 * i + 0] - coord[3 * j + 0]) * (coord[3 * i + 0] - coord[3 * j + 0])
                    + (coord[3 * i + 1] - coord[3 * j + 1]) * (coord[3 * i + 1] - coord[3 * j + 1])
                    + (coord[3 * i + 2] - coord[3 * j + 2]) * (coord[3 * i + 2] - coord[3 * j + 2]));

                double distance = bond.second;

                double dx = coord[3 * i + 0] - coord[3 * j + 0];
                double dy = coord[3 * i + 1] - coord[3 * j + 1];
                double dz = coord[3 * i + 2] - coord[3 * j + 2];
                double dvx = m_eigen_velocities.data()[3 * i + 0] - m_eigen_velocities.data()[3 * j + 0];
                double dvy = m_eigen_velocities.data()[3 * i + 1] - m_eigen_velocities.data()[3 * j + 1];
                double dvz = m_eigen_velocities.data()[3 * i + 2] - m_eigen_velocities.data()[3 * j + 2];

                double r = (dx) * (dvx) + (dy) * (dvy) + (dz) * (dvz);

                double mu = -1 * r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * distance_current);
                while (std::abs(mu) > max_mu)
                    mu /= 2;
                if (std::abs(mu) > m_rattle_tol_12) {
                    active = 1;
                    m_virial_correction += mu * distance_current;
                    m_eigen_velocities.data()[3 * i + 0] += dx * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 1] += dy * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 2] += dz * mu * m_eigen_inv_masses.data()[3 * i];

                    m_eigen_velocities.data()[3 * j + 0] -= dx * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 1] -= dy * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 2] -= dz * mu * m_eigen_inv_masses.data()[3 * j];
                }
            }
        }

        for (auto bond : m_bond_13_constrained) {
            int i = bond.first.first, j = bond.first.second;
            if (constrained_atoms.count(i) && constrained_atoms.count(j)) {
                double distance_current = ((coord[3 * i + 0] - coord[3 * j + 0]) * (coord[3 * i + 0] - coord[3 * j + 0])
                    + (coord[3 * i + 1] - coord[3 * j + 1]) * (coord[3 * i + 1] - coord[3 * j + 1])
                    + (coord[3 * i + 2] - coord[3 * j + 2]) * (coord[3 * i + 2] - coord[3 * j + 2]));

                double distance = bond.second;

                double dx = coord[3 * i + 0] - coord[3 * j + 0];
                double dy = coord[3 * i + 1] - coord[3 * j + 1];
                double dz = coord[3 * i + 2] - coord[3 * j + 2];
                double dvx = m_eigen_velocities.data()[3 * i + 0] - m_eigen_velocities.data()[3 * j + 0];
                double dvy = m_eigen_velocities.data()[3 * i + 1] - m_eigen_velocities.data()[3 * j + 1];
                double dvz = m_eigen_velocities.data()[3 * i + 2] - m_eigen_velocities.data()[3 * j + 2];

                double r = (dx) * (dvx) + (dy) * (dvy) + (dz) * (dvz);

                double mu = -1 * r / ((m_eigen_inv_masses.data()[3 * i] + m_eigen_inv_masses.data()[3 * j]) * distance_current);
                while (std::abs(mu) > max_mu)
                    mu /= 2;
                if (std::abs(mu) > m_rattle_tol_13) {
                    active = 1;
                    m_virial_correction += mu * distance_current;
                    m_eigen_velocities.data()[3 * i + 0] += dx * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 1] += dy * mu * m_eigen_inv_masses.data()[3 * i];
                    m_eigen_velocities.data()[3 * i + 2] += dz * mu * m_eigen_inv_masses.data()[3 * i];

                    m_eigen_velocities.data()[3 * j + 0] -= dx * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 1] -= dy * mu * m_eigen_inv_masses.data()[3 * j];
                    m_eigen_velocities.data()[3 * j + 2] -= dz * mu * m_eigen_inv_masses.data()[3 * j];
                }
            }
        }
        if (active == 0)
            break;
    }

    if (iter >= m_rattle_maxiter) {
        CurcumaLogger::info("RATTLE 2nd step: max iterations reached (" + std::to_string(static_cast<int>(iter)) + ")");
        m_rattle_max_err_count++;
    }
    // Second stage for the scalar constraint (Claude Generated 2026). The velocity
    // projection MUST be repeated here, after the second half-kick: the kick reintroduces
    // a component along grad(sigma), and leaving it there means the constraint does work
    // on the system. That is the difference between SHAKE and RATTLE, and omitting it was
    // measured to heat three of four constrained windows to death over 50000 steps while a
    // 4000-step test still looked perfectly healthy.
    if (m_scalar_constraint) {
        Geometry grad(m_natoms, 3);
        m_scalar_constraint(m_eigen_geometry, grad);
        double Z = 0.0, vdot = 0.0;
        for (int a = 0; a < m_natoms; ++a) {
            Z += grad.row(a).squaredNorm() * m_eigen_inv_masses.data()[3 * a];
            for (int c3 = 0; c3 < 3; ++c3)
                vdot += m_eigen_velocities.data()[3 * a + c3] * grad(a, c3);
        }
        if (Z > 1e-30) {
            const double nu = vdot / Z;
            for (int a = 0; a < m_natoms; ++a)
                for (int c3 = 0; c3 < 3; ++c3)
                    m_eigen_velocities.data()[3 * a + c3]
                        -= nu * m_eigen_inv_masses.data()[3 * a] * grad(a, c3);
        }
    }

    m_rattle_iters_step2 = static_cast<int>(iter);

    // Accumulate worst errors for periodic summary
    if (max_err_12 > m_rattle_max_err_12) m_rattle_max_err_12 = max_err_12;
    if (max_err_13 > m_rattle_max_err_13) m_rattle_max_err_13 = max_err_13;

    // Claude Generated (Jul 2026): the unconditional per-fragment RemoveRotations() that used to sit
    // here is gone. It zeroed EVERY fragment's linear and angular momentum on EVERY constrained step,
    // which silently disabled all inter-fragment motion: an RMSD-MTD bias (or any collective force)
    // accelerates two fragments apart, and the removal threw that momentum away again in the same
    // step. Measured A/B on the acetic-acid dimer (3 ps, gfnff, rmsd_mtd, T=500 K, seed 42, rattle 2):
    // with the call the fragment-COM distance spanned 0.43 A and 44 hills were deposited, without it
    // 2.17 A and 127 hills -- i.e. "the bias does not grip" under RATTLE. Pinned by
    // test_cases/cli/simplemd/15_rattle_mtd_fragments.
    // It also removed 6*nfrag DOF while the DOF bookkeeping in InitConstrainedBonds only accounts for
    // the configured remove_com_mode, so the reported temperature was too low (thermostat overheats).
    // COM/rotation removal is the main loop's job (m_rm_COM_step + remove_com_mode, applied before the
    // integrator for Verlet AND Rattle), so this path now behaves like the unconstrained one.
    (void)move;

    delete[] coord;
    for (int i = 0; i < m_natoms; ++i) {
        ekin += m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    ekin *= 0.5;
    double T = 2.0 * ekin / (kb_Eh * m_dof);
    m_unstable = T > 10000 * m_T || std::isnan(T);
    m_T = T;
    m_Ekin = ekin;
    m_ekin_pre_thermostat = ekin;  // Claude Generated (Sep 2026): step-rejection reference
    phaseLap(m_phase.kick2);
    ApplyThermostat();
    EKin();
    phaseLap(m_phase.thermo);

    // Claude Generated (Oct 2025): Apply PBC wrapping after integration step
    applyPeriodicBoundaryConditions();
    phaseLap(m_phase.wrap);
    wrapIntoContainer();
    phaseLap(m_phase.container);
}

// Claude Generated (Jul 2026): Milestone 2 held-force wrapper, called every step. The expensive bias
// evaluation (EvaluateBias -- the Kabsch fleet) runs only on a deposit_stride step or when the gap
// guard fires; between evaluations the bias force is held and smoothstep-interpolated from the previous
// target to the current one, so it acts every step without recomputing every step. Legacy: evaluate +
// apply every call (w=1, bit-identical to the pre-M2 direct path). See docs/RMSD_MTD_TEXTBOOK.md 5.1.
void SimpleMD::ApplyHeldBias()
{
    if (m_rmsd_mtd_scheme == "legacy") {
        // Legacy: evaluate + apply directly every call. EvaluateBias adds the bias force straight into
        // m_eigen_gradient (same FP order as the pre-M2 path), so this branch is bit-identical.
        // Claude Generated (Sep 2026): inside a subdivided (rejected) step the bias force is still
        // needed, but the step is being repeated - depositing once per substep would put N hills
        // where the trajectory advanced once. m_in_adaptive_substep is false unless adaptive_step
        // is on AND a step is currently being redone, so nothing changes without that flag.
        EvaluateBias(!m_in_adaptive_substep);
        return;
    }

    // Strided: run the expensive fleet (EvaluateBias) only on a deposit_stride step or when the gap
    // guard fires; hold + smoothstep-interpolate the bias force in between so it acts every step.
    if (m_bias_force_target.rows() != m_natoms)
        m_bias_force_target = Geometry::Zero(m_natoms, 3);
    if (m_bias_force_old.rows() != m_natoms)
        m_bias_force_old = Geometry::Zero(m_natoms, 3);

    bool stride_elapsed = m_last_deposit_eval_step < 0
        || (m_step - m_last_deposit_eval_step) >= m_deposit_stride_steps;
    bool gap = m_gap_guard && gapGuardTriggered();
    if (stride_elapsed || gap) {
        m_bias_force_old = m_bias_force_target; // glide from the previous target to the new one
        EvaluateBias(!m_in_adaptive_substep);   // do_deposit = true on an eval step (see legacy branch)
        m_bias_ramp_start_step = m_step;
        m_last_deposit_eval_step = m_step;
    }

    double denom = std::max(1.0, m_transition_fraction * static_cast<double>(m_deposit_stride_steps));
    double lambda = (m_bias_ramp_start_step < 0) ? 1.0
        : static_cast<double>(m_step - m_bias_ramp_start_step) / denom;
    double w = RMSDMTD::smoothstep(lambda);
    for (int k = 0; k < 3 * m_natoms; ++k)
        m_eigen_gradient.data()[k] += m_bias_force_old.data()[k]
            + w * (m_bias_force_target.data()[k] - m_bias_force_old.data()[k]);
}

// Claude Generated (Jul 2026): Milestone 2 gap guard. True when the walker has moved more than r_dep
// (best-fit RMSD over the RMSD subset) from the geometry at the last force evaluation -- one Kabsch per
// step, O(1) vs the O(N_hills) fleet. Bounds held-force staleness and closes coverage gaps when the
// walker moves fast, without shortening deposit_stride.
bool SimpleMD::gapGuardTriggered()
{
    const int nsub = static_cast<int>(m_rmsd_indicies.size());
    if (nsub == 0 || m_last_eval_subset.rows() != nsub)
        return false;
    Geometry walker(nsub, 3);
    for (int i = 0; i < nsub; ++i) {
        walker(i, 0) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 0];
        walker(i, 1) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 1];
        walker(i, 2) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 2];
    }
    if (m_gap_ref.AtomCount() != nsub)
        m_gap_ref = m_rmsd_mtd_molecule;
    if (m_gap_tgt.AtomCount() != nsub)
        m_gap_tgt = m_rmsd_mtd_molecule;
    m_gap_ref.setGeometry(walker);
    m_gap_tgt.setGeometry(m_last_eval_subset);
    m_gap_driver.setReference(m_gap_ref);
    m_gap_driver.setTarget(m_gap_tgt);
    return m_gap_driver.BestFitRMSD() > m_r_dep;
}

void SimpleMD::EvaluateBias(bool do_deposit)
{
    std::chrono::time_point<std::chrono::system_clock> m_start, m_end;
    m_start = std::chrono::system_clock::now();
    m_colvar_incr = 0;

    // Claude Generated 2026: snapshot the gradient so the bias contribution added below can be
    // isolated and (optionally) projected perpendicular to a given direction. Used by NEB-MD
    // to keep the metadynamics from pushing an image along the reaction path. Costs one
    // (natoms,3) copy per MTD call and only when a projection is set.
    const bool project_bias = (m_mtd_projection.rows() == m_natoms && m_mtd_projection.cols() == 3);
    Geometry gradient_before_bias;
    if (project_bias)
        gradient_before_bias = m_eigen_gradient;

    // RMSD-subset geometry for bias evaluation
    Geometry current_geometry = m_rmsd_mtd_molecule.getGeometry();
    for (int i = 0; i < m_rmsd_indicies.size(); ++i) {
        current_geometry(i, 0) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 0];
        current_geometry(i, 1) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 1];
        current_geometry(i, 2) = m_eigen_geometry.data()[3 * m_rmsd_indicies[i] + 2];
    }

    // Full molecule geometry for storage and XYZ output (all atoms)
    Geometry full_geometry(m_natoms, 3);
    for (int i = 0; i < m_natoms; ++i) {
        full_geometry(i, 0) = m_eigen_geometry.data()[3 * i + 0];
        full_geometry(i, 1) = m_eigen_geometry.data()[3 * i + 1];
        full_geometry(i, 2) = m_eigen_geometry.data()[3 * i + 2];
    }

    double current_bias = 0;    // exploration bias: drives force + deposition
    double current_bias_unit = 0; // Claude Generated (Aug 2026): k-free sum (counter*Gaussian) --
                                  // deposit criterion for k=0 harvest-only mode, where current_bias
                                  // is identically zero and the k-scaled criterion would never fire
    double current_bias_wt = 0; // optional well-tempered energy (opt-in, COLVAR output only)
    double rmsd_reference = 0;

    // Claude Generated (Jul 2026): strided routes the bias force through m_bias_force_target, which
    // ApplyHeldBias applies every step (held + smoothstep-interpolated). Legacy adds it straight into
    // m_eigen_gradient (same FP accumulation order -> bit-identical to the pre-M2 path). counter growth
    // + deposition run only when do_deposit (the deposit_stride / gap-guard cadence).
    const bool strided = (m_rmsd_mtd_scheme != "legacy");
    double* bias_accum;
    if (strided) {
        m_bias_force_target = Geometry::Zero(m_natoms, 3);
        m_last_eval_subset = current_geometry; // gap guard: geometry at this force evaluation
        bias_accum = m_bias_force_target.data();
    } else {
        bias_accum = m_eigen_gradient.data();
    }

    // Claude Generated (Apr 2026): Shared bias pool path for parallel ConfSearch
    // When a shared pool is set, read bias structures from the pool and evaluate locally.
    // Deposit new structures back to the shared pool when the deposition criterion is met.
    if (m_shared_pool) {
        int global_count = m_shared_pool->biasStructureCount();

        if (global_count == 0) {
            // First structure: deposit initial reference with full geometry
            BiasStructure initial;
            initial.geometry = full_geometry;
            initial.time = m_currentStep;
            initial.rmsd_reference = 0;
            initial.counter = 1;
            initial.energy = m_Epot; // see the deposit path below
            initial.index = 0;
            initial.temperature = m_T0;
            int deposited = m_shared_pool->depositBiasStructure(initial);
            m_mtd_deposits.push_back({deposited, double(m_step), m_step * m_dT, m_Epot, 0.0, 'I', 0, false});
            m_bias_structure_count++;
            CurcumaLogger::result_fmt("RMSD-MTD: Initial bias structure {} deposited (pool total: {})",
                deposited, m_shared_pool->biasStructureCount());
            // Write full molecule to per-thread .mtd.xyz for reference
            Molecule out_mol(m_molecule);
            out_mol.setGeometry(full_geometry);
            out_mol.setName(std::to_string(m_currentStep));
            // Claude Generated (Jul 2026): route through outputPath() like every other .mtd.xyz
            // writer (BMT rule) -- the shared-pool path was the only one dropping it into the CWD.
            out_mol.writeXYZFile(outputPath(Basename() + ".mtd.xyz"));
            if (m_nocolvarfile == false) {
                std::ofstream colvarfile;
                colvarfile.open(outputPath("COLVAR"));
                colvarfile.close();
            }
            m_end = std::chrono::system_clock::now();
            m_mtd_time += std::chrono::duration_cast<std::chrono::milliseconds>(m_end - m_start).count();
            return;
        }

        // Snapshot all current bias structures from the shared pool
        auto bias_snapshot = m_shared_pool->snapshot();

        // Reference for the RMSD driver must be the CURRENT walker geometry, set once
        // per step. Without this the driver keeps the initial geometry from Initialise()
        // (setReference copies), so RMSD would be measured against the start structure
        // (structure 0 -> rmsd~0 -> current_bias huge -> deposition never triggers and
        // the bias force is bogus). This mirrors the local BiasThread path (setReference
        // of the moving geometry each step). Claude Generated (Jun 2026).
        m_rmsd_mtd_molecule.setGeometry(current_geometry);
        m_shared_pool_driver.setReference(m_rmsd_mtd_molecule);

        // Visited references to bump after the loop (the WT weight needs the full V).
        std::vector<int> visited;
        std::vector<std::pair<int, double>> soft_visits; // strided: (index, summed Gaussian weight)

        // Symmetry/atom-permutation set discovered by ConfScan (full-atom reorder rules), set
        // on the shared pool between cycles. Empty -> identity only -> bit-identical to before.
        // We SUM a Gaussian over every symmetry image (NOT a hard min over images): the bias and
        // its force stay C-infinity smooth as the walker crosses a symmetry seam (a hard min would
        // make the force discontinuous there and break the MD integration). For well-separated
        // images only the nearest contributes appreciably, so it behaves like the min but smoothly.
        // Only applied when the RMSD subset is the full molecule (the reorder rules are full-atom).
        // Claude Generated (Jun 2026).
        std::vector<std::vector<int>> perms;
        if (static_cast<int>(m_rmsd_indicies.size()) == m_natoms)
            perms = m_shared_pool->permutations();

        // Claude Generated (Jun 2026): flexibility/RMSF weights (Phase C "weighted"). Empty ->
        // uniform -> standard best-fit RMSD (bit-identical). Only when the RMSD subset is the full
        // molecule (the weights are full-atom). Set once here; persists for every image below.
        bool weights_active = false;
        if (static_cast<int>(m_rmsd_indicies.size()) == m_natoms) {
            std::vector<double> w = m_shared_pool->weights();
            if (static_cast<int>(w.size()) == m_natoms) {
                m_shared_pool_driver.setRMSDWeights(w);
                weights_active = true;
            } else
                m_shared_pool_driver.clearRMSDWeights();
        }

        // Claude Generated (Jul 2026): Gaussian-cutoff screen setup. Disabled when RMSF weights are
        // active (the unweighted principal-radii bound is not valid for weighted RMSD).
        const int Nsub = static_cast<int>(m_rmsd_indicies.size());
        const bool screen_enabled = m_rmsd_mtd_screen && !weights_active && Nsub > 0;
        const int n_images = 1 + static_cast<int>(perms.size());
        // A hill whose summed Gaussian falls below eps_step is provably neither "visited" nor a
        // meaningful force contributor. Tying eps_step <= global_count/econv keeps the visited /
        // deposition gate (expr_sum*econv > global_count) exact.
        const double eps_step = std::min(m_rmsd_mtd_cutoff_tol,
            static_cast<double>(global_count) / m_rmsd_econv);
        Eigen::Vector3d sigma_walker = Eigen::Vector3d::Zero();
        if (screen_enabled) {
            Geometry walker_centered = MTDCenterSubset(current_geometry);
            sigma_walker = MTDPrincipalRadii(walker_centered);
            // The fast Kabsch path (BestFitRMSDCentered) needs the driver reference pre-centered.
            m_rmsd_mtd_molecule.setGeometry(walker_centered);
            m_shared_pool_driver.setReference(m_rmsd_mtd_molecule);
            m_rmsd_mtd_molecule.setGeometry(current_geometry); // restore for COLVAR / bookkeeping
        }
        // Lazily fill+cache a hill's descriptor (centered subset + principal radii), keyed by its
        // stable index. One-time O(Nsub) per hill; reused every step until Initialise() clears it.
        auto ensureHillDescriptor = [&](const BiasStructure& b) {
            if (static_cast<int>(m_hill_desc_ok.size()) <= b.index) {
                m_hill_desc_ok.resize(b.index + 1, 0);
                m_hill_sigma.resize(b.index + 1);
                m_hill_centered.resize(b.index + 1);
            }
            if (!m_hill_desc_ok[b.index]) {
                Geometry subset(Nsub, 3);
                for (int i = 0; i < Nsub; ++i) {
                    subset(i, 0) = b.geometry(m_rmsd_indicies[i], 0);
                    subset(i, 1) = b.geometry(m_rmsd_indicies[i], 1);
                    subset(i, 2) = b.geometry(m_rmsd_indicies[i], 2);
                }
                Geometry centered = MTDCenterSubset(subset);
                m_hill_centered[b.index] = centered;
                m_hill_sigma[b.index] = MTDPrincipalRadii(centered);
                m_hill_desc_ok[b.index] = 1;
            }
        };

        // Evaluate the bias from the snapshot — hill height W_i = k * counter_i,
        // V(x) = Sum_i Sum_p W_i * exp(-alpha*RMSD_{i,p}^2) (p over identity + symmetry images),
        // force = exact negative gradient. Well-tempered (opt-in) only feeds current_bias_wt.
        m_bias_min_rmsd = std::numeric_limits<double>::infinity();
        for (const auto& bs : bias_snapshot) {
            // Effective hill counter: frozen if inherited at run start (only this run's deposits
            // grow), then capped by rmsd_mtd_max_height. Both default-off -> eff = bs.counter
            // (legacy W_i = k * counter_i). Claude Generated (Jun 2026).
            double eff_counter = bs.counter;
            if (m_freeze_inherited) {
                auto it = m_frozen_height.find(bs.index);
                if (it != m_frozen_height.end())
                    eff_counter = it->second;
            }
            if (m_rmsd_mtd_max_height > 0)
                eff_counter = std::min(eff_counter, static_cast<double>(m_rmsd_mtd_max_height));
            const double height = m_k_rmsd * eff_counter; // W_i = k * counter_i
            double expr_sum = 0.0;      // Sum over images: drives deposition/visited bookkeeping
            double rmsd_identity = 0.0; // identity-image RMSD for COLVAR / rmsd_reference

            // Evaluate one image (a reordered copy of the bias structure subset) and accumulate
            // its Gaussian into the bias + its analytic force into the walker gradient.
            auto eval_image = [&](const Geometry& subset, bool is_identity, bool centered) {
                m_shared_pool_target.setGeometry(subset);
                m_shared_pool_driver.setTarget(m_shared_pool_target);
                // centered=true: reference+target are pre-centered (screen fast path) -> skip the
                // two CenterMolecule passes; else the legacy self-centering BestFitRMSD.
                double rmsd = centered ? m_shared_pool_driver.BestFitRMSDCentered()
                                       : m_shared_pool_driver.BestFitRMSD();
                // Claude Generated (Jul 2026): distance to the CLOSEST visited structure. Free here
                // -- the bias evaluates exactly this RMSD for every hill anyway. Hills skipped by
                // the Gaussian screen are provably far, so they can never hold the minimum.
                if (rmsd < m_bias_min_rmsd)
                    m_bias_min_rmsd = rmsd;
                double expr = exp(-rmsd * rmsd * m_alpha_rmsd);
                current_bias += height * expr;
                current_bias_unit += eff_counter * expr;
                if (m_wtmtd)
                    current_bias_wt += m_k_rmsd * bs.factor * expr;
                double dEdR = -2.0 * m_alpha_rmsd * height * rmsd * expr;
                Geometry grad = m_shared_pool_driver.Gradient();
                for (int j = 0; j < m_rmsd_indicies.size(); ++j) {
                    bias_accum[3 * m_rmsd_indicies[j] +0] += dEdR * grad(j, 0);
                    bias_accum[3 * m_rmsd_indicies[j] +1] += dEdR * grad(j, 1);
                    bias_accum[3 * m_rmsd_indicies[j] +2] += dEdR * grad(j, 2);
                }
                expr_sum += expr;
                if (is_identity)
                    rmsd_identity = rmsd;
            };

            // Claude Generated (Jul 2026): Gaussian-cutoff screen. A rigorous, permutation-invariant
            // RMSD lower bound (principal-radii distance) bounds every image of this hill at once, so
            // when the largest possible summed Gaussian is below eps_step the whole hill is skipped
            // before any Kabsch. Structure 0 is never skipped -- it supplies the COLVAR reference RMSD.
            if (screen_enabled) {
                ensureHillDescriptor(bs);
                if (bs.index != 0) {
                    double L2 = (sigma_walker - m_hill_sigma[bs.index]).squaredNorm() / static_cast<double>(Nsub);
                    double Leff = std::sqrt(L2) - m_rmsd_mtd_screen_margin;
                    if (Leff < 0.0)
                        Leff = 0.0;
                    if (n_images * std::exp(-m_alpha_rmsd * Leff * Leff) < eps_step) {
                        m_bias_hills_screened++;
                        continue; // provably negligible -> skip identity + all symmetry images
                    }
                }
            }
            m_bias_hills_evaluated++; // hills whose Kabsch actually runs this step (screen on or off)

            // Identity image (bs.geometry is full-atom; project onto the RMSD subset).
            if (screen_enabled) {
                // Reuse the cached geometric-centered subset (already built for the descriptor).
                eval_image(m_hill_centered[bs.index], true, true);
            } else {
                Geometry bs_rmsd_subset = m_shared_pool_target.getGeometry();
                for (int i = 0; i < m_rmsd_indicies.size(); ++i) {
                    bs_rmsd_subset(i, 0) = bs.geometry(m_rmsd_indicies[i], 0);
                    bs_rmsd_subset(i, 1) = bs.geometry(m_rmsd_indicies[i], 1);
                    bs_rmsd_subset(i, 2) = bs.geometry(m_rmsd_indicies[i], 2);
                }
                eval_image(bs_rmsd_subset, true, false);
            }

            // Symmetry images: position j holds atom rule[j] (same convention as ConfScan's
            // Rules2RMSD). Reference (walker) stays in canonical order, so this measures the
            // RMSD to the relabelled bias structure.
            for (const auto& rule : perms) {
                if (static_cast<int>(rule.size()) != m_natoms)
                    continue;
                Geometry bs_perm(m_natoms, 3);
                bool ok = true;
                for (int j = 0; j < m_natoms; ++j) {
                    int src = rule[j];
                    if (src < 0 || src >= m_natoms) { ok = false; break; }
                    bs_perm(j, 0) = bs.geometry(src, 0);
                    bs_perm(j, 1) = bs.geometry(src, 1);
                    bs_perm(j, 2) = bs.geometry(src, 2);
                }
                if (ok) {
                    if (screen_enabled)
                        eval_image(MTDCenterSubset(bs_perm), false, true);
                    else
                        eval_image(bs_perm, false, false);
                }
            }

            if (strided)
                soft_visits.emplace_back(bs.index, expr_sum);
            else if (expr_sum * m_rmsd_econv > static_cast<double>(global_count))
                visited.push_back(bs.index);

            if (bs.index == 0)
                rmsd_reference = rmsd_identity;
        }

        // Phase 2: bump the visited references in the shared pool. counter++ always (drives
        // exploration); the well-tempered weight 'factor' grows only when opt-in (output-only).
        if (do_deposit) {
            std::vector<std::tuple<int, double, double>> visit_updates; // (index, counter_inc, wt_inc)
            double wt_inc = m_wtmtd ? exp(-current_bias / (kb_Eh * m_rmsd_DT)) : 0.0;
            if (strided) {
                visit_updates.reserve(soft_visits.size());
                for (const auto& [idx, e] : soft_visits) {
                    if (m_freeze_inherited && m_frozen_height.count(idx))
                        continue;
                    visit_updates.emplace_back(idx, e, wt_inc);
                }
            } else {
                visit_updates.reserve(visited.size());
                for (int idx : visited) {
                    if (m_freeze_inherited && m_frozen_height.count(idx))
                        continue;
                    visit_updates.emplace_back(idx, 1.0, wt_inc);
                }
            }
            m_shared_pool->registerVisits(visit_updates);
        }

        m_rmsd_mtd_molecule.setGeometry(current_geometry);

        // COLVAR output
        if (m_nocolvarfile == false) {
            std::ofstream colvarfile;
            colvarfile.open(outputPath("COLVAR"), std::iostream::app);
            colvarfile << m_currentStep << " ";
            if (m_rmsd_fragment_count < 2)
                colvarfile << rmsd_reference << " ";
            for (int i = 0; i < m_rmsd_fragment_count; ++i)
                for (int j = 0; j < i; ++j) {
                    colvarfile << (m_rmsd_mtd_molecule.Centroid(true, i) - m_rmsd_mtd_molecule.Centroid(true, j)).norm() << " ";
                }
            colvarfile << (m_wtmtd ? current_bias_wt : current_bias) << " " << std::endl;
            colvarfile.close();
        }
        m_bias_energy += current_bias;

        // Deposition criterion: same as local path — only deposit when in a genuinely new region.
        // current_bias * m_rmsd_econv < pool_count means: the region is under-biased relative
        // to the number of existing reference structures → it is a new conformation.
        // First structure (pool empty) is always accepted.
        int pool_count = m_shared_pool->biasStructureCount();
        // Claude Generated (Aug 2026): k = 0 is harvest-only mode (zero bias force, deposits still
        // wanted). The k-scaled criterion is then 0 < 0 = never; use the k-free unit-height sums
        // instead -- for k > 0 both formulations are the same inequality scaled by 1/k, but the
        // k > 0 path stays untouched to remain bit-identical.
        const double crit_bias = (m_k_rmsd > 0.0) ? current_bias : current_bias_unit;
        const double crit_vmin = (m_k_rmsd > 0.0) ? m_vmin : RMSDMTD::vMin(1.0, m_alpha_rmsd, m_r_dep);
        bool deposit = !m_rmsd_fix_structure
            && (strided ? (do_deposit && RMSDMTD::shouldDeposit(crit_bias, crit_vmin, pool_count))
                        : (pool_count == 0 || crit_bias * m_rmsd_econv < static_cast<double>(pool_count)));
        // Claude Generated (Jun 2026, unconditional since Aug 2026): never deposit a fragmented
        // structure into the shared pool. This used to be gated on -topo_check (default off), so a
        // trajectory that had been torn apart kept filling the pool with debris -- measured on a
        // 107-atom peptide, 98.8 % of a 32000-structure pool were fragments of median extent
        // 1695 Angstrom. Such hills bias nothing useful and make every later cycle worse, whether
        // or not the user wants the run itself to abort (which is what -topo_check decides).
        if (deposit) {
            m_molecule.setGeometry(full_geometry);
            if (static_cast<int>(m_molecule.GetFragments().size()) > m_start_fragment_count) {
                deposit = false;
                m_deposits_rejected++;
                if (m_shared_pool)
                    m_shared_pool->noteRejectedDeposit();
            }
        }
        if (deposit) {
            BiasStructure new_bs;
            new_bs.geometry = full_geometry;
            new_bs.rmsd_reference = rmsd_reference;
            new_bs.time = m_currentStep;
            new_bs.counter = 1;
            // Claude Generated (Jul 2026): record the snapshot's own potential energy. It was left at
            // 0, and ConfSearch writes bias structures as copies of a reference molecule -- so every
            // exported snapshot carried the REFERENCE's energy in its xyz comment, a plausible-looking
            // number belonging to a different geometry.
            new_bs.energy = m_Epot;
            new_bs.temperature = m_T0;
            new_bs.origin = m_walker_id;   // provenance, see BiasStructure::origin
            int new_count = m_shared_pool->depositBiasStructure(new_bs);
            m_mtd_deposits.push_back({new_count, double(m_step), m_step * m_dT, m_Epot, rmsd_reference, 'B', 0, false});
            m_bias_structure_count++;
            // Write full molecule to per-thread .mtd.xyz
            Molecule out_mol(m_molecule);
            out_mol.setGeometry(full_geometry);
            out_mol.setName(std::to_string(m_currentStep));
            out_mol.appendXYZFile(outputPath(Basename() + ".mtd.xyz")); // BMT, see the write above
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::result_fmt("RMSD-MTD: Deposited bias structure {} (pool total: {})",
                    new_count, m_shared_pool->biasStructureCount());
        }

        m_end = std::chrono::system_clock::now();
        m_mtd_time += std::chrono::duration_cast<std::chrono::milliseconds>(m_end - m_start).count();
        return;
    }

    // Original local-only bias path (unchanged)
    if (m_bias_structure_count == 0) {
        m_bias_threads[0]->addGeometry(current_geometry, 0, m_currentStep, 0);
        m_mtd_deposits.push_back({0, double(m_step), m_step * m_dT, m_Epot, 0.0, 'I', 0, false});
        m_bias_structure_count++;
        m_rmsd_mtd_molecule.writeXYZFile(outputPath(Basename() + ".mtd.xyz"));
        if (m_nocolvarfile == false) {
            std::ofstream colvarfile;
            colvarfile.open(outputPath("COLVAR"));
            colvarfile.close();
        }
    }
    if (m_threads == 1 || m_bias_structure_count == 1) {
        for (auto & m_bias_thread : m_bias_threads) {
            m_bias_thread->setCurrentGeometry(current_geometry, m_currentStep);
            m_bias_thread->setGrowCounter(do_deposit);
            m_bias_thread->start();
            current_bias += m_bias_thread->BiasEnergy();
            current_bias_wt += m_bias_thread->BiasEnergyWT();
            for (int j = 0; j < m_rmsd_indicies.size(); ++j) {
                bias_accum[3 * m_rmsd_indicies[j] +0] += m_bias_thread->Gradient()(j, 0);
                bias_accum[3 * m_rmsd_indicies[j] +1] += m_bias_thread->Gradient()(j, 1);
                bias_accum[3 * m_rmsd_indicies[j] +2] += m_bias_thread->Gradient()(j, 2);
            }
            m_colvar_incr += m_bias_thread->Counter();
            m_bias_hills_evaluated += m_bias_thread->LastEvaluated();
            m_bias_hills_screened += m_bias_thread->LastScreened();
            m_loop_time += m_bias_thread->getExecutionTime();
        }
    } else {
        if (m_bias_structure_count < m_threads) {
            for (int i = 0; i < m_bias_structure_count; ++i) {
                m_bias_threads[i]->setCurrentGeometry(current_geometry, m_currentStep);
                m_bias_threads[i]->setGrowCounter(do_deposit);
            }
        } else {
            for (auto & m_bias_thread : m_bias_threads) {
                m_bias_thread->setCurrentGeometry(current_geometry, m_currentStep);
                m_bias_thread->setGrowCounter(do_deposit);
            }
        }

        m_bias_pool->setActiveThreadCount(m_threads);
        m_bias_pool->StaticPool();
        m_bias_pool->StartAndWait();

        for (auto & m_bias_thread : m_bias_threads) {
            if (m_bias_thread->getReturnValue() == 1) {

                current_bias += m_bias_thread->BiasEnergy();
                current_bias_wt += m_bias_thread->BiasEnergyWT();
                for (int j = 0; j < m_rmsd_indicies.size(); ++j) {
                    bias_accum[3 * m_rmsd_indicies[j] +0] += m_bias_thread->Gradient()(j, 0);
                    bias_accum[3 * m_rmsd_indicies[j] +1] += m_bias_thread->Gradient()(j, 1);
                    bias_accum[3 * m_rmsd_indicies[j] +2] += m_bias_thread->Gradient()(j, 2);
                }
                m_colvar_incr += m_bias_thread->Counter();
                m_bias_hills_evaluated += m_bias_thread->LastEvaluated();
                m_bias_hills_screened += m_bias_thread->LastScreened();
            }
            m_loop_time += m_bias_thread->getExecutionTime();
        }
        m_bias_pool->Reset();
    }
    rmsd_reference = m_bias_threads[0]->RMSDReference();
    // Claude Generated (Jul 2026): novelty measure for rmsd_mtd_target -- the distance to the
    // closest visited structure across all bias threads (each thread holds a slice of the pool).
    m_bias_min_rmsd = std::numeric_limits<double>::infinity();
    for (auto* t : m_bias_threads)
        m_bias_min_rmsd = std::min(m_bias_min_rmsd, t->MinRMSD());
    m_rmsd_mtd_molecule.setGeometry(current_geometry);

    if (m_nocolvarfile == false) {
        std::ofstream colvarfile;
        colvarfile.open(outputPath("COLVAR"), std::iostream::app);
        colvarfile << m_currentStep << " ";
        if (m_rmsd_fragment_count < 2)
            colvarfile << rmsd_reference << " ";

        for (int i = 0; i < m_rmsd_fragment_count; ++i)
            for (int j = 0; j < i; ++j) {
                colvarfile << (m_rmsd_mtd_molecule.Centroid(true, i) - m_rmsd_mtd_molecule.Centroid(true, j)).norm() << " ";
            }
        // Report the well-tempered energy when opt-in; the exploration bias otherwise.
        colvarfile << (m_wtmtd ? current_bias_wt : current_bias) << " " << std::endl;
        colvarfile.close();
    }
    m_bias_energy += current_bias;

    // Deposition uses the exploration bias only (well-tempering never gates the search).
    bool local_deposit = (m_rmsd_fix_structure == false)
        && (strided ? (do_deposit && RMSDMTD::shouldDeposit(current_bias, m_vmin, m_bias_structure_count))
                    : (current_bias * m_rmsd_econv < m_bias_structure_count));
    // Claude Generated (Aug 2026): same fragment guard as the shared-pool path above -- a hill on
    // a molecule that has come apart biases nothing that exists.
    if (local_deposit) {
        m_molecule.setGeometry(m_rmsd_mtd_molecule.getGeometry());
        if (static_cast<int>(m_molecule.GetFragments().size()) > m_start_fragment_count) {
            local_deposit = false;
            m_deposits_rejected++;
        }
    }
    if (local_deposit) {
        int thread_index = m_bias_structure_count % m_bias_threads.size();
        m_bias_threads[thread_index]->addGeometry(current_geometry, rmsd_reference, m_currentStep, m_bias_structure_count);
        m_mtd_deposits.push_back({m_bias_structure_count, double(m_step), m_step * m_dT, m_Epot, rmsd_reference, 'B', 0, false});
        m_bias_structure_count++;
        m_rmsd_mtd_molecule.appendXYZFile(outputPath(Basename() + ".mtd.xyz"));
        if (m_verbosity >= 1)
            CurcumaLogger::raw(m_bias_structure_count, " stored structures currently");
    }
    // Claude Generated 2026: restrict the bias force to the plane perpendicular to
    // m_mtd_projection (NEB-MD transverse metadynamics). The bias contribution is the
    // difference to the snapshot taken at the top of this function; we project that
    // difference and re-add it, leaving the physical gradient untouched.
    if (project_bias) {
        Geometry bias = m_eigen_gradient - gradient_before_bias;
        double dot = 0.0;
        for (int a = 0; a < m_natoms; ++a)
            dot += bias.row(a).dot(m_mtd_projection.row(a));
        bias -= dot * m_mtd_projection;
        m_eigen_gradient = gradient_before_bias + bias;
    }

    m_end = std::chrono::system_clock::now();
    int m_time = std::chrono::duration_cast<std::chrono::milliseconds>(m_end - m_start).count();
    m_mtd_time += m_time;
}

double SimpleMD::ApplySphericLogFermiWalls()
{
    double potential = 0;
    double kbT = m_wall_temp * kb_Eh;
    int counter = 0;
    double sum_grad = 0; // Claude Generated: Track total wall force
    for (int i = 0; i < m_natoms; ++i) {
        double distance = sqrt(m_eigen_geometry.data()[3 * i + 0] * m_eigen_geometry.data()[3 * i + 0] + m_eigen_geometry.data()[3 * i + 1] * m_eigen_geometry.data()[3 * i + 1] + m_eigen_geometry.data()[3 * i + 2] * m_eigen_geometry.data()[3 * i + 2]);

        // Claude Generated: Add numerical stability - prevent exponential overflow and division by zero
        double beta_arg = m_wall_beta * (distance - m_wall_spheric_radius);
        double exp_expr;
        if (beta_arg > 700.0) { // Prevent overflow
            exp_expr = std::numeric_limits<double>::max() / 2.0;
        } else if (beta_arg < -700.0) { // Prevent underflow
            exp_expr = 0.0;
        } else {
            exp_expr = exp(beta_arg);
        }
        double curr_pot = kbT * log(1 + exp_expr);
        // Claude Generated 2026: fx/fy/fz are dV/dr (the gradient of V = kbT·log(1+exp(β(s-R)))
        // projected radially: dV/dx = kbT·β·exp/(1+exp)·(x/s)). m_eigen_gradient holds dE/dr
        // (force = -gradient), so the wall gradient must be ADDED. The previous `gradient -= fx`
        // subtracted it — flipping the wall force outward (atoms outside the sphere were expelled
        // instead of confined). Mirrors ApplyRectLogFermiWalls, which already adds dV/dr.
        // Add numerical stability check for distance = 0
        if (distance > 1e-10) {
            double fx = kbT * m_wall_beta * m_eigen_geometry.data()[3 * i + 0] * exp_expr / (distance * (1 + exp_expr));
            double fy = kbT * m_wall_beta * m_eigen_geometry.data()[3 * i + 1] * exp_expr / (distance * (1 + exp_expr));
            double fz = kbT * m_wall_beta * m_eigen_geometry.data()[3 * i + 2] * exp_expr / (distance * (1 + exp_expr));

            m_eigen_gradient.data()[3 * i + 0] += fx;
            m_eigen_gradient.data()[3 * i + 1] += fy;
            m_eigen_gradient.data()[3 * i + 2] += fz;

            // Track wall force magnitude
            sum_grad += std::sqrt(fx * fx + fy * fy + fz * fz);
        }

        // Count atoms outside sphere
        if (distance > m_wall_spheric_radius)
            counter++;

        potential += curr_pot;
    }

    // Claude Generated: Smart wall violation reporting - prevent console spam
    m_wall_violation_count = counter;

    // Only report if violations exceed 5% of atoms OR it's been 1000 steps since last report
    bool should_report = (counter > m_natoms * 0.05) || (counter > 0 && (m_currentStep - m_wall_violation_last_reported) > 1000) || (sum_grad > 0.01); // Or if wall forces are very high

    if (should_report && m_verbosity >= 1) {
        std::cout << "Wall stats - Atoms outside sphere: " << counter << "/" << m_natoms
                  << ", Total wall force: " << sum_grad * au2N << " N"
                  << ", Wall potential: " << potential * au2eV << " eV" << std::endl;
        m_wall_violation_last_reported = m_currentStep;
    }

    return potential;
}

double SimpleMD::ApplyRectLogFermiWalls()
{
    double potential = 0;
    double kbT = m_wall_temp * kb_Eh;
    int counter = 0;
    double b = m_wall_beta;
    double sum_grad = 0;
    for (int i = 0; i < m_natoms; ++i) {
        double exp_expr_xl = exp(b * (m_wall_x_min - m_eigen_geometry.data()[3 * i + 0]));
        double exp_expr_xu = exp(b * (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_max));

        double exp_expr_yl = exp(b * (m_wall_y_min - m_eigen_geometry.data()[3 * i + 1]));
        double exp_expr_yu = exp(b * (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_max));

        double exp_expr_zl = exp(b * (m_wall_z_min - m_eigen_geometry.data()[3 * i + 2]));
        double exp_expr_zu = exp(b * (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_max));

        double curr_pot = kbT * (log(1 + exp_expr_xl) + log(1 + exp_expr_xu) + log(1 + exp_expr_yl) + log(1 + exp_expr_yu) + log(1 + exp_expr_zl) + log(1 + exp_expr_zu));
        counter += (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_min) < 0 || (m_wall_x_max - m_eigen_geometry.data()[3 * i + 0]) < 0 || (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_min) < 0 || (m_wall_y_max - m_eigen_geometry.data()[3 * i + 1]) < 0 || (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_min) < 0 || (m_wall_z_max - m_eigen_geometry.data()[3 * i + 2]) < 0;

        if (i == 81) {
        }
        // Claude Generated: Fix rectangular log-Fermi forces - correct denominator (1 + exp) for derivative
        double fx = kbT * b * (exp_expr_xu / (1 + exp_expr_xu) - exp_expr_xl / (1 + exp_expr_xl));
        double fy = kbT * b * (exp_expr_yu / (1 + exp_expr_yu) - exp_expr_yl / (1 + exp_expr_yl));
        double fz = kbT * b * (exp_expr_zu / (1 + exp_expr_zu) - exp_expr_zl / (1 + exp_expr_zl));

        m_eigen_gradient.data()[3 * i + 0] += fx;
        m_eigen_gradient.data()[3 * i + 1] += fy;
        m_eigen_gradient.data()[3 * i + 2] += fz;

        // Track wall force magnitude
        sum_grad += std::abs(fx) + std::abs(fy) + std::abs(fz);
        // if( i == 81)
        {
        }
        potential += curr_pot;
    }

    // Claude Generated: Smart wall violation reporting - prevent console spam
    m_wall_violation_count = counter;

    // Only report if violations exceed 5% of atoms OR it's been 1000 steps since last report
    bool should_report = (counter > m_natoms * 0.05) || (counter > 0 && (m_currentStep - m_wall_violation_last_reported) > 1000) || (sum_grad > 0.01); // Or if wall forces are very high

    if (should_report && m_verbosity >= 1) {
        std::cout << "Wall stats - Atoms outside rectangular: " << counter << "/" << m_natoms
                  << ", Total wall force: " << sum_grad * au2N << " N"
                  << ", Wall potential: " << potential * au2eV << " eV" << std::endl;
        m_wall_violation_last_reported = m_currentStep;
    }

    return potential;
}


double SimpleMD::ApplyGyrationBias()
{
    /* Claude Generated (Sep 2026): Bias auf den Gyrationsradius als zweite Kollektivvariable neben
     * dem RMSD-Bias.
     *
     *     Rg^2 = 1/N * sum_i |r_i - R|^2,   R = Schwerpunkt der gewaehlten Atome
     *     E    = 1/2 * k * (Rg - Rg0)^2                    (einseitig: nur fuer Rg > Rg0)
     *     dE/dr_j = k * (Rg - Rg0) * (r_j - R) / (N * Rg)
     *
     * Die Ableitung des Schwerpunkts faellt heraus, weil sum_i (r_i - R) = 0 ist.
     *
     * EINHEITEN: dieselbe Konvention wie die beiden anderen Zusatzterme dieser Datei -- die
     * Wandpotentiale und der RMSD-Hügelgradient schreiben Eh/Angstrom in m_eigen_gradient, und
     * dieser Term muss mit dem RMSD-Bias auf einer Skala liegen, weil beide gleichzeitig wirken.
     * (Die QM-Schnittstelle liefert ihren Gradienten selbst; ob deren Konvention dieselbe ist, ist
     * eine offene Frage, die aelter ist als dieser Term und beide vorhandenen Zusatzterme
     * gleichermassen betrifft.) */
    if (!m_gyration_bias || m_gyration_indices.empty())
        return 0.0;
    const int n = static_cast<int>(m_gyration_indices.size());
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int idx : m_gyration_indices) {
        cx += m_eigen_geometry.data()[3 * idx + 0];
        cy += m_eigen_geometry.data()[3 * idx + 1];
        cz += m_eigen_geometry.data()[3 * idx + 2];
    }
    cx /= n; cy /= n; cz /= n;
    double sum2 = 0.0;
    for (int idx : m_gyration_indices) {
        const double dx = m_eigen_geometry.data()[3 * idx + 0] - cx;
        const double dy = m_eigen_geometry.data()[3 * idx + 1] - cy;
        const double dz = m_eigen_geometry.data()[3 * idx + 2] - cz;
        sum2 += dx * dx + dy * dy + dz * dz;
    }
    const double rg = std::sqrt(sum2 / n);
    m_gyration_current = rg;
    if (rg < 1e-8)
        return 0.0;
    /* Vorgabe -1: Ziel aus der STARTGEOMETRIE ableiten, einmalig beim ersten Aufruf. So ist der Term
     * ohne Kenntnis einer Referenzstruktur benutzbar -- er verlangt dann 5 % Kontraktion gegenueber
     * dem Punkt, an dem der Lauf beginnt, statt einen absoluten Wert vorauszusetzen. */
    if (m_gyration_target <= 0.0) {
        m_gyration_target = 0.95 * rg;
        if (m_verbosity >= 1)
            CurcumaLogger::result_fmt("SimpleMD: gyration bias -- target derived from the start "
                                      "structure: Rg0 = {:.3f} A (0.95 x {:.3f}), k = {} Eh/A^2{}",
                m_gyration_target, rg, m_gyration_force, m_gyration_one_sided ? ", one-sided" : "");
    }
    const double dev = rg - m_gyration_target;
    if (m_gyration_one_sided && dev <= 0.0)
        return 0.0;
    const double energy = 0.5 * m_gyration_force * dev * dev;
    const double pref = m_gyration_force * dev / (n * rg);
    for (int idx : m_gyration_indices) {
        m_eigen_gradient.data()[3 * idx + 0] += pref * (m_eigen_geometry.data()[3 * idx + 0] - cx);
        m_eigen_gradient.data()[3 * idx + 1] += pref * (m_eigen_geometry.data()[3 * idx + 1] - cy);
        m_eigen_gradient.data()[3 * idx + 2] += pref * (m_eigen_geometry.data()[3 * idx + 2] - cz);
    }
    return energy;
}

double SimpleMD::ApplyRgFlood()
{
    /* Claude Generated (Sep 2026): target-free compactness sampling. Well-tempered metadynamics on
     * the heavy-atom radius of gyration (see PARAM rg_flood for the measurement behind it):
     *
     *     Rg      = sqrt( 1/N sum_i |r_i - R|^2 ),   R = centroid of the heavy atoms
     *     V(Rg)   = sum_j w_j exp( -(Rg - Rg_j)^2 / (2 sigma^2) )  [+ 1/2 k (Rg - wall)^2 for Rg > wall]
     *     w_new   = W0 exp( -V_hills(Rg) / (kB dT) )              (Barducci, Bussi, Parrinello 2008)
     *     dE/dr_j = dV/dRg * (r_j - R) / (N Rg)                  (centroid derivative cancels)
     *
     * Same unit convention as ApplyGyrationBias and the wall potentials (Eh, Angstrom). The first
     * rg_flood_warmup fs only record Rg: the adaptive sigma is the fluctuation of the starting basin,
     * and the hills the caller hands in (rg_flood_seed_hills) are placed with that sigma once known. */
    if (!m_rg_flood || m_rg_indices.empty())
        return 0.0;
    const int n = static_cast<int>(m_rg_indices.size());
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int idx : m_rg_indices) {
        cx += m_eigen_geometry.data()[3 * idx + 0];
        cy += m_eigen_geometry.data()[3 * idx + 1];
        cz += m_eigen_geometry.data()[3 * idx + 2];
    }
    cx /= n; cy /= n; cz /= n;
    double sum2 = 0.0;
    for (int idx : m_rg_indices) {
        const double dx = m_eigen_geometry.data()[3 * idx + 0] - cx;
        const double dy = m_eigen_geometry.data()[3 * idx + 1] - cy;
        const double dz = m_eigen_geometry.data()[3 * idx + 2] - cz;
        sum2 += dx * dx + dy * dy + dz * dz;
    }
    const double rg = std::sqrt(sum2 / n);
    if (rg < 1e-8)
        return 0.0;
    m_rg_seen_min = std::min(m_rg_seen_min, rg);
    m_rg_seen_max = std::max(m_rg_seen_max, rg);

    if (!m_rg_flood_armed) {
        m_rg_warmup.push_back(rg);
        if (m_step * m_dT < m_rg_flood_warmup_fs)
            return 0.0;
        if (m_rg_flood_sigma > 0.0) {
            m_rg_flood_sigma_eff = m_rg_flood_sigma;
        } else {
            double mean = 0.0;
            for (double v : m_rg_warmup) mean += v;
            mean /= m_rg_warmup.size();
            double var = 0.0;
            for (double v : m_rg_warmup) var += (v - mean) * (v - mean);
            var /= std::max<std::size_t>(1, m_rg_warmup.size() - 1);
            m_rg_flood_sigma_eff = (std::sqrt(var) >= 0.05) ? std::sqrt(var) : 0.15;
        }
        m_rg_flood_w0_eff = (m_rg_flood_w0 > 0.0) ? m_rg_flood_w0 : kb_Eh * m_T0 / 4.0;
        for (double p : m_rg_seed_hills) {
            m_rg_hill_pos.push_back(p);
            m_rg_hill_w.push_back(m_rg_flood_w0_eff);
        }
        m_rg_flood_armed = true;
        m_rg_flood_last_deposit_step = m_step;
        if (m_verbosity >= 1)
            CurcumaLogger::result_fmt("Rg flooding armed after {:.0f} fs: sigma = {:.3f} A{}, W0 = {:.5f} Eh "
                                      "({:.2f} kJ/mol), dT = {} K, {} hill(s) seeded from the caller{}, Rg now {:.3f} A",
                m_step * m_dT, m_rg_flood_sigma_eff, m_rg_flood_sigma > 0.0 ? "" : " (adaptive)",
                m_rg_flood_w0_eff, m_rg_flood_w0_eff * 2625.5, m_rg_flood_dt,
                static_cast<int>(m_rg_seed_hills.size()),
                m_rg_flood_wall > 0.0 ? fmt::format(", soft wall above {:.3f} A", m_rg_flood_wall) : "", rg);
    }

    const double s2 = m_rg_flood_sigma_eff * m_rg_flood_sigma_eff;
    double v_hills = 0.0, dv = 0.0;
    for (std::size_t j = 0; j < m_rg_hill_pos.size(); ++j) {
        const double d = rg - m_rg_hill_pos[j];
        const double g = std::exp(-d * d / (2.0 * s2));
        v_hills += m_rg_hill_w[j] * g;
        dv += -m_rg_hill_w[j] * g * d / s2;
    }
    double energy = v_hills;
    if (m_rg_flood_wall > 0.0 && rg > m_rg_flood_wall) {
        const double dev = rg - m_rg_flood_wall;
        energy += 0.5 * m_rg_flood_wall_force * dev * dev;
        dv += m_rg_flood_wall_force * dev;
    }
    // Deposit on the same cadence as the RMSD hills; the height is damped by the bias already there.
    if (m_step - m_rg_flood_last_deposit_step >= std::max(1, m_deposit_stride_steps)) {
        const double w = m_rg_flood_w0_eff * std::exp(-v_hills / (kb_Eh * std::max(1.0, m_rg_flood_dt)));
        m_rg_hill_pos.push_back(rg);
        m_rg_hill_w.push_back(w);
        m_rg_flood_last_deposit_step = m_step;
        ++m_rg_flood_deposits;
    }
    const double pref = dv / (n * rg);
    for (int idx : m_rg_indices) {
        m_eigen_gradient.data()[3 * idx + 0] += pref * (m_eigen_geometry.data()[3 * idx + 0] - cx);
        m_eigen_gradient.data()[3 * idx + 1] += pref * (m_eigen_geometry.data()[3 * idx + 1] - cy);
        m_eigen_gradient.data()[3 * idx + 2] += pref * (m_eigen_geometry.data()[3 * idx + 2] - cz);
    }
    return energy;
}

double SimpleMD::ApplyDistanceRestraints()
{
    // Claude Generated (Sep 2026): E = sum 1/2 k (d - d0)^2, dE/dr_i = k (d - d0) (r_i - r_j)/d.
    // Same unit convention as the wall, RMSD-hill and Rg terms of this file (Eh, Angstrom).
    if (m_distance_restraints.empty())
        return 0.0;
    double energy = 0.0;
    for (const MDDistanceRestraint& r : m_distance_restraints) {
        if (r.i >= m_natoms || r.j >= m_natoms)
            continue;
        const double dx = m_eigen_geometry.data()[3 * r.i + 0] - m_eigen_geometry.data()[3 * r.j + 0];
        const double dy = m_eigen_geometry.data()[3 * r.i + 1] - m_eigen_geometry.data()[3 * r.j + 1];
        const double dz = m_eigen_geometry.data()[3 * r.i + 2] - m_eigen_geometry.data()[3 * r.j + 2];
        const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (d < 1e-8)
            continue;
        const double dev = d - r.target;
        energy += 0.5 * r.force * dev * dev;
        const double pref = r.force * dev / d;
        m_eigen_gradient.data()[3 * r.i + 0] += pref * dx;
        m_eigen_gradient.data()[3 * r.i + 1] += pref * dy;
        m_eigen_gradient.data()[3 * r.i + 2] += pref * dz;
        m_eigen_gradient.data()[3 * r.j + 0] -= pref * dx;
        m_eigen_gradient.data()[3 * r.j + 1] -= pref * dy;
        m_eigen_gradient.data()[3 * r.j + 2] -= pref * dz;
    }
    return energy;
}

double SimpleMD::ApplySphericHarmonicWalls()
{
    double potential = 0;
    double k = m_wall_temp * kb_Eh;
    int counter = 0;
    double sum_grad = 0; // Claude Generated: Track total wall force
    for (int i = 0; i < m_natoms; ++i) {
        double distance = sqrt(m_eigen_geometry.data()[3 * i + 0] * m_eigen_geometry.data()[3 * i + 0] + m_eigen_geometry.data()[3 * i + 1] * m_eigen_geometry.data()[3 * i + 1] + m_eigen_geometry.data()[3 * i + 2] * m_eigen_geometry.data()[3 * i + 2]);
        double curr_pot = 0.5 * k * (m_wall_spheric_radius - distance) * (m_wall_spheric_radius - distance) * (distance > m_wall_spheric_radius);
        double out = distance > m_wall_spheric_radius;
        counter += out;

        double diff = k * (m_wall_spheric_radius - distance) * (distance > m_wall_spheric_radius);

        double dx = diff * m_eigen_geometry.data()[3 * i + 0] / distance;
        double dy = diff * m_eigen_geometry.data()[3 * i + 1] / distance;
        double dz = diff * m_eigen_geometry.data()[3 * i + 2] / distance;

        m_eigen_gradient.data()[3 * i + 0] -= dx;
        m_eigen_gradient.data()[3 * i + 1] -= dy;
        m_eigen_gradient.data()[3 * i + 2] -= dz;

        // Claude Generated: Track wall force magnitude
        sum_grad += std::sqrt(dx * dx + dy * dy + dz * dz);

        potential += curr_pot;
    }

    // Claude Generated: Smart wall violation reporting - prevent console spam
    m_wall_violation_count = counter;

    // Only report if violations exceed 5% of atoms OR it's been 1000 steps since last report
    bool should_report = (counter > m_natoms * 0.05) || (counter > 0 && (m_currentStep - m_wall_violation_last_reported) > 1000) || (sum_grad > 0.01); // Or if wall forces are very high

    if (should_report && m_verbosity >= 1) {
        std::cout << "Wall stats - Atoms outside sphere: " << counter << "/" << m_natoms
                  << ", Total wall force: " << sum_grad * au2N << " N"
                  << ", Wall potential: " << potential * au2eV << " eV" << std::endl;
        m_wall_violation_last_reported = m_currentStep;
    }

    return potential;
}

double SimpleMD::ApplyRectHarmonicWalls()
{
    double potential = 0;
    double k = m_wall_temp * kb_Eh;
    int counter = 0;
    double b = m_wall_beta;
    double sum_grad = 0;
    for (int i = 0; i < m_natoms; ++i) {
        double Vx = (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_min) * (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_min) * (m_eigen_geometry.data()[3 * i + 0] < m_wall_x_min)
            + (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_max) * (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_max) * (m_eigen_geometry.data()[3 * i + 0] > m_wall_x_max);

        double Vy = (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_min) * (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_min) * (m_eigen_geometry.data()[3 * i + 1] < m_wall_y_min)
            + (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_max) * (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_max) * (m_eigen_geometry.data()[3 * i + 1] > m_wall_y_max);

        double Vz = (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_min) * (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_min) * (m_eigen_geometry.data()[3 * i + 2] < m_wall_z_min)
            + (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_max) * (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_max) * (m_eigen_geometry.data()[3 * i + 2] > m_wall_z_max);

        double curr_pot = 0.5 * k * (Vx + Vy + Vz);
        int out = (m_eigen_geometry.data()[3 * i + 0] - m_wall_x_min) < 0 || (m_wall_x_max - m_eigen_geometry.data()[3 * i + 0]) < 0 || (m_eigen_geometry.data()[3 * i + 1] - m_wall_y_min) < 0 || (m_wall_y_max - m_eigen_geometry.data()[3 * i + 1]) < 0 || (m_eigen_geometry.data()[3 * i + 2] - m_wall_z_min) < 0 || (m_wall_z_max - m_eigen_geometry.data()[3 * i + 2]) < 0;
        counter += out;


        // Claude Generated 2026: Correct harmonic wall gradient.
        // m_eigen_gradient holds dE/dr (the integrator does v -= ½·dT·grad/m,
        // i.e. force = -gradient). The wall adds V = ½k·d² to the energy, so its
        // gradient contribution dV/dr = k·((r-r_min)·(r<r_min) + (r-r_max)·(r>r_max))
        // must be ADDED. The previous form used `gradient -= dx` with a minus between
        // the min/max terms: that added the max-wall gradient (correct) but SUBTRACTED
        // the min-wall gradient (sign error — atoms below r_min were pushed further out
        // instead of back in). Symmetric `+` with `gradient +=` fixes both walls.
        double gx = m_eigen_geometry.data()[3 * i + 0];
        double gy = m_eigen_geometry.data()[3 * i + 1];
        double gz = m_eigen_geometry.data()[3 * i + 2];
        double dx = k * ((gx - m_wall_x_min) * (gx < m_wall_x_min) + (gx - m_wall_x_max) * (gx > m_wall_x_max));
        double dy = k * ((gy - m_wall_y_min) * (gy < m_wall_y_min) + (gy - m_wall_y_max) * (gy > m_wall_y_max));
        double dz = k * ((gz - m_wall_z_min) * (gz < m_wall_z_min) + (gz - m_wall_z_max) * (gz > m_wall_z_max));
        m_eigen_gradient.data()[3 * i + 0] += dx;
        m_eigen_gradient.data()[3 * i + 1] += dy;
        m_eigen_gradient.data()[3 * i + 2] += dz;
        sum_grad += std::abs(dx) + std::abs(dy) + std::abs(dz);

        potential += curr_pot;
    }

    // Claude Generated: Smart wall violation reporting - prevent console spam
    m_wall_violation_count = counter;

    // Only report if violations exceed 5% of atoms OR it's been 1000 steps since last report
    bool should_report = (counter > m_natoms * 0.05) || (counter > 0 && (m_currentStep - m_wall_violation_last_reported) > 1000) || (sum_grad > 0.01); // Or if wall forces are very high

    if (should_report && m_verbosity >= 1) {
        std::cout << "Wall stats - Atoms outside rectangular: " << counter << "/" << m_natoms
                  << ", Total wall force: " << sum_grad * au2N << " N"
                  << ", Wall potential: " << potential * au2eV << " eV" << std::endl;
        m_wall_violation_last_reported = m_currentStep;
    }

    return potential;
}

void SimpleMD::RemoveRotations()
{
    /*
     * This code was taken and adopted from the xtb sources
     * https://github.com/grimme-lab/xtb/blob/main/src/rmrottr.f90
     * Special thanks to the developers
     */
    Geometry geom(m_natoms, 3);

    std::vector<std::vector<int>> fragments = m_molecule.GetFragments();
    for (auto & fragment : fragments) {
        // Reset per-fragment accumulators so each fragment's COM and angular
        // momentum are computed independently (pre-existing bug: these were
        // declared outside the loop and accumulated across fragments).
        double mass = 0;
        Position pos = { 0, 0, 0 }, angom{ 0, 0, 0 };
        for (const int i : fragment) {
            const double m = m_eigen_masses.data()[3 * i];
            mass += m;
            pos(0) += m * m_eigen_geometry.data()[3 * i + 0];
            pos(1) += m * m_eigen_geometry.data()[3 * i + 1];
            pos(2) += m * m_eigen_geometry.data()[3 * i + 2];

            geom(i, 0) = m_eigen_geometry.data()[3 * i + 0];
            geom(i, 1) = m_eigen_geometry.data()[3 * i + 1];
            geom(i, 2) = m_eigen_geometry.data()[3 * i + 2];
        }
        pos(0) /= mass;
        pos(1) /= mass;
        pos(2) /= mass;

        Geometry matrix = Geometry::Zero(3, 3);
        for (const int i : fragment) {
            const double m = m_eigen_masses.data()[3 * i];
            geom(i, 0) -= pos(0);
            geom(i, 1) -= pos(1);
            geom(i, 2) -= pos(2);

            const double x = geom(i, 0);
            const double y = geom(i, 1);
            const double z = geom(i, 2);
            angom(0) += m_eigen_masses.data()[3 * i] * (geom(i, 1) *  m_eigen_velocities.data()[3 * i + 2] - geom(i, 2) *  m_eigen_velocities.data()[3 * i + 1]);
            angom(1) += m_eigen_masses.data()[3 * i] * (geom(i, 2) *  m_eigen_velocities.data()[3 * i + 0] - geom(i, 0) *  m_eigen_velocities.data()[3 * i + 2]);
            angom(2) += m_eigen_masses.data()[3 * i] * (geom(i, 0) *  m_eigen_velocities.data()[3 * i + 1] - geom(i, 1) *  m_eigen_velocities.data()[3 * i + 0]);
            const double x2 = x * x;
            const double y2 = y * y;
            const double z2 = z * z;
            matrix(0, 0) += m * (y2 + z2);
            matrix(1, 1) += m * (x2 + z2);
            matrix(2, 2) += m * (x2 + y2);
            matrix(0, 1) -= m * x * y;
            matrix(0, 2) -= m * x * z;
            matrix(1, 2) -= m * y * z;
        }
        matrix(1, 0) = matrix(0, 1);
        matrix(2, 0) = matrix(0, 2);
        matrix(2, 1) = matrix(1, 2);

        // Robust solve for singular/near-singular inertia tensors (linear
        // molecules, single atoms). A naive matrix.inverse() returns NaN/Inf
        // when one or more principal moments of inertia vanish, which is
        // exactly the case for 2-atom systems (rotation about the bond axis
        // has zero moment). Use a JacobiSVD and clamp small singular values
        // so that the corresponding rotational DOF is correctly frozen
        // instead of producing NaN velocities.
        // Guard checks fragment size, not total atom count: a single-atom
        // fragment inside a larger system must also be skipped.
        Position omega = { 0, 0, 0 };
        if (fragment.size() > 1) {
            Eigen::JacobiSVD<Geometry> svd(matrix, Eigen::ComputeFullU | Eigen::ComputeFullV);
            const double sv0 = svd.singularValues()(0);
            const double sv_tol = 1e-12 * std::max(sv0, 1e-300);
            Eigen::Vector3d inv_sv = Eigen::Vector3d::Zero();
            for (int k = 0; k < 3; ++k) {
                const double sv = svd.singularValues()(k);
                inv_sv(k) = (sv > sv_tol) ? 1.0 / sv : 0.0;
            }
            omega = svd.matrixU() * inv_sv.asDiagonal() * svd.matrixV().transpose() * angom;
        }

        Position rlm = { 0, 0, 0 }, ram = { 0, 0, 0 };
        for (const int i : fragment) {
            rlm(0) = rlm(0) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 0];
            rlm(1) = rlm(1) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 1];
            rlm(2) = rlm(2) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 2];
        }

        for (const int i : fragment) {
            ram(0) = (omega(1) * geom(i, 2) - omega(2) * geom(i, 1));
            ram(1) = (omega(2) * geom(i, 0) - omega(0) * geom(i, 2));
            ram(2) = (omega(0) * geom(i, 1) - omega(1) * geom(i, 0));

             m_eigen_velocities.data()[3 * i + 0] = m_eigen_velocities.data()[3 * i + 0] - rlm(0) / mass - ram(0);
             m_eigen_velocities.data()[3 * i + 1] = m_eigen_velocities.data()[3 * i + 1] - rlm(1) / mass - ram(1);
             m_eigen_velocities.data()[3 * i + 2] = m_eigen_velocities.data()[3 * i + 2] - rlm(2) / mass - ram(2);
        }
    }
}

void SimpleMD::RemoveRotation()
{
    /*
     * This code was taken and adopted from the xtb sources
     * https://github.com/grimme-lab/xtb/blob/main/src/rmrottr.f90
     * Special thanks to the developers
     */
    double mass = 0;
    Position pos = { 0, 0, 0 }, angom{ 0, 0, 0 };
    Geometry geom(m_natoms, 3);

    for (int i = 0; i < m_natoms; ++i) {
        double m = m_eigen_masses.data()[3 * i];
        mass += m;
        pos(0) += m * m_eigen_geometry.data()[3 * i + 0];
        pos(1) += m * m_eigen_geometry.data()[3 * i + 1];
        pos(2) += m * m_eigen_geometry.data()[3 * i + 2];

        geom(i, 0) = m_eigen_geometry.data()[3 * i + 0];
        geom(i, 1) = m_eigen_geometry.data()[3 * i + 1];
        geom(i, 2) = m_eigen_geometry.data()[3 * i + 2];
    }
    pos(0) /= mass;
    pos(1) /= mass;
    pos(2) /= mass;

    Geometry matrix = Geometry::Zero(3, 3);
    for (int i = 0; i < m_natoms; ++i) {
        double m = m_eigen_masses.data()[3 * i];
        geom(i, 0) -= pos(0);
        geom(i, 1) -= pos(1);
        geom(i, 2) -= pos(2);

        double x = geom(i, 0);
        double y = geom(i, 1);
        double z = geom(i, 2);
        angom(0) += m_eigen_masses.data()[3 * i] * (geom(i, 1) * m_eigen_velocities.data()[3 * i + 2] - geom(i, 2) *  m_eigen_velocities.data()[3 * i + 1]);
        angom(1) += m_eigen_masses.data()[3 * i] * (geom(i, 2) * m_eigen_velocities.data()[3 * i + 0] - geom(i, 0) *  m_eigen_velocities.data()[3 * i + 2]);
        angom(2) += m_eigen_masses.data()[3 * i] * (geom(i, 0) * m_eigen_velocities.data()[3 * i + 1] - geom(i, 1) *  m_eigen_velocities.data()[3 * i + 0]);
        double x2 = x * x;
        double y2 = y * y;
        double z2 = z * z;
        matrix(0, 0) += m * (y2 + z2);
        matrix(1, 1) += m * (x2 + z2);
        matrix(2, 2) += m * (x2 + y2);
        matrix(0, 1) -= m * x * y;
        matrix(0, 2) -= m * x * z;
        matrix(1, 2) -= m * y * z;
    }
    matrix(1, 0) = matrix(0, 1);
    matrix(2, 0) = matrix(0, 2);
    matrix(2, 1) = matrix(1, 2);

    // Robust solve for singular/near-singular inertia tensors (linear
    // molecules, single atoms). See SimpleMD::RemoveRotations above for the
    // rationale. Required so that 2-atom systems do not get NaN velocities
    // at step 0 and crash the integrator with "NaN/Inf velocity".
    //
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED D1): with a unit cell only the
    // total momentum is conserved; the angular momentum about the centre of mass of the
    // WRAPPED coordinates is not a constant of motion (no rotational symmetry, and every
    // wrap moves a molecule by a lattice vector). Subtracting that rigid rotation every
    // remove_com_motion fs removed 1/2 L^T I^-1 L of kinetic energy each time: 60 H2O in
    // L = 44 Bohr lost 6e-3 Eh/ps in NVE, 8 H2O 3e-3 Eh/ps, nothing with the removal off.
    // In a periodic system only the translation is removed (DOF count: InitConstrainedBonds).
    // A6b: "periodic" means cell AND periodic energy; with a cell and a non-periodic method nothing is
    // wrapped, L is conserved as in vacuum, and the full removal runs.
    Position omega = { 0, 0, 0 };
    if (m_natoms > 1 && !m_periodic_energy) {
        Eigen::JacobiSVD<Geometry> svd(matrix, Eigen::ComputeFullU | Eigen::ComputeFullV);
        const double sv0 = svd.singularValues()(0);
        const double sv_tol = 1e-12 * std::max(sv0, 1e-300);
        Eigen::Vector3d inv_sv = Eigen::Vector3d::Zero();
        for (int k = 0; k < 3; ++k) {
            const double sv = svd.singularValues()(k);
            inv_sv(k) = (sv > sv_tol) ? 1.0 / sv : 0.0;
        }
        omega = svd.matrixU() * inv_sv.asDiagonal() * svd.matrixV().transpose() * angom;
    }

    Position rlm = { 0, 0, 0 }, ram = { 0, 0, 0 };
    for (int i = 0; i < m_natoms; ++i) {
        rlm(0) = rlm(0) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 0];
        rlm(1) = rlm(1) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 1];
        rlm(2) = rlm(2) + m_eigen_masses.data()[3 * i] *  m_eigen_velocities.data()[3 * i + 2];
    }

    for (int i = 0; i < m_natoms; ++i) {
        ram(0) = (omega(1) * geom(i, 2) - omega(2) * geom(i, 1));
        ram(1) = (omega(2) * geom(i, 0) - omega(0) * geom(i, 2));
        ram(2) = (omega(0) * geom(i, 1) - omega(1) * geom(i, 0));

         m_eigen_velocities.data()[3 * i + 0] =  m_eigen_velocities.data()[3 * i + 0] - rlm(0) / mass - ram(0);
         m_eigen_velocities.data()[3 * i + 1] =  m_eigen_velocities.data()[3 * i + 1] - rlm(1) / mass - ram(1);
         m_eigen_velocities.data()[3 * i + 2] =  m_eigen_velocities.data()[3 * i + 2] - rlm(2) / mass - ram(2);
    }
}

void SimpleMD::PrintStatus() const
{
    // Header is printed once before the MD loop starts (not here).

    const auto unix_timestamp = std::chrono::seconds(std::time(NULL));

    const int current = std::chrono::milliseconds(unix_timestamp).count();
    const double duration = (current - m_unix_started) / (1000.0 * static_cast<double>(m_currentStep));
    double remaining;
    if (const double tmp = (m_maxtime - m_currentStep) * duration / 60; tmp >= 1)
        remaining = tmp;
    else
        remaining = (m_maxtime - m_currentStep) * duration;
// awfull, fix it 
    // Claude Generated (May 2026): unified MD step printout — matches the header above.
    // Base 15 columns always present (Time, energies, T, wall, virial, remaining, dt).
    // Optional appendix columns: Dipole (when -dipole), nUnique (when -writeUnique).
    // Replaces three divergent layouts (writeUnique with nUnique-at-end, dipole with
    // dipole-mid-row, and a 5-col tab-separated fallback). The dropped #ifdef GCC
    // pre-processor guard was dead — no compiler defines `GCC`.
    {
        std::string line = fmt::format(
            "{1: ^{0}f} {2: ^{0}f} {3: ^{0}f} {4: ^{0}f} {5: ^{0}f} {6: ^{0}f} {7: ^{0}f} "
            "{8: ^{0}f} {9: ^{0}f} {10: ^{0}f} {11: ^{0}f} {12: ^{0}f} {13: ^{0}f} {14: ^{0}f} "
            "{15: ^{0}f}",
            15,
            m_currentStep / 1000.0,  // Time in ps (m_currentStep accumulates m_dT, both in fs)
            m_Epot, m_aver_Epot, m_Ekin, m_aver_Ekin, m_Etot, m_aver_Etot,
            m_T, m_aver_Temp, m_wall_potential, m_average_wall_potential,
            m_virial_correction, m_average_virial_correction,
            remaining, m_time_step / 1000.0);
        if (m_dipole)
            line += fmt::format(" {: ^15f}", m_aver_dipol_linear * 2.5418 * 3.3356);
        if (m_compute_pressure)  // N1 (Nov 2026)
            line += fmt::format(" {: ^15.2f} {: ^15.2f} {: ^15.3f} {: ^15.5f}", m_pressure_bar, m_aver_pressure_bar,
                m_cell_volume_ang3, m_density_gcm3);
        if (m_barostat_type != BarostatType::None)  // N2 (Nov 2026): shortest cell edge
            line += fmt::format(" {: ^15.5f}", m_cell_edge_ang);
        if (m_rmsd_mtd)
            line += fmt::format(" {: ^15}", m_bias_structure_count);
        else if (m_writeUnique)
            line += fmt::format(" {: ^15}", m_unqiue->StoredStructures());
        if (m_verbosity >= 1)
            std::cout << line << "\n";
    }

    // Claude Generated 2026: CSV status row — mirrors the console line above.
    // Same values, delimiter-separated, fixed 6 decimals. m_step stays an integer
    // (written before std::fixed is applied to the stream).
    if (m_write_csv && m_csv_file.is_open()) {
        m_csv_file << m_step << m_csv_delimiter
                   << std::fixed << std::setprecision(6)
                   << m_currentStep / 1000.0 << m_csv_delimiter
                   << m_Epot << m_csv_delimiter << m_aver_Epot << m_csv_delimiter
                   << m_Ekin << m_csv_delimiter << m_aver_Ekin << m_csv_delimiter
                   << m_Etot << m_csv_delimiter << m_aver_Etot << m_csv_delimiter
                   << m_T << m_csv_delimiter << m_aver_Temp << m_csv_delimiter
                   << m_wall_potential << m_csv_delimiter << m_average_wall_potential << m_csv_delimiter
                   << m_virial_correction << m_csv_delimiter << m_average_virial_correction << m_csv_delimiter
                   << remaining << m_csv_delimiter << m_time_step / 1000.0;
        if (m_dipole)
            m_csv_file << m_csv_delimiter << m_aver_dipol_linear * 2.5418 * 3.3356;
        if (m_writeUnique)
            m_csv_file << m_csv_delimiter << m_unqiue->StoredStructures();
        m_csv_file << "\n";
    }

    // RATTLE constraint summary (only when RATTLE is active)
    if (constraintsActive()) {
        CurcumaLogger::info(fmt::format("RATTLE: iters={}/{} max_err_12={:.2e} max_err_13={:.2e} failures={}",
            m_rattle_iters_step1, m_rattle_iters_step2,
            m_rattle_max_err_12, m_rattle_max_err_13, m_rattle_max_err_count));
    }

}

void SimpleMD::PrintMatrix(const double* matrix) const
{
    CurcumaLogger::raw("Print Matrix");
    for (int i = 0; i < m_natoms; ++i) {
        CurcumaLogger::raw(matrix[3 * i], " ", matrix[3 * i + 1], " ", matrix[3 * i + 2]);
    }
    std::cout << std::endl;
}

double SimpleMD::CleanEnergy()
{
    // Claude Generated: Use new constructor with basename for parameter caching
    EnergyCalculator interface(m_method, m_defaults, Basename());
    interface.setMolecule(m_molecule.getMolInfo());
    interface.updateGeometry(m_eigen_geometry);
    interface.setIterativeMode(true);
    // WP-P1 (May 2026): wall-clock the FF call for MD diagnostics
    auto t_ff_start = std::chrono::high_resolution_clock::now();
    const double Energy = interface.CalculateEnergy(true);
    auto t_ff_end = std::chrono::high_resolution_clock::now();
    m_last_ff_ms = std::chrono::duration<double, std::milli>(t_ff_end - t_ff_start).count();
    m_eigen_gradient = interface.Gradient();
    if (m_dipole && m_method == "gfn2") {
        m_molecule.setDipole(interface.Dipole()*au);//in eA
        m_molecule.setPartialCharges(interface.Charges());
    }
    return Energy;
}

double SimpleMD::FastEnergy()
{
    phaseLap(m_phase.after);  // RATTLE/other work before the call (Verlet: nothing)
    m_interface->updateGeometry(m_eigen_geometry);
    phaseLap(m_phase.geom);

    // WP-P1 (May 2026): wall-clock the FF call for MD diagnostics
    auto t_ff_start = std::chrono::high_resolution_clock::now();
    const double Energy = m_interface->CalculateEnergy(true);
    auto t_ff_end = std::chrono::high_resolution_clock::now();
    m_last_ff_ms = std::chrono::duration<double, std::milli>(t_ff_end - t_ff_start).count();
    phaseLap(m_phase.energy);
    if (m_compute_pressure)
        readVirial();  // N1 (Nov 2026)
    m_eigen_gradient = m_interface->Gradient();
    flushReactEvents(); // Claude Generated (Sep 2026): report bond changes of this step

    // Claude Generated (Feb 2026): Gradient sanity check for MD stability
    for (int i = 0; i < 3 * m_natoms; ++i) {
        if (!std::isfinite(m_eigen_gradient.data()[i])) {
            CurcumaLogger::error("NaN/Inf gradient detected in MD step - simulation unstable");
            m_unstable = true;
            return Energy;
        }
    }
    phaseLap(m_phase.grad);

    if (m_dipole && m_method == "gfn2") {
        m_molecule.setDipole(m_interface->Dipole()*au);// in eA
        m_molecule.setPartialCharges(m_interface->Charges());
    }
    return Energy;
}

void SimpleMD::EKin()
{
    double ekin = 0;
    for (int i = 0; i < m_natoms; ++i) {
        ekin += m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    ekin *= 0.5;
    m_Ekin = ekin;
    m_T = 2.0 * ekin / (kb_Eh * m_dof);
}

void SimpleMD::AverageQuantities()
{
    // Claude Generated (Sep 2026): refresh the conserved quantity here, not only at print
    // steps. m_Etot used to be assembled just before PrintStatus(), while this function runs
    // every step -- so <Etot> averaged a value that was hundreds of steps old, and the final
    // status line (printed from a path that does not refresh it) reported a stale, apparently
    // conserved Etot for a run whose Epot + Ekin had long since diverged. m_Etot is purely
    // diagnostic (this average, the status line and the restart JSON), so this cannot move a
    // trajectory.
    m_Etot = m_Epot + m_Ekin;
    m_aver_Temp = (m_T + (m_currentStep)*m_aver_Temp) / (m_currentStep + 1);
    m_aver_Epot = (m_Epot + (m_currentStep)*m_aver_Epot) / (m_currentStep + 1);
    m_aver_Ekin = (m_Ekin + (m_currentStep)*m_aver_Ekin) / (m_currentStep + 1);
    m_aver_Etot = (m_Etot + (m_currentStep)*m_aver_Etot) / (m_currentStep + 1);
    if (m_dipole) {
    }
    m_average_wall_potential = (m_wall_potential + (m_currentStep)*m_average_wall_potential) / (m_currentStep + 1);
    m_average_virial_correction = (m_virial_correction + (m_currentStep)*m_average_virial_correction) / (m_currentStep + 1);
    if (m_compute_pressure) {
        // N1 (Nov 2026): P = (2 K + tr Xi) / (3 V), K = m_Ekin (Eh, all atoms), Xi in Eh, V in Bohr^3; printed in bar
        const double v_bohr3 = m_cell_volume_ang3 / CurcumaUnit::Length::BOHR3_TO_ANGSTROM3;
        m_pressure_bar = CurcumaUnit::Pressure::au_to_bar((2.0 * m_Ekin + m_virial_trace_eh) / (3.0 * v_bohr3));
        m_aver_pressure_bar = (m_pressure_bar + (m_currentStep)*m_aver_pressure_bar) / (m_currentStep + 1);
        m_density_gcm3 = CurcumaUnit::Pressure::amu_per_angstrom3_to_gcm3(m_total_mass_amu, m_cell_volume_ang3);
    }
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2): barostat set-up after the energy set-up (m_compute_pressure
// is on and the virial request accepted by now).
bool SimpleMD::setupBarostat()
{
    // WP-PERIODIC-XTB G1: the native gfn1/gfn2 on CUDA compute virial and cell update on the host (xtbInstance()), so
    // only the GFN-FF GPU hybrid is refused here.
    // GPU_PERIODIC_GAPS A1 (Nov 2026): the GFN-FF CUDA hybrid (gpu_periodic, coulomb_ewald) carries the atomic virial
    // (device terms + host Ewald) and follows GFNFF::updateCell on its host instance, so it is accepted like the CPU
    // method; a GPU GFN-FF without a periodic energy (S1 with coulomb_ewald false) stays refused below.
    const bool gpu_requested = m_defaults.value("gpu", std::string("none")) != "none" || m_config.get<std::string>("gpu", "none") != "none";
    const bool native_xtb = m_interface && m_interface->Interface() && m_interface->Interface()->xtbInstance();
    const bool gfnff_periodic = m_interface && m_interface->Interface() && m_interface->Interface()->gfnffInstance()
        && m_interface->hasPeriodicEnergy();
    if (gpu_requested && !native_xtb && !gfnff_periodic) {
        CurcumaLogger::error("barostat: not available with -gpu for this method (no periodic energy with an atomic virial); run on the CPU");
        return false;
    }
    if (m_wall_type != 0) {
        CurcumaLogger::error("barostat: not available together with a wall potential (the walls do not scale with the cell)");
        return false;
    }
    if (m_tau_p <= 0.0 || m_compressibility <= 0.0) {
        CurcumaLogger::error("barostat: tau_p and compressibility must be positive");
        return false;
    }
    // N2: GFN-FF freezes its evaluation radii for the cell changes; WP-PERIODIC-XTB P4: the native gfn1/gfn2 rebuild
    // their image lists and Ewald parameters from the cell at every call (nothing to freeze, no cutoff limit).
    GFNFF* gfnff = m_interface->Interface() ? m_interface->Interface()->gfnffInstance() : nullptr;
    if (!m_periodic_energy || !m_interface->Interface()) {
        CurcumaLogger::error("barostat: needs a periodic native CPU energy (gfnff with a unit cell and coulomb_ewald, or gfn1/gfn2 with a unit cell)");
        return false;
    }
    if (gfnff) {
        try {
            gfnff->freezeCutoffsForCellChanges(0.15);
        } catch (const std::exception& e) {
            CurcumaLogger::error(std::string("barostat: ") + e.what());
            return false;
        }
    }
    if (m_barostat_type == BarostatType::CRescale) {
        CitationRegistry::cite("crescale");
        auto thermo_it = thermostat_map.find(m_thermostat);
        if (thermo_it != thermostat_map.end() && thermo_it->second == ThermostatType::None && m_verbosity >= 1)
            CurcumaLogger::warn("barostat crescale without a thermostat: the stochastic cell rescaling samples the "
                                "isothermal-isobaric ensemble only together with a thermostat (NVE + barostat is not an ensemble)");
    } else {
        CitationRegistry::cite("berendsen");
    }
    if (m_verbosity >= 1) {
        const auto big = m_interface->largestActiveCutoffBohr();
        CurcumaLogger::info(fmt::format("barostat {}: P0 {:.5f} bar, tau_p {:.1f} fs, compressibility {:.3e} 1/bar, every {} steps "
                                        "(coupling time step {:.2f} fs); cell edge {:.4f} A, limit L_min > {:.4f} A ({})",
            m_barostat_type == BarostatType::CRescale ? "crescale" : "berendsen", m_pressure0_bar, m_tau_p, m_compressibility,
            m_pcoupl_interval, m_pcoupl_interval * m_dT, m_cell_edge_ang,
            2.0 * big.second * CurcumaUnit::Length::BOHR_TO_ANGSTROM, big.first));
    }
    return true;
}

/* Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2): isotropic pressure coupling.
 *
 * Both barostats act on the logarithmic volume strain eps = d ln V every N = pcoupl_interval steps with the
 * coupling time step Dt = N dt, using the full instantaneous pressure of the step just finished,
 *     P = (2 K + tr Xi) / (3 V)      (K: kinetic energy of all atoms after the thermostat, Xi: atomic virial of
 *                                      the periodic GFN-FF energy at the positions of this step, N1),
 * then scale the cell edges and EVERY atom position about the origin by mu = exp(eps/3) (atomic scaling,
 * consistent with the atomic virial Xi = -dE/d(strain) at fixed fractional coordinates of every atom).
 *
 * Berendsen (Berendsen, Postma, van Gunsteren, DiNola, Haak, J. Chem. Phys. 81, 3684 (1984), eq. 32-33):
 *     mu^3 = 1 - (Dt / tau_p) beta (P0 - P)
 * with the isothermal compressibility beta (1/bar), target P0; velocities unchanged. Weak coupling: the volume
 * relaxes with tau_p but its fluctuations are suppressed (no ensemble).
 *
 * Stochastic cell rescaling, "C-rescale" (Bernetti and Bussi, J. Chem. Phys. 153, 114107 (2020), arXiv:2006.09250;
 * the isotropic equations as written here are taken from the WP order and from memory, NOT checked against the
 * paper's text -- the one web search allowed for this work did not return them; they agree with the GROMACS
 * implementation as remembered):
 *     d eps = -(beta / tau_p) (P0 - P) dt  +  sqrt(2 kB T beta / (V tau_p)) dW,      eps = ln V,
 * integrated over Dt with the Wiener increment dW = sqrt(Dt) xi, xi ~ N(0, 1) from the seeded MD generator
 * (reproducible with -seed; drawn after the thermostat's numbers of the same step); T is the thermostat target
 * temperature. Positions scale by exp(eps/3), momenta (velocities) by exp(-eps/3). The volume-dependent noise
 * (Ito form) gives the stationary density V exp(-beta_T (H + P0 V)) in (r, p, eps), i.e. exp(-beta_T (H + P0 V))
 * in (r, p, V): the isothermal-isobaric ensemble, whose ideal-gas limit is <V> = (N + 1) kB T / P0 with the
 * relative variance 1/(N + 1) (checked in ctest pbc_npt_idealgas). The first-order Berendsen drift and the
 * noise are both O(Dt): one Euler-Maruyama step per coupling.
 *
 * Placement in the velocity-Verlet step (both barostats): kick - drift - force(x_{n+1}) - kick - thermostat -
 * barostat. The forces kept for the first half-kick of the next step are those of the unscaled x_{n+1}; the
 * cell and the positions are scaled by the same mu (|mu - 1| ~ 1e-4 per coupling at the default settings), so
 * the error of using them at mu x_{n+1} is of the order of the Berendsen scheme itself (as in GROMACS, which
 * does not recompute the forces after the scaling either). No extra energy evaluation, and without a barostat
 * the step is bitwise the N1 step.
 *
 * Units: positions and cell in Angstrom, K in Eh, P in bar; kB T beta / V = au_to_bar(kB T) [bar Bohr^3] x beta
 * [1/bar] / V [Bohr^3] is dimensionless.
 */
bool SimpleMD::applyBarostat()
{
    const double dt_p = m_pcoupl_interval * m_dT;  // fs, same unit as tau_p
    const double P = m_pressure_bar;               // bar, this step (AverageQuantities())
    double mu = 1.0, eps = 0.0;
    bool scale_velocities = false;
    if (m_barostat_type == BarostatType::Berendsen) {
        const double mu3 = 1.0 - (dt_p / m_tau_p) * m_compressibility * (m_pressure0_bar - P);
        if (!(mu3 > 0.0) || !std::isfinite(mu3)) {
            CurcumaLogger::error(fmt::format("barostat berendsen: mu^3 = {:.4e} at step {} (P = {:.2f} bar): the coupling is too strong "
                                             "for this pressure; raise tau_p or lower compressibility", mu3, m_step, P));
            m_unstable = true;
            return false;
        }
        mu = std::cbrt(mu3);
        eps = 3.0 * std::log(mu);
    } else {
        const double v_bohr3 = m_cell_volume_ang3 / CurcumaUnit::Length::BOHR3_TO_ANGSTROM3;
        const double kT_bar_bohr3 = CurcumaUnit::Pressure::au_to_bar(kb_Eh * m_T0);  // kB T as pressure x volume
        const double drift = -(m_compressibility / m_tau_p) * (m_pressure0_bar - P) * dt_p;
        const double noise = std::sqrt(2.0 * kT_bar_bohr3 * m_compressibility * dt_p / (v_bohr3 * m_tau_p)) * m_baro_norm(m_rng);
        eps = drift + noise;
        if (!std::isfinite(eps)) {
            CurcumaLogger::error(fmt::format("barostat crescale: non-finite strain at step {} (P = {:.2f} bar)", m_step, P));
            m_unstable = true;
            return false;
        }
        mu = std::exp(eps / 3.0);
        scale_velocities = true;
    }

    const Eigen::Matrix3d old_cell = m_molecule.getUnitCell();
    const Eigen::Matrix3d new_cell = old_cell * mu;
    m_eigen_geometry *= mu;  // every atom about the origin (a lattice point): fixed fractional coordinates
    try {
        m_interface->setUnitCell(new_cell);  // GFNFF::updateCell: cutoff check, Ewald lattice, lists, caches
    } catch (const std::exception& e) {
        // The last valid state is the unscaled one: restore it, save it, stop.
        m_eigen_geometry /= mu;
        m_molecule.setGeometry(m_eigen_geometry);
        // Dec 2026 (triclinic stage 5): a skewed cell is limited by its smallest perpendicular width w_min (reduced cell),
        // not by its shortest edge; for a rectangular cell both are L_min.
        std::string werr;
        const PBCUtils::CellGeometry gnew = PBCUtils::makeCellGeometry(new_cell * CurcumaUnit::Length::ANGSTROM_TO_BOHR, werr);
        const double l_new = m_skewed_cell && gnew.active
            ? gnew.minWidth()
            : std::min({ new_cell.col(0).norm(), new_cell.col(1).norm(), new_cell.col(2).norm() }) * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
        const auto big = m_interface ? m_interface->largestActiveCutoffBohr() : std::pair<std::string, double>{ "", 0.0 };
        const std::string restart_name = snapshotPath(Basename() + ".npt_limit.json");
        {
            std::ofstream restart_file(restart_name);
            json restart;
            restart[MethodName()[0]] = WriteRestartInformation();
            restart_file << restart << std::endl;
        }
        CurcumaLogger::error(fmt::format("NPT: cell shrank below the cutoff limit {}={:.4f} Bohr (needs > {:.4f} Bohr, {}) at step {} "
                                         "(t = {:.2f} fs, mu = {:.6f}, P = {:.2f} bar); restart written: {}. Reason: {}",
            m_skewed_cell ? "w_min" : "L", l_new, 2.0 * big.second, big.first, m_step, m_currentStep, mu, P, restart_name, e.what()));
        return false;
    }
    m_molecule.setUnitCell(new_cell, true);
    m_molecule.setGeometry(m_eigen_geometry);
    if (scale_velocities) {
        m_eigen_velocities /= mu;
        EKin();  // K and T of the scaled momenta (the status line and <Ekin> of this step show the scaled values)
        m_ekin_pre_thermostat = m_Ekin;
    }
    m_cell_volume_ang3 = std::abs(new_cell.determinant());
    m_cell_edge_ang = std::min({ new_cell.col(0).norm(), new_cell.col(1).norm(), new_cell.col(2).norm() });
    m_density_gcm3 = CurcumaUnit::Pressure::amu_per_angstrom3_to_gcm3(m_total_mass_amu, m_cell_volume_ang3);
    m_last_cell_scale = mu;
    ++m_pcoupl_events;
    if (m_verbosity >= 3)
        CurcumaLogger::info(fmt::format("barostat: step {} P {:.2f} bar, eps {:+.3e}, mu {:.6f}, L {:.5f} A, V {:.3f} A^3, rho {:.5f} g/cm^3",
            m_step, P, eps, mu, m_cell_edge_ang, m_cell_volume_ang3, m_density_gcm3));
    return true;
}

std::string SimpleMD::trajectoryComment() const
{
    std::string c = m_molecule.Header();
    while (!c.empty() && (c.back() == '\n' || c.back() == '\r'))
        c.pop_back();
    const Eigen::Matrix3d cell = m_molecule.getUnitCell();
    // Claude Generated (Dec 2026, triclinic stage 0a): the real lattice parameters (columns are the lattice vectors)
    const std::vector<double> p = PBCUtils::getLatticeParameters(cell);
    c += fmt::format(" unitcell {:.6f} {:.6f} {:.6f} {:.6f} {:.6f} {:.6f}", p[0], p[1], p[2], p[3], p[4], p[5]);
    return c;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1)
void SimpleMD::readVirial()
{
    // N1 (GFN-FF) and WP-PERIODIC-XTB P4 (native gfn1/gfn2) through EnergyCalculator
    EnergyCalculator* ec = m_interface;
    if (!ec || !ec->virialValid())
        throw std::runtime_error("compute_pressure: the energy of this step carries no atomic virial (not a periodic energy "
                                 "with a virial: CPU gfnff/gfn1/gfn2 with a cell, or the GFN-FF CUDA hybrid -gfnff.gpu_periodic true); "
                                 "run without compute_pressure");
    m_virial_trace_eh = ec->virial().trace();
    // gpu_box S1 (revgfnff, Nov 2026; merge Nov 24, 2026: GFN-FF only): -gfnff.dev_virial_dump true (former CURCUMA_GFNFF_VIRIAL_DUMP=1) prints the
    // tensor and its per-term traces (Eh, full precision) on stderr at every read, for CPU/GPU comparisons;
    // diagnostics only, no effect on the run.
    static const bool dump = curcuma::gfnff::devflag("dev_virial_dump");
    GFNFF* gfnff = (dump && ec->Interface()) ? ec->Interface()->gfnffInstance() : nullptr;
    if (gfnff && gfnff->virialValid()) {
        const Eigen::Matrix3d x = gfnff->virial();
        const FFVirialComponents* c = gfnff->virialComponents();
        fmt::print(stderr, "VIRIAL step={} xx={:.15e} xy={:.15e} xz={:.15e} yx={:.15e} yy={:.15e} yz={:.15e} zx={:.15e} zy={:.15e} zz={:.15e}\n",
                   m_currentStep, x(0, 0), x(0, 1), x(0, 2), x(1, 0), x(1, 1), x(1, 2), x(2, 0), x(2, 1), x(2, 2));
        if (c)
            fmt::print(stderr, "VIRTERM step={} bond={:.15e} angle={:.15e} dihedral={:.15e} inversion={:.15e} stors={:.15e} disp={:.15e} "
                               "disp_tail={:.15e} tail_lrc={:.15e} rep={:.15e} coul={:.15e} coul_bg={:.15e} hb={:.15e} xb={:.15e} "
                               "batm={:.15e} atm={:.15e} cn={:.15e} share={:.15e} over={:.15e} hbcoop={:.15e} hbq={:.15e} ionq2={:.15e}\n",
                       m_currentStep, c->bond.trace(), c->angle.trace(), c->dihedral.trace(), c->inversion.trace(),
                       c->stors.trace(), c->dispersion.trace(), c->disp_tail.trace(), c->tail_lrc.trace(), c->repulsion.trace(),
                       c->coulomb.trace(), c->coulomb_bg.trace(), c->hbond.trace(), c->xbond.trace(), c->batm.trace(), c->atm.trace(),
                       (c->cn_bond + c->cn_dispersion + c->cn_coulomb).trace(), c->share.trace(), c->over_coord.trace(),
                       c->hbcoop.trace(), c->hbq.trace(), c->ionq2.trace());
    }
}

bool SimpleMD::WriteGeometry()
{
    bool result = true;
    Geometry geometry = m_molecule.getGeometry();
    for (int i = 0; i < m_natoms; ++i) {
        geometry(i, 0) = m_eigen_geometry.data()[3 * i + 0];
        geometry(i, 1) = m_eigen_geometry.data()[3 * i + 1];
        geometry(i, 2) = m_eigen_geometry.data()[3 * i + 2];
    }
    // K6 (Oct 2026): keep the state for the -rescue history in step(); unused otherwise.
    if (m_rescue)
        m_last_dump_state = TriggerWriteRestart();
    else
        TriggerWriteRestart();
    m_molecule.setGeometry(geometry);

    // Claude Generated (Nov 2025): Write VTF trajectory for CG systems
    if (m_is_cg_system && m_cg_write_vtf) {
        m_molecule.setEnergy(m_Epot);
        m_molecule.setName(std::to_string(m_currentStep));
        m_molecule.appendVTFFile(outputPath(Basename() + ".trj.vtf"));
    }

    if (m_writeXYZ) {
        m_molecule.setEnergy(m_Epot);
        m_molecule.setName(std::to_string(m_currentStep));
        if (m_barostat_type != BarostatType::None)  // N2: the frame carries its cell (it changes along the run)
            m_molecule.appendXYZFile(outputPath(Basename() + ".trj.xyz"), trajectoryComment());
        else
            m_molecule.appendXYZFile(outputPath(Basename() + ".trj.xyz"));
    }
    if (m_writeUnique) {
        if (m_unqiue->CheckMolecule(new Molecule(m_molecule))) {
            if (m_verbosity >= 1)
                CurcumaLogger::raw(" ** new structure was added **");
            PrintStatus();
            m_time_step = 0;
            m_unique_structures.push_back(new Molecule(m_molecule));
        }
    }
    return result;
}

void SimpleMD::None()
{
}

void SimpleMD::Berendson()
{
    double lambda = sqrt(1 + (m_dT / 2.0 * (m_T0 - m_T)) / (m_T * m_coupling));
    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_velocities.data()[3 * i + 0] *= lambda;
        m_eigen_velocities.data()[3 * i + 1] *= lambda;
        m_eigen_velocities.data()[3 * i + 2] *= lambda;
    }
}

#ifdef USE_Plumed
/* Claude Generated (Oct 2026): PLUMED ADDS its bias force to the array given to setForces, but
 * curcuma hands it the gradient, and the integrator moves along -gradient. Without the sign
 * change the bias acts with the wrong sign: a RESTRAINT repels (distance grows as cosh(w t))
 * and METAD hills attract, so the system is pinned where it already is. */
void SimpleMD::performPlumedCalc()
{
    m_eigen_gradient *= -1.0;
    plumed_cmd(m_plumedmain, "prepareCalc", NULL);
    plumed_cmd(m_plumedmain, "performCalc", NULL);
    m_eigen_gradient *= -1.0;
}
#endif

void SimpleMD::CSVR()
{
    double Ekin_target = 0.5 * kb_Eh * (m_T0)*m_dof;
    double c = exp(-(m_dT / 2.0 * m_respa) / m_coupling);
    // Claude Generated (Sep 2026): the instance RNG, not a shared function-local static.
    std::mt19937& gen = m_rng;
    // Lazy-reinit when m_dof changes (e.g. after RATTLE constraint setup): a stale distribution
    // with the wrong DOF produces wrong fluctuation widths in the CSVR rescaling.
    if (m_dof != m_csvr_last_dof) {
        // Claude Generated: Bussi 2007 (JCP 126, 014101) Eq. A7: R1 is drawn separately,
        // the remaining sum of squares is chi2(Nf-1), not chi2(Nf).
        m_csvr_chi = std::chi_squared_distribution<float>(static_cast<float>(std::max(1, static_cast<int>(m_dof) - 1)));
        m_csvr_last_dof = m_dof;
    }
    double R = m_csvr_norm(gen);
    double SNf = m_csvr_chi(gen);
    double alpha2 = c + (1 - c) * (SNf + R * R) * Ekin_target / (m_dof * m_Ekin) + 2 * R * sqrt(c * (1 - c) * Ekin_target / (m_dof * m_Ekin));
    m_Ekin_exchange += m_Ekin * (alpha2 - 1);
    double alpha = sqrt(alpha2);
    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_velocities.data()[3 * i + 0] *= alpha;
        m_eigen_velocities.data()[3 * i + 1] *= alpha;
        m_eigen_velocities.data()[3 * i + 2] *= alpha;
    }
    m_seed++;
}

void SimpleMD::Andersen()
{
    double probability = m_andersen * m_dT;
    std::uniform_real_distribution<double> uniform_dist(0.0, 1.0);
    for (size_t i = 0; i < m_natoms; ++i) {
        if (isHeld(static_cast<int>(i))) // Claude Generated (Dec 2026): no bath contact, width-0 draw is UB
            continue;
        if (uniform_dist(m_rng) < probability) {
            std::normal_distribution<double> distribution(0.0, std::sqrt(kb_Eh * m_T0 * m_eigen_inv_masses.data()[3 * i]));
            m_eigen_velocities.data()[3 * i + 0] = (m_eigen_velocities.data()[3 * i + 0] + distribution(m_rng)) / 2.0;
            m_eigen_velocities.data()[3 * i + 1] = (m_eigen_velocities.data()[3 * i + 1] + distribution(m_rng)) / 2.0;
            m_eigen_velocities.data()[3 * i + 2] = (m_eigen_velocities.data()[3 * i + 2] + distribution(m_rng)) / 2.0;
            m_seed += 3;
        }
    }
}
void SimpleMD::NoseHover()
{
    // Berechnung der kinetischen Energie
    double kinetic_energy = 0.0;
    for (int i = 0; i < m_natoms; ++i) {
        kinetic_energy += 0.5 * m_eigen_masses.data()[3 * i] * (m_eigen_velocities.data()[3 * i] * m_eigen_velocities.data()[3 * i] + m_eigen_velocities.data()[3 * i + 1] * m_eigen_velocities.data()[3 * i + 1] + m_eigen_velocities.data()[3 * i + 2] * m_eigen_velocities.data()[3 * i + 2]);
    }
    // Claude Generated (Sep 2026): see Verlet(). The Nose-Hoover chain propagates in the SAME
    // time unit as the integrator it scales, so it takes the converted step too. m_Q is an
    // ad-hoc energy scale (kb*T0*dof*100), so the chain's effective time constant carries this
    // unit; it is unchanged relative to the integrator, which is what matters for stability.
    const double dt = m_dT * CurcumaUnit::Constants::FS_TO_MD_TIME;
    // Update der Thermostatkette
    m_xi[0] += 0.5 * dt * (2.0 * kinetic_energy - m_dof * m_T0 * kb_Eh) / m_Q[0];
    for (int j = 1; j < m_chain_length; ++j) {
        m_xi[j] += 0.5 * dt * (m_Q[j - 1] * m_xi[j - 1] * m_xi[j - 1] - m_T0 * kb_Eh) / m_Q[j];
    }

    // Update der Geschwindigkeiten
    double scale = exp(-m_xi[0] * dt);
    for (int i = 0; i < m_natoms; ++i) {
        m_eigen_velocities.data()[3 * i + 0] *= scale;
        m_eigen_velocities.data()[3 * i + 1] *= scale;
        m_eigen_velocities.data()[3 * i + 2] *= scale;
    }

    // Rückwärts-Update der Thermostatkette
    for (int j = m_chain_length - 1; j >= 1; --j) {
        m_xi[j] += 0.5 * dt * (m_Q[j - 1] * m_xi[j - 1] * m_xi[j - 1] - m_T0 * kb_Eh) / m_Q[j];
    }
    m_xi[0] += 0.5 * dt * (2.0 * kinetic_energy - m_dof * m_T0 * kb_Eh) / m_Q[0];
}

// Claude Generated 2026 - see the header.
double SimpleMD::containerVolume() const
{
    // 1 = spheric, 2 = rect; anything else is no container. A wall whose bounds
    // are all still zero is auto-sized by the run and has no volume to report yet.
    if (m_wall_type == 1) {
        const double r = m_wall_spheric_radius;
        return r > 0.0 ? 4.0 / 3.0 * pi * r * r * r : 0.0;
    }
    if (m_wall_type == 2) {
        const double dx = m_wall_x_max - m_wall_x_min;
        const double dy = m_wall_y_max - m_wall_y_min;
        const double dz = m_wall_z_max - m_wall_z_min;
        if (dx > 0.0 && dy > 0.0 && dz > 0.0)
            return dx * dy * dz;
    }
    return 0.0;
}

double SimpleMD::density() const
{
    return m_molecule.Density(containerVolume());
}

json SimpleMD::Results() const
{
    json result;
    result["steps"] = m_step;
    result["time_fs"] = m_currentStep;
    result["potential_energy"] = m_Epot;
    result["kinetic_energy"] = m_Ekin;
    // Claude Generated (Sep 13, 2026): same convention as the printed table -
    // total_energy = Epot + Ekin + Wall, with potential_energy staying PURE force-field.
    // wall_energy is emitted only when a wall is configured, so a wall-free run's JSON is
    // unchanged (there the wall term is 0 anyway) and the three fields still add up.
    result["total_energy"] = m_Epot + m_Ekin + m_wall_potential;
    if (m_wall_type != 0)
        result["wall_energy"] = m_wall_potential;
    result["temperature"] = m_T;
    result["target_temperature"] = m_T0;
    // What the external potentials did. The work is the number a Jarzynski or
    // Crooks estimate is built from; the energy alone is origin-dependent for a
    // constant force.
    if (!m_external_potentials.empty()) {
        result["external_potentials"] = externalPotentials();
        double work = 0.0;
        for (const curcuma::ExternalPotential& potential : m_external_potentials)
            work += potential.work;
        result["external_work"] = work;
    }
    const double volume = containerVolume();
    if (volume > 0.0) {
        result["container_volume"] = volume;          // Angstrom^3
        result["density"] = m_molecule.Density(volume); // g/cm^3
    }
    // Claude Generated (Sep 2026): reactive-topology balance (only when GFN-FF runs in react mode)
    if (const GFNFF* g = (m_interface && m_interface->Interface()) ? m_interface->Interface()->gfnffInstance() : nullptr;
        g && g->topologyMode() == "react") {
        json react;
        react["formed"] = m_react_formed;
        react["broken"] = m_react_broken;
        react["rebuilds"] = m_react_rebuilds;
        react["bonds"] = g->reactiveBonds().size();
        react["dE_jump_kJ"] = m_react_dejump_kj;               // only the measured ones
        react["dE_jump_unavailable"] = m_react_dejump_unavailable; // rebuilds whose jump could not be measured
        result["react"] = react;
    }
    return result;
}

/* Claude Generated (Sep 2026, rev-gfnff WP0c): drain the GFN-FF react event list.
 * Cheap when nothing happened (one virtual call + an empty vector exchange). The log
 * lines use the same wording as the calculator's own, so scripts and the CLI tests
 * (cli_simplemd_14) read either source. */
void SimpleMD::flushReactEvents()
{
    ComputationalMethod* cm = m_interface ? m_interface->Interface() : nullptr;
    GFNFF* g = cm ? cm->gfnffInstance() : nullptr;
    if (!g || g->topologyMode() != "react")
        return;
    auto events = g->consumeReactEvents();
    if (events.empty())
        return;
    auto label = [&](int a) {
        const int z = (a >= 0 && a < static_cast<int>(m_atomtype.size())) ? m_atomtype[a] : 0;
        const std::string& sym = (z >= 1 && z < static_cast<int>(Elements::ElementAbbr.size())) ? Elements::ElementAbbr[z] : "?";
        return fmt::format("{}{}", sym, a + 1);
    };
    for (const auto& ev : events) {
        ++m_react_rebuilds;
        m_react_formed += static_cast<long>(ev.formed.size());
        m_react_broken += static_cast<long>(ev.broken.size());
        // Claude Generated (Sep 12, 2026): a jump that could not be measured (the first event of a
        // run has no previous-step state) is reported as "n/a" and left out of the statistics; a 0.0
        // would bias the median.
        const bool finite = std::isfinite(ev.de_jump_eh);
        const double de_kj = finite ? ev.de_jump_eh * CurcumaUnit::Energy::HARTREE_TO_KJMOL : 0.0;
        if (finite)
            m_react_dejump_kj.push_back(de_kj);
        else
            ++m_react_dejump_unavailable;
        if (m_verbosity >= 1) {
            for (const auto& [i, j] : ev.formed)
                CurcumaLogger::result(fmt::format("REACT bond formed: {}-{} (t = {:.1f} fs)", label(i), label(j), m_currentStep));
            for (const auto& [i, j] : ev.broken)
                CurcumaLogger::result(fmt::format("REACT bond broken: {}-{} (t = {:.1f} fs)", label(i), label(j), m_currentStep));
            CurcumaLogger::result(finite ? fmt::format("REACT rebuild #{}: {} bonds, dE_jump = {:.6f} Eh ({:+.1f} kJ/mol)",
                                      m_react_rebuilds, g->reactiveBonds().size(), ev.de_jump_eh, de_kj)
                                        : fmt::format("REACT rebuild #{}: {} bonds, dE_jump = n/a (no previous-step state)",
                                              m_react_rebuilds, g->reactiveBonds().size()));
        }
    }
}

/* Claude Generated (Oct 2026) - Hydrogen-bond log by GFN-FF triple energy.
 *
 * Opt-in (hb_log_frequency > 0). The triples are the A-H...B candidates GFN-FF evaluates anyway;
 * their single energies are recorded by the force field (GFNFF::setRecordHBondEnergies) and counted
 * here when below hb_log_energy_limit. Recording does not change the dynamics (the same terms are
 * summed as before). Only GFN-FF has such triples; with another method the log is refused. */
void SimpleMD::SetupHydrogenBondLog()
{
    GFNFF* gfnff = (m_interface && m_interface->Interface()) ? m_interface->Interface()->gfnffInstance() : nullptr;
    if (!gfnff) {
        CurcumaLogger::error("hb_log_frequency needs the gfnff method (hydrogen-bond triples); the hydrogen-bond log is off");
        return;
    }
    m_hb_log_a = curcuma::resolveSelection(m_molecule, m_config.get<std::string>("hb_log_selection"));
    m_hb_log_b = curcuma::resolveSelection(m_molecule, m_config.get<std::string>("hb_log_selection_b"));
    if ((!m_config.get<std::string>("hb_log_selection").empty() && m_hb_log_a.empty())
        || (!m_config.get<std::string>("hb_log_selection_b").empty() && m_hb_log_b.empty())) {
        CurcumaLogger::error("hb_log_selection / hb_log_selection_b matched no atoms; the hydrogen-bond log is off");
        return;
    }
    m_hb_log_file.open(outputPath(Basename() + ".hbonds.csv"));
    if (!m_hb_log_file.is_open()) {
        CurcumaLogger::error("cannot write " + outputPath(Basename() + ".hbonds.csv") + "; the hydrogen-bond log is off");
        return;
    }
    m_hb_log_file << "step,time_fs,hbonds_total,a_donates,b_donates,energy_sum_kj_mol\n";
    gfnff->setRecordHBondEnergies(true);
    m_hb_log_gfnff = gfnff;
}

void SimpleMD::LogHydrogenBonds()
{
    const std::vector<GFNFFHBondEnergy> triples = m_hb_log_gfnff->hydrogenBondEnergies();
    if (triples.empty() && !m_hb_log_warned_empty) {
        CurcumaLogger::warn("hydrogen-bond log: no GFN-FF triples recorded (no candidates, or the force field does not record them)");
        m_hb_log_warned_empty = true;
    }
    const curcuma::HBondEnergyCount c = curcuma::classifyHBondEnergies(
        triples, static_cast<int>(m_natoms), m_hb_log_a, m_hb_log_b, m_hb_log_limit_kj);
    m_hb_log_file << m_step << "," << m_currentStep << "," << c.count.total() << "," << c.count.aDonates << ","
                  << c.count.bDonates << "," << c.energySumKJ << "\n";
    m_hb_log_file.flush();
}
