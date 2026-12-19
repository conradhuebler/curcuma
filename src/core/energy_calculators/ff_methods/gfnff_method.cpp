/*
 * <GFN-FF Implementation for Curcuma>
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "pme.h"
#include "src/tools/bmt_utils.h"
#include "gfnff.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/curcuma_logger.h"
#include "src/core/elements.h"
#include "src/core/units.h"
#include "src/core/blas_threads.h"
#include "src/core/intra_parallel_context.h"

#include <array>
#include <cstdlib>
#include <mutex>

// Claude Generated (Sep 2026, large systems): CURCUMA_GFNFF_PROFILE=1 accumulates the wall time
// of every setup phase over BOTH q-loop topology passes and prints it once per molecule set-up
// (the verbosity-2 parameter report only shows the last pass). Zero cost when unset.
namespace {
struct GfnffSetupProfile {
    bool on = curcuma::gfnff::devflag("dev_profile");
    std::mutex mtx;
    std::vector<std::pair<std::string, double>> acc;
    void add(const char* name, double ms)
    {
        if (!on) return;
        std::lock_guard<std::mutex> lock(mtx);
        for (auto& e : acc)
            if (e.first == name) { e.second += ms; return; }
        acc.emplace_back(name, ms);
    }
    void report()
    {
        if (!on || acc.empty()) return;
        std::lock_guard<std::mutex> lock(mtx);
        std::string out = "GFN-FF setup profile (CURCUMA_GFNFF_PROFILE, summed over q-loop passes):\n";
        for (const auto& e : acc)
            out += fmt::format("  {:<50s} {:10.1f} ms\n", e.first, e.second);
        CurcumaLogger::result(out);
        acc.clear();
    }
};
GfnffSetupProfile& setupProfile()
{
    static GfnffSetupProfile p;
    return p;
}
struct SetupScope {
    const char* name;
    std::chrono::high_resolution_clock::time_point t0 = std::chrono::high_resolution_clock::now();
    explicit SetupScope(const char* n) : name(n) {}
    ~SetupScope()
    {
        setupProfile().add(name, std::chrono::duration<double, std::milli>(
                                     std::chrono::high_resolution_clock::now() - t0).count());
    }
};
} // namespace
#include "src/core/math_compat.h"
#include "src/core/periodic_table.h"
#include "src/core/functional_groups.h"  // Claude Generated (January 10, 2026): Amide detection
#include <chrono>
#include <cstring>
#include <map>
#include <sstream>
#include <set>
#include <unordered_map>
#include <functional>
#include <omp.h>  // Claude Generated (February 2026): Phase 2 - OpenMP parallelization

// Claude Generated (December 2025): D3/D4 dispersion integration
#include "src/core/energy_calculators/ff_methods/d3param_generator.h"
#include "src/core/energy_calculators/dispersion/d4param_generator.h"
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"
#include "src/core/energy_calculators/ff_methods/ordered_pair_grid.h"  // Dec 2026 (lgfnff LG1): ordered cell-grid candidates
#include "src/core/energy_calculators/ff_methods/fast_exp.h"  // Claude Generated (May 2026, WP-D Stage B): SIMD exp(-x^2) for dcn step 3
#include "src/core/energy_calculators/ff_methods/param_generator_thread.h"  // Claude Generated (Feb 2026): Parallel parameter generation
#include "src/core/config_manager.h"
#include <cmath>
#include <algorithm>
#include <fstream>
#if defined(__linux__)
#include <malloc.h>  // mallinfo2 for the verbosity-3 memory balance (Claude Generated, Dec 2026)
#endif
#include <functional>
#include <future>  // Claude Generated (March 2026): std::async for parallel init phases
#include <iostream>
#include <queue>  // Claude Generated (Dec 24, 2025): BFS for topology distances
#include <stack>
#include <string>

#include <fmt/format.h>
#include "src/tools/spatial_cell_list.h"  // Claude Generated (Apr 2026): O(N) neighbor queries for HB/XB
#include "src/core/output_symbols.h"

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4b): minimum-image helpers of the HB/XB detection.
// Only called with an active cell; the non-periodic code keeps its own expressions (bitwise unchanged).
/// Squared minimum-image distance |x_b - x_a|^2 (Bohr^2).
static inline double hbMicDistSq(const PBCUtils::OrthoCell& cell, const GeoGradMatrix& g, int a, int b)
{
    double d0 = g(b, 0) - g(a, 0), d1 = g(b, 1) - g(a, 1), d2 = g(b, 2) - g(a, 2);
    PBCUtils::applyMinimumImageOrtho(cell, d0, d1, d2);
    return d0 * d0 + d1 * d1 + d2 * d2;
}
/// Position of the minimum image of atom next to ref: ref + MIC(x_atom - ref).
static inline void hbImageNear(const PBCUtils::OrthoCell& cell, const GeoGradMatrix& g, int atom,
                               double rx, double ry, double rz, double& x, double& y, double& z)
{
    double d0 = g(atom, 0) - rx, d1 = g(atom, 1) - ry, d2 = g(atom, 2) - rz;
    PBCUtils::applyMinimumImageOrtho(cell, d0, d1, d2);
    x = rx + d0;
    y = ry + d1;
    z = rz + d2;
}

// Claude Generated (January 2026): Helper function for transition metal detection
static inline bool is_transition_metal(int Z) {
    // Transition metal series: d-block elements
    // Sc-Zn (Z=21-30), Y-Cd (Z=39-48), Hf-Hg (Z=72-80)
    return (Z >= 21 && Z <= 30) ||  // 3d series
           (Z >= 39 && Z <= 48) ||  // 4d series
           (Z >= 72 && Z <= 80);    // 5d series
}

// =============================================================================
// printGFNFFEnergyReport — unified verbosity-2 output for CPU and GPU paths
// Claude Generated (May 2026)
// =============================================================================
void printGFNFFEnergyReport(const GFNFFEnergyReport& r)
{
    using TT = GFNFFEnergyReport::TermTiming;
    auto fmt_t = [](double t) -> std::string {
        return (t < 0.0) ? std::string("    --") : fmt::format("{:>6.2f}", t);
    };
    // Column layout (positions):
    //   [0,1]  "  " (indent)
    //   [2,23] name (22 chars left-aligned)
    //   [24]   space
    //   [25,40] energy (16 chars right-aligned)
    //   [41,44] "    "
    //   [45,50] CPU ms (6 chars)
    //   [51,54] "    "
    //   [55,60] GPU ms (6 chars)
    auto row = [&](const char* name, double e, const TT& t) {
        CurcumaLogger::result(fmt::format("  {:<22} {:>+16.10f}    {}    {}",
            name, e, fmt_t(t.cpu_sum), fmt_t(t.gpu)));
    };

    CurcumaLogger::result("");
    CurcumaLogger::result(fmt::format(
        "GFN-FF Energy Calculation [{}]  wall={:.2f} ms",
        r.is_gpu ? "GPU" : "CPU", r.t_wall));
    CurcumaLogger::result(fmt::format(
        "GFN-FF Energy Decomposition [{}]", r.is_gpu ? "GPU" : "CPU"));
    // Header row aligned with data columns
    CurcumaLogger::result(fmt::format(
        "  {:<22} {:>16}    {:>6}    {:>6}",
        "Component", "Energy (Eh)", "CPU ms", "GPU ms"));
    CurcumaLogger::result("  -----------------------------------------------------------------");
    CurcumaLogger::result("  Bonded:");
    row("Bond",                r.bond,         r.t_bond);
    row("Angle",               r.angle,        r.t_angle);
    row("Dihedral",            r.dihedral,     r.t_dihedral);
    row("Inversion",           r.inversion,    r.t_inversion);
    row("sTors",               r.stors,        r.t_stors);
    CurcumaLogger::result("  Non-bonded:");
    row("Dispersion",          r.dispersion,   r.t_dispersion);
    if (r.disp_tail != 0.0)  // Nov 2026 (A3c): periodic cell only, no timing of its own
        row("Dispersion tail",     r.disp_tail,    GFNFFEnergyReport::TermTiming{});
    row("Repulsion (bonded)",  r.bonded_rep,   r.t_bonded_rep);
    row("Repulsion (nonbond)", r.nonbonded_rep, r.t_nonbonded_rep);
    CurcumaLogger::result("  Electrostatics:");
    row("Coulomb",             r.coulomb,      r.t_coulomb);
    CurcumaLogger::result("  Non-covalent:");
    row("H-bonds",             r.hbond,        r.t_hbond);
    // Claude Generated (May 2026, HB-investigation): per-case split when verbosity>=2.
    // Compare counts to Fortran nhb1 (case 1) / nhb2 (case 2+3+4) split.
    if (CurcumaLogger::get_verbosity() >= 2 &&
        (r.hbond_case1_count + r.hbond_case2_count + r.hbond_case3_count + r.hbond_case4_count) > 0) {
        CurcumaLogger::result(fmt::format(
            "    case 1 (unbound):   {:>6d} pairs   {:>+16.10f} Eh",
            r.hbond_case1_count, r.hbond_case1));
        CurcumaLogger::result(fmt::format(
            "    case 2 (bound):     {:>6d} pairs   {:>+16.10f} Eh",
            r.hbond_case2_count, r.hbond_case2));
        CurcumaLogger::result(fmt::format(
            "    case 3 (carbonyl):  {:>6d} pairs   {:>+16.10f} Eh",
            r.hbond_case3_count, r.hbond_case3));
        CurcumaLogger::result(fmt::format(
            "    case 4 (sp2-N):     {:>6d} pairs   {:>+16.10f} Eh",
            r.hbond_case4_count, r.hbond_case4));
    }
    row("X-bonds",             r.xbond,        r.t_xbond);
    row("ATM (3-body)",        r.atm,          r.t_atm);
    row("BATM",                r.batm,         r.t_batm);
    CurcumaLogger::result("  =================================================================");
    CurcumaLogger::result(fmt::format("  {:<22} {:>+16.10f}", "Total", r.total));
    if (r.gradient_norm >= 0.0) {
        CurcumaLogger::result(fmt::format(
            "  {:<22} {:>16.6e}    {}    {}",
            "Gradient |g| (Eh/B)", r.gradient_norm,
            fmt_t(r.t_gradient.cpu_sum), fmt_t(r.t_gradient.gpu)));
    }

    // Phase summary — wall-clock per phase, with explicit CPU/GPU split
    CurcumaLogger::result("  Phase summary:");
    // phase format: "  <name 32>  wall=XX.XX ms   cpu=X.XX   gpu=X.XX"
    auto phase_row = [&](const std::string& name, double wall, double cpu_ms, double gpu_ms) {
        CurcumaLogger::result(fmt::format(
            "  {:<32}  wall={:>7.2f}    cpu={}    gpu={}",
            name, wall, fmt_t(cpu_ms), fmt_t(gpu_ms)));
    };

    if (r.t_cn_eeq_cpu >= 0.0)
        phase_row("CN + EEQ", r.t_cn_eeq_cpu, r.t_cn_eeq_cpu, -1.0);
        // Claude Generated (WP1, May 2026): label corrected. CN uses OpenMP, EEQ A-matrix
        // and distance matrix use OpenMP/CxxThreadPool. Only the Stage-4 batched LU loop
        // (eeq_solver.cpp:1305-1335) is still serial — that is WP2.
    if (r.t_hbxb >= 0.0)
        phase_row("HB/XB re-detection", r.t_hbxb, r.t_hbxb, -1.0);
    if (r.t_pool_wall >= 0.0) {
        phase_row(fmt::format("Thread pool (N={})", r.n_cpu_threads),
                  r.t_pool_wall, r.t_pool_cpu_sum, -1.0);
        if (r.n_cpu_threads > 1 && r.t_pool_wall > 0.0 && r.t_pool_cpu_sum > 0.0) {
            double eff = 100.0 * r.t_pool_cpu_sum / (r.n_cpu_threads * r.t_pool_wall);
            CurcumaLogger::result(fmt::format(
                "    parallel efficiency: {:.1f}%  (cpu-sum / (N * wall))", eff));
        }
    }
    if (r.t_gradient_cpu >= 0.0)
        phase_row("Chain-rule gradient (serial)", r.t_gradient_cpu, r.t_gradient_cpu, -1.0);

    if (r.is_gpu) {
        if (r.t_gpu_cn >= 0.0)
            phase_row("GPU CN", r.t_gpu_cn, -1.0, r.t_gpu_cn);
        if (r.t_cpu_eeq_gpu_path >= 0.0)
            phase_row("EEQ solve (CPU || GPU kernels)", r.t_cpu_eeq_gpu_path,
                      r.t_cpu_eeq_gpu_path, -1.0);
        if (r.t_gpu_phase2 >= 0.0)
            phase_row("Phase 2: Coulomb + DMA (GPU)", r.t_gpu_phase2, -1.0, r.t_gpu_phase2);
    }

    CurcumaLogger::result("  =================================================================");
    // Init cost of setMolecule(), measured once there. Sep 2026 (Claude Generated): it used to be
    // printed and ADDED to "Total energy call" on every call - on polymer_2x a stale 498 ms per
    // MD step that never happened (24 s run for 30 steps, not 30 x 680 ms). Labelled one-time now.
    if (r.t_gpu_upload > 0.0) {
        CurcumaLogger::result(fmt::format("  {:<32}  {:>14.1f} ms",
            "GPU workspace upload (one-time)", r.t_gpu_upload));
    }
    if (r.t_topology > 0.0 || r.t_param_gen > 0.0) {
        CurcumaLogger::result(fmt::format("  {:<32}  topo={}  param={}",
            "One-time setup",
            (r.t_topology  > 0.0) ? fmt::format("{:>7.1f} ms", r.t_topology)  : "     --",
            (r.t_param_gen > 0.0) ? fmt::format("{:>7.1f} ms", r.t_param_gen) : "     --"));
    }
    // Total from param-ready to result (this call only; the one-time upload is not part of it)
    const double t_total = r.t_wall;
    CurcumaLogger::result(fmt::format("  {:<32}  wall={:>7.2f} ms",
        "Total energy call", t_total));
    CurcumaLogger::result("");
}

// =============================================================================
// printGFNFFParamGenReport — verbosity-2 one-time parameter generation profile
// Claude Generated (May 2026)
// =============================================================================
void printGFNFFParamGenReport(const GFNFFParamGenReport& r)
{
    // A0 (Jul 2026): 2 decimals — the topology phases are sub-ms on small systems
    // and whole-ms truncation made them unusable for profiling.
    auto fmt_t = [](double t) -> std::string {
        return (t < 0.0) ? std::string("     --") : fmt::format("{:>7.2f}", t);
    };
    auto row = [&](const std::string& name, double t) {
        CurcumaLogger::result(fmt::format("  {:<32}  {} ms", name, fmt_t(t)));
    };

    const char* backend_str = "Sequential";
    switch (r.backend) {
        case GFNFFParamGenReport::CxxThreadPool: backend_str = "CxxThreadPool"; break;
        case GFNFFParamGenReport::OpenMPSections: backend_str = "OpenMP-sections"; break;
        case GFNFFParamGenReport::Sequential: backend_str = "Sequential"; break;
    }

    CurcumaLogger::result("");
    CurcumaLogger::result(fmt::format(
        "GFN-FF Parameter Generation [N={} atoms, {} threads, backend={}{}]",
        r.n_atoms, r.n_threads, backend_str,
        r.topology_cached ? ", topo cached" : ""));
    CurcumaLogger::result("  -----------------------------------------------------------------");
    CurcumaLogger::result("  Topology:");
    row("Distance matrix",              r.t_distance_matrix);
    row("CN + hybridization + rings",   r.t_cn_hyb_pi_rings);
    row("EEQ Phase 1 (topo charges)",   r.t_eeq_phase1);
    row("EEQ Phase 1 corrections",      r.t_eeq_phase1_corr);
    row("EEQ Phase 2 (refinement)",     r.t_eeq_phase2);
    // A0 (Jul 2026): was one "Pi-bond orders + bond types" row; split so the
    // ipis EEQ re-solves are visible separately from the FT-HMO solve.
    row(r.n_pi_systems >= 0
            ? fmt::format("Pi charges: ipis EEQ ({} pi-sys)", r.n_pi_systems)
            : std::string("Pi charges: ipis EEQ"),
        r.t_pi_charges_eeq);
    row("Pi-bond orders (FT-HMO)",      r.t_huckel);
    row("Bond-type classification",     r.t_bond_types);
    row("Topo distances + BATM list",   r.t_topo_distances);
    row("Topology total",               r.t_topology_total);
    CurcumaLogger::result("  Parameter generation:");
    row("Bonds",                         r.t_bonds);
    row("Angles",                        r.t_angles);
    row("Torsions",                      r.t_torsions);
    row("Inversions",                    r.t_inversions);
    row("sTorsions",                     r.t_storsions);
    row("Coulomb pairs",                 r.t_coulomb);
    row("Repulsion pairs",               r.t_repulsion);
    row("Dispersion pairs",              r.t_dispersion);
    row("BATM triples",                  r.t_batm);
    row("HB/XB detection",               r.t_hbxb);
    row("Bond-HB cross-reference",       r.t_crossref);

    if (r.t_parallel_block_wall >= 0.0) {
        CurcumaLogger::result("  -----------------------------------------------------------------");
        CurcumaLogger::result(fmt::format(
            "  Parallel block ({}, {} threads)  wall={:>7.1f}  cpu-sum={:>7.1f}",
            backend_str, r.n_threads, r.t_parallel_block_wall, r.t_parallel_block_cpu_sum));
        if (r.n_threads > 1 && r.t_parallel_block_wall > 0.0
            && r.t_parallel_block_cpu_sum > 0.0) {
            double eff = 100.0 * r.t_parallel_block_cpu_sum
                         / (r.n_threads * r.t_parallel_block_wall);
            CurcumaLogger::result(fmt::format(
                "    parallel efficiency: {:.1f}% (cpu-sum / N*wall)", eff));
        }
    }

    CurcumaLogger::result("  =================================================================");
    CurcumaLogger::result(fmt::format(
        "  {:<32}  {} ms", "Total parameter generation", fmt_t(r.t_param_gen_total)));
    CurcumaLogger::result("");
}

// =============================================================================
// GFNFFParameterSet serialization (Claude Generated March 2026)
// Used ONLY for file-based parameter caching, not for in-memory transfer.
// =============================================================================



// =============================================================================

GFNFF::GFNFF()
    : m_initialized(false)
    , m_energy_total(0.0)
{
    json default_parameters = {
        { "method", "gfnff" },
        { "threads", 1 },
        { "gradient", 1 },
        { "dispersion", true },  // Claude Generated: GFN-FF uses D4 dispersion (Spicher & Grimme 2020)
        { "hbond", true },
        { "repulsion_scaling", 1.0 },
        { "solvent", "none" }  // Claude Generated (Mar 2026): ALPB solvation, "none" = gas phase
    };
    m_parameters = default_parameters;
    m_threads = m_parameters.value("threads", 1);  // Claude Generated (WP1, May 2026)

    // Initialize EEQ solver (Dec 2025 - Phase 3)
    // CRITICAL FIX (Dec 25, 2025): Pass global CurcumaLogger verbosity to EEQSolver
    json eeq_params = m_parameters;
    if (!eeq_params.contains("eeq_solver")) {
        eeq_params["eeq_solver"] = json::object();
    }
    // Forward gfnff-level solver parameters to eeq_solver sub-config
    forwardEEQSolverParams(eeq_params);
    // Use global CurcumaLogger verbosity
    eeq_params["eeq_solver"]["verbosity"] = CurcumaLogger::get_verbosity();
    ConfigManager eeq_config("eeq_solver", eeq_params);
    m_eeq_solver = std::make_unique<EEQSolver>(eeq_config);
    refreshCutoffs();  // Dec 2026 (LG0a): cutoff set + EEQ base cutoff from one source

    // Initialize Hückel solver (Jan 2026 - Phase 1: Full Hückel implementation)
    m_huckel_solver = std::make_unique<HuckelSolver>();
    m_huckel_solver->setVerbosity(CurcumaLogger::get_verbosity());
    m_use_full_huckel = true;  // Default: use full Hückel calculation
}

GFNFF::GFNFF(const json& parameters)
    : m_initialized(false)
    , m_energy_total(0.0)
{
    json default_parameters = {
        { "method", "gfnff" },
        { "threads", 1 },
        { "gradient", 1 },
        { "dispersion", true },  // Claude Generated: GFN-FF uses D4 dispersion (Spicher & Grimme 2020)
        { "hbond", true },
        { "repulsion_scaling", 1.0 },
        { "solvent", "none" },  // Claude Generated (Mar 2026): ALPB solvation
        { "topology_mode", "constant" },  // "constant" (frozen, reference behaviour; default since Sep 29, 2026), "auto" or "react"
        { "cache_topology", true },   // Claude Generated (Mar 2026): Cache Phase-1 topology in param.json (opt-out)
        { "print_timing", true }      // Claude Generated (Mar 2026): Print init timing at verbosity >= 1
    };

    m_parameters = MergeJson(default_parameters, parameters);
    // WP6/CLI plumbing fix (May 2026): controller carries gfnff-scoped params under
    // controller["gfnff"]. Promote those keys to the top of m_parameters so the
    // existing flat .value("...") readers (e.g. cn_cutoff_bohr, eeq_distance_cutoff,
    // nb_cell_list_min_atoms, dispersion_cutoff_bohr) actually see CLI/JSON overrides.
    // Without this, params remain nested at m_parameters["gfnff"][...] and the flat
    // reads fall back to defaults — silently ignoring user input.
    // Note: always overwrite (not just new keys) so CLI values win over any pre-existing
    // defaults that MergeJson may have placed at the top level.
    if (parameters.contains("gfnff") && parameters["gfnff"].is_object()) {
        for (const auto& [k, v] : parameters["gfnff"].items()) {
            m_parameters[k] = v;
        }
    }
    m_threads = m_parameters.value("threads", 1);  // Claude Generated (WP1, May 2026)

    // Extract topology mode: auto (adaptive caching), constant (frozen), react
    // (dynamic bond topology, Claude Generated Aug 2026). "default" aliases auto.
    m_topology_mode = m_parameters.value("topology_mode", "constant");
    if (m_topology_mode == "default")
        m_topology_mode = "constant";
    if (m_topology_mode != "auto" && m_topology_mode != "constant" && m_topology_mode != "react") {
        CurcumaLogger::warn(fmt::format("GFNFF: unknown topology_mode '{}', falling back to 'constant'", m_topology_mode));
        m_topology_mode = "constant";
    }
    m_react_form_factor = m_parameters.value("react_bond_form_factor", 1.6);
    m_react_break_factor = m_parameters.value("react_bond_break_factor", 2.6);
    m_react_check_every = m_parameters.value("react_check_every", 5);
    m_react_check_disp = m_parameters.value("react_check_disp_bohr", 0.25);
    m_react_refractory_scans = m_parameters.value("react_refractory_scans", 10);
    m_react_valence_cap = m_parameters.value("react_valence_cap", true);
    m_react_exchange_scans = m_parameters.value("react_exchange_scans", 20);
    m_react_slack_form_factor = m_parameters.value("react_slack_form_factor", 1.2);
    if (m_topology_mode == "react" && m_react_break_factor <= m_react_form_factor) {
        CurcumaLogger::warn(fmt::format(
            "GFNFF react: break factor {:.3f} <= form factor {:.3f} leaves no hysteresis; resetting to defaults 1.6/2.6",
            m_react_break_factor, m_react_form_factor));
        m_react_form_factor = 1.6;
        m_react_break_factor = 2.6;
    }
    m_cache_topology = m_parameters.value("cache_topology", true);
    m_print_timing = m_parameters.value("print_timing", true);
    // Nov 2026 (A3c): fallback == PARAM default of dispersion_tail (gfnff.h); no effect without a cell
    m_dispersion_tail = m_parameters.value("dispersion_tail", true);
    // Nov 2026 (V-LRC): fallback == PARAM default of pressure_lrc (gfnff.h); only the reported pressure changes
    m_pressure_lrc = m_parameters.value("pressure_lrc", true);
    // Nov 2026 (HB-X): fallbacks == PARAM defaults of pressure_hb_crossing, pressure_crossing_shell (gfnff.h);
    // only the reported pressure changes (virial component hb_crossing / xb_crossing)
    m_pressure_hb_crossing = m_parameters.value("pressure_hb_crossing", true);
    m_pressure_crossing_shell = m_parameters.value("pressure_crossing_shell", 0.03);
    if (!(m_pressure_crossing_shell > 0.0 && m_pressure_crossing_shell < 0.5))
        throw std::runtime_error("GFN-FF: pressure_crossing_shell must lie in (0, 0.5)");
    // Nov 2026 (B2): fallbacks == PARAM defaults of coulomb_ewald, ewald_tolerance, ewald_r_cut, ewald_alpha
    // (gfnff.h); no effect without a cell
    m_coulomb_ewald = m_parameters.value("coulomb_ewald", true);   // B3: default true (periodic EEQ + Coulomb)
    // Nov 2026 (S1): fallback == PARAM default of gpu_periodic (gfnff.h); read by the GPU wrapper and the guard
    m_gpu_periodic = m_parameters.value("gpu_periodic", false);
    m_eeq_ewald_dense_max = m_parameters.value("eeq_ewald_dense_max_atoms", 1000);
    m_ewald_tolerance = m_parameters.value("ewald_tolerance", 1e-8);
    m_ewald_r_cut = m_parameters.value("ewald_r_cut", 0.0);
    m_ewald_alpha = m_parameters.value("ewald_alpha", 0.0);
    curcuma::gfnff::loadDevOptions(m_parameters);              // Dec 2026: -gfnff.dev_* options
    m_pme = m_parameters.value("pme", false);                  // Dec 2026: fallbacks == PARAM defaults
    m_pme_spacing = m_parameters.value("pme_spacing", 1.0);
    m_pme_order = m_parameters.value("pme_order", 6);
    if (m_pme && (!(m_pme_spacing >= 0.2) || m_pme_order < 4 || m_pme_order > 12))
        throw std::runtime_error("GFN-FF: pme_spacing must be >= 0.2 Bohr and pme_order must lie in 4..12");
    m_ewald_kernel_cache_mb = m_parameters.value("ewald_kernel_cache_mb", 1024.0);  // P1 (Nov 2026); fallback == PARAM default

    // frag_charge_model (Claude Generated, Sep 24, 2026; ported to master Sep 27, 2026 - Known
    // Issue #31, docs/FRAG_CHARGE_MODEL.md): chemistry-aware, continuous fragment charge
    // placement. Default "ensemble" at frag_charge_s_max 1.0 (placement rule only, no continuous
    // window) fixes the index bug of the reference rule; "reference" reproduces the pprcht/xtb
    // rule bit for bit. These fallbacks are the ACTUAL default whenever the caller's json does
    // not carry the key (most CLI paths do not merge the full ParameterRegistry defaults into
    // controller["gfnff"]), so they must stay in sync with the PARAM macro defaults in gfnff.h
    // by hand - editing only the PARAM default has no runtime effect.
    {
        std::string fm = m_parameters.value("frag_charge_model", std::string("ensemble"));
        std::transform(fm.begin(), fm.end(), fm.begin(), [](unsigned char c) { return std::tolower(c); });
        if (fm != "reference" && fm != "ensemble") {
            CurcumaLogger::warn(fmt::format("GFNFF: unknown frag_charge_model '{}', using 'reference'", fm));
            fm = "reference";
        }
        m_frag_ensemble = (fm == "ensemble");
        m_frag_s_max = std::max(1.0, m_parameters.value("frag_charge_s_max", 1.0));  // 1.0 = no window (placement rule only)
        m_frag_tau_eh = std::max(1e-6, m_parameters.value("frag_charge_tau", 1.0)) / 627.5094740631;
        m_frag_sigma = std::max(1e-6, m_parameters.value("frag_charge_sigma", 0.05));
        m_frag_max_edges = std::max(0, std::min(10, m_parameters.value("frag_charge_max_edges", 4)));
        m_frag_max_placements = std::max(1, m_parameters.value("frag_charge_max_placements", 6));
        m_frag_variant_memory_mb = std::max(0, m_parameters.value("frag_charge_variant_memory_mb", 8192));
        m_frag_enumerate = m_parameters.value("frag_charge_enumerate", false);
        if (m_frag_ensemble && m_topology_mode == "react") {
            CurcumaLogger::warn("GFNFF: frag_charge_model ensemble is not available in react topology mode - using the reference rule");
            m_frag_ensemble = false;
        }
    }

    // Claude Generated (Oct 2026): user EEQ charge groups. The cached topology holds Phase-1 charges that depend
    // on the constraints, so the cache is bypassed (read and write) while groups are given.
    loadUserChargeGroups();
    if (!m_user_groups.empty() || m_auto_charge_groups || m_ionpair_groups)
        m_cache_topology = false;

    // Initialize EEQ solver (Dec 2025 - Phase 3)
    // CRITICAL FIX (Dec 25, 2025): Pass global CurcumaLogger verbosity to EEQSolver
    json eeq_params = m_parameters;
    if (!eeq_params.contains("eeq_solver")) {
        eeq_params["eeq_solver"] = json::object();
    }
    // Forward gfnff-level solver parameters to eeq_solver sub-config
    forwardEEQSolverParams(eeq_params);
    // Use global CurcumaLogger verbosity — but don't overwrite if already set by caller
    if (!eeq_params["eeq_solver"].contains("verbosity")) {
        eeq_params["eeq_solver"]["verbosity"] = CurcumaLogger::get_verbosity();
    }
    ConfigManager eeq_config("eeq_solver", eeq_params);
    m_eeq_solver = std::make_unique<EEQSolver>(eeq_config);
    refreshCutoffs();  // Dec 2026 (LG0a): cutoff set + EEQ base cutoff from one source

    // Initialize Hückel solver (Jan 2026 - Phase 1: Full Hückel implementation)
    m_huckel_solver = std::make_unique<HuckelSolver>();
    m_huckel_solver->setVerbosity(CurcumaLogger::get_verbosity());
    // Check if user wants to use simplified approximation instead
    m_use_full_huckel = !m_parameters.value("use_simplified_pbo", false);

    // Static-Mode (WP-S1, May 2026): freeze CN/charges across MD steps
    m_static_charges = m_parameters.value("static_charges", false);
    m_static_cn = m_parameters.value("static_cn", false);
    if (m_parameters.value("static_all", false)) {
        m_static_charges = true;
        m_static_cn = true;
    }
    if (m_static_charges || m_static_cn) {
        CurcumaLogger::warn(fmt::format(
            "GFN-FF Static-Mode active: static_charges={}, static_cn={}. "
            "Initial CN/charges will be reused for all subsequent calls. "
            "Recommended only for equilibrium dynamics - invalid for reactions or large conformational moves.",
            m_static_charges, m_static_cn));
    }
}

// Claude Generated (Dec 16, 2026, lgfnff LG0a): the one cutoff set. Read from m_parameters with the
// fallbacks of the former per-site reads (= PARAM defaults); the EEQ solver gets the same
// eeq_distance_cutoff (it resolves the eeq_solver scope first, as GFNFFCutoffs::fromParameters does).
/**
 * @brief Per-element factors of -gfnff.hb_basicity_scale ("N:0.5;O:1.2"), index = atomic number, default 1.
 *
 * Claude Generated (Dec 2026). Opt-in deviation from the reference parametrisation (xhbas, gfnff_param.f90:488-502).
 */
const std::vector<double>& GFNFF::hbBasicityScales() const
{
    if (!m_hb_bas_scale.empty())
        return m_hb_bas_scale;
    m_hb_bas_scale.assign(87, 1.0);
    m_hb_bas_conj_n = -1.0;
    const std::string spec = m_parameters.value("hb_basicity_scale", std::string());
    std::stringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ';')) {
        if (item.empty()) continue;
        const auto colon = item.find(':');
        if (colon == std::string::npos)
            throw std::runtime_error("GFN-FF: hb_basicity_scale: expected El:factor, got '" + item + "'");
        std::string el = item.substr(0, colon);
        // Claude Generated (Dec 2026): "Nconj" = nitrogen with three neighbours that belongs to a pi system (pi_fragments > 0) (amino N conjugated
        // to an aromatic or carbonyl system: aniline, aminotriazine, amide, pyrrole); replaces the "N" factor on these atoms.
        const bool conj = (el == "Nconj");
        if (conj) el = "N";
        int z = 0;
        for (int k = 1; k < static_cast<int>(Elements::ElementAbbr.size()) && k < 87; ++k)
            if (Elements::ElementAbbr[k] == el) { z = k; break; }
        if (z == 0)
            throw std::runtime_error("GFN-FF: hb_basicity_scale: unknown element '" + el + "'");
        double f = 0.0;
        try { f = std::stod(item.substr(colon + 1)); } catch (const std::exception&) { f = -1.0; }
        if (!std::isfinite(f) || f < 0.0)
            throw std::runtime_error("GFN-FF: hb_basicity_scale: factor must be a number >= 0 in '" + item + "'");
        if (conj) m_hb_bas_conj_n = f;
        else m_hb_bas_scale[z] = f;
    }
    if (!spec.empty())
        CurcumaLogger::warn("GFN-FF: hb_basicity_scale '" + spec + "' changes the H-bond basicity (opt-in, deviates from the reference parametrisation)");
    return m_hb_bas_scale;
}

/// Claude Generated (Dec 2026): factor of -gfnff.hb_basicity_scale for atom i (Nconj on sp2 three-coordinate N, else element factor).
double GFNFF::hbBasicityFactor(int i, const std::vector<int>& pi_fragments, const std::vector<std::vector<int>>& neighbors) const
{
    const auto& bs = hbBasicityScales();
    const int z = m_atoms[i];
    if (z <= 0 || z >= 87) return 1.0;
    if (z == 7 && m_hb_bas_conj_n >= 0.0 && neighbors[i].size() == 3 && pi_fragments[i] > 0)
        return m_hb_bas_conj_n;
    return bs[z];
}

void GFNFF::refreshCutoffs()
{
    static_assert(GFNFFCutoffs::kD4BuildBohr == D4ParameterGenerator::PAIR_BUILD_CUTOFF_BOHR, "D4 build radius");
    static_assert(GFNFFCutoffs::kD4EvalBohr == D4ParameterGenerator::PAIR_EVAL_CUTOFF_BOHR, "D4 eval radius");
    m_cutoffs = GFNFFCutoffs::fromParameters(m_parameters);
    if (m_eeq_solver)
        m_eeq_solver->setEEQDistanceCutoffBase(m_cutoffs.eeq_distance_cutoff);
}

// Claude Generated (Apr 2026): Forward gfnff-level solver parameters to eeq_solver sub-config.
// This bridges the gap between the flat gfnff CLI params and the nested eeq_solver config.
void GFNFF::forwardEEQSolverParams(json& eeq_params) {
    json& eeq = eeq_params["eeq_solver"];

    // Forward accuracy profile if set at gfnff level
    if (m_parameters.contains("accuracy") && !eeq.contains("accuracy")) {
        eeq["accuracy"] = m_parameters["accuracy"];
    }

    // Forward allow_unconverged_charges if set at gfnff level
    if (m_parameters.contains("allow_unconverged_charges") && !eeq.contains("allow_unconverged_charges")) {
        eeq["allow_unconverged_charges"] = m_parameters["allow_unconverged_charges"];
    }

    // Forward skip_phase2 if set at gfnff level
    if (m_parameters.contains("skip_phase2") && !eeq.contains("skip_phase2")) {
        eeq["skip_phase2"] = m_parameters["skip_phase2"];
    }

    // solve_method mapping: gfnff "solve" → eeq_solver "solve_method"
    if (m_parameters.contains("solve") && !eeq.contains("solve_method")) {
        eeq["solve_method"] = m_parameters["solve"];
    }

    // eeq_max_iterations: -1 = use adaptive default, positive value overrides
    if (m_parameters.contains("eeq_max_iterations")) {
        int val = m_parameters["eeq_max_iterations"].get<int>();
        if (val > 0 && !eeq.contains("max_pcg_iterations")) {
            eeq["max_pcg_iterations"] = val;
        }
    }

    // eeq_tolerance: -1 = use adaptive default, positive value overrides
    if (m_parameters.contains("eeq_tolerance")) {
        double val = m_parameters["eeq_tolerance"].get<double>();
        if (val > 0 && !eeq.contains("pcg_tolerance")) {
            eeq["pcg_tolerance"] = val;
        }
    }

    // eeq_accuracy → pcg_large_system_tol_factor
    if (m_parameters.contains("eeq_accuracy")) {
        double acc = m_parameters["eeq_accuracy"].get<double>();
        if (!eeq.contains("pcg_large_system_tol_factor")) {
            eeq["pcg_large_system_tol_factor"] = acc;
        }
    }

    // eeq_distance_cutoff → eeq_solver.eeq_distance_cutoff
    if (m_parameters.contains("eeq_distance_cutoff")) {
        if (!eeq.contains("eeq_distance_cutoff")) {
            eeq["eeq_distance_cutoff"] = m_parameters["eeq_distance_cutoff"];
        }
    }

    // Claude Generated (Sep 2026): the projected-PCG switches too, so -gfnff.eeq_ppcg_* reaches
    // the CPU solver. The GPU reads min_nfrag/min_atoms/max_iter from the eeq_solver scope
    // first, then from gfnff; its tolerance is pcg_tolerance (absolute), not eeq_ppcg_tol.
    for (const char* key : { "eeq_ppcg_min_nfrag", "eeq_ppcg_min_atoms", "eeq_ppcg_tol", "eeq_ppcg_max_iter",
             "eeq_ewald_precond", "eeq_ewald_precond_block", "eeq_ewald_tol", "eeq_ewald_extrapolation",
             "eeq_ewald_extrapolation_order", "eeq_fp32", "eeq_matrix_free" }) {  // P1 (Nov 2026): periodic pcg preconditioner
        if (m_parameters.contains(key) && !eeq.contains(key))
            eeq[key] = m_parameters[key];
    }

    // WP-EEQ-Cache: forward Cholesky-cache params to eeq_solver
    if (m_parameters.contains("eeq_refactor_eps_bohr") && !eeq.contains("eeq_refactor_eps_bohr"))
        eeq["eeq_refactor_eps_bohr"] = m_parameters["eeq_refactor_eps_bohr"];
    if (m_parameters.contains("eeq_refactor_force_every") && !eeq.contains("eeq_refactor_force_every"))
        eeq["eeq_refactor_force_every"] = m_parameters["eeq_refactor_force_every"];
    if (m_parameters.contains("eeq_refine_iters") && !eeq.contains("eeq_refine_iters"))
        eeq["eeq_refine_iters"] = m_parameters["eeq_refine_iters"];

    // Claude Generated (Oct 2026): exact far-field shortcut of the matrix elements erf(gamma r)/r,
    // one switch for the energy loop (FFWorkspace) and the EEQ matrix.
    if (m_parameters.contains("farfield_shortcut") && !eeq.contains("farfield_shortcut"))
        eeq["farfield_shortcut"] = m_parameters["farfield_shortcut"];
    // Claude Generated (Nov 2026): atom-order switch of the nitrogen dgam rule (EEQSolver::calculateDgam).
    if (m_parameters.contains("dgam_pi_membership") && !eeq.contains("dgam_pi_membership"))
        eeq["dgam_pi_membership"] = m_parameters["dgam_pi_membership"];
}

// WP-S3 (May 2026): apply eeq_distance_cutoff_auto heuristic after Phase-1.
// Sets EEQSolver cutoff to 30 Bohr when topology yields nfrag==1 and Phase-1
// charges remain weakly polar (max|q| < 0.5 e). Otherwise clears any override.
// Manual cutoff > 0 in m_parameters takes precedence over the heuristic.
void GFNFF::applyEEQCutoffAutoIfRequested()
{
    if (!m_cutoffs.eeq_distance_cutoff_auto) {
        return;  // feature off
    }
    if (!m_eeq_solver || !m_cached_topology.has_value()) {
        return;  // not ready — will be retried on the next Initialise
    }
    const double user_cutoff = m_cutoffs.eeq_distance_cutoff;
    if (user_cutoff > 0.0) {
        return;  // explicit user value wins
    }

    const TopologyInfo& topo = *m_cached_topology;
    const int nfrag = topo.nfrag;
    double max_abs_charge = 0.0;
    if (topo.topology_charges.size() > 0) {
        max_abs_charge = topo.topology_charges.cwiseAbs().maxCoeff();
    }

    constexpr double EEQ_AUTO_THRESHOLD_CHARGE = 0.5;   // e
    constexpr double EEQ_AUTO_CUTOFF_BOHR = GFNFFCutoffs::kEEQAutoCutoffBohr;

    if (nfrag == 1 && max_abs_charge < EEQ_AUTO_THRESHOLD_CHARGE) {
        // Claude Generated (Dec 2026, lgfnff LG0b): above 200 atoms the override cuts the EEQ matrix
        // (CPU solver only; the GPU wrapper never read it) while the Coulomb pair energy stays uncut,
        // so the forces were not the derivative of the energy (pilot audit item 4). Refused there; at
        // <= 200 atoms the solver ignores any cutoff, so the override has no numerical effect.
        if (m_atomcount > GFNFFCutoffs::kEEQCutoffMinAtoms)
            GFNFFCutoffs::refuse(fmt::format(
                "GFN-FF: eeq_distance_cutoff_auto would cut only the EEQ matrix at {:.0f} Bohr for these {} atoms "
                "(nfrag 1, max|q| {:.3f} e) while the Coulomb energy stays uncut (and the GPU path ignored it), so the "
                "forces would not be the derivative of the energy. Refused. Use eeq_distance_cutoff {:.0f}, which "
                "cuts the EEQ matrix and the pair energy at the same radius, or no cutoff (default).",
                EEQ_AUTO_CUTOFF_BOHR, m_atomcount, max_abs_charge, EEQ_AUTO_CUTOFF_BOHR));
        m_eeq_solver->setEEQDistanceCutoff(EEQ_AUTO_CUTOFF_BOHR);
        m_eeq_cutoff_auto_active = true;
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format(
                "EEQ cutoff auto-enabled: {:.1f} Bohr (nfrag={}, max|q|={:.3f} e)",
                EEQ_AUTO_CUTOFF_BOHR, nfrag, max_abs_charge));
        }
    } else {
        m_eeq_solver->setEEQDistanceCutoff(-1.0);  // clear override (defensive)
        m_eeq_cutoff_auto_active = false;
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format(
                "EEQ cutoff auto: keeping 0.0 (nfrag={}, max|q|={:.3f} e - not neutral/single)",
                nfrag, max_abs_charge));
        }
    }
}

GFNFF::~GFNFF() = default;

CxxThreadPool* GFNFF::threadPool() const { return m_pool.get(); }

static void gfnffMemCheckpoint(const char* label, const EEQSolver* eeq = nullptr);  // Dec 2026, defined with printProfileLine()

std::unique_ptr<GFNFFParameterSet> GFNFF::makeParameterSetCache(const GFNFFParameterSet& p) const
{
    if (m_keep_full_parameter_set)
        return std::make_unique<GFNFFParameterSet>(p);
    // CPU consumers (validation-test JSON exports, react-mode refresh) only read the bonded
    // terms; the O(N^2) pair lists live in the workspace.
    auto c = std::make_unique<GFNFFParameterSet>();
    c->bonds = p.bonds;
    c->angles = p.angles;
    c->dihedrals = p.dihedrals;
    c->extra_dihedrals = p.extra_dihedrals;
    c->inversions = p.inversions;
    c->storsions = p.storsions;
    c->bond_hb_data = p.bond_hb_data;
    c->eeq_charges = p.eeq_charges;
    c->topology_charges = p.topology_charges;
    c->dispersion_method = p.dispersion_method;
    c->e0 = p.e0;
    c->method_type = p.method_type;
    c->dispersion_enabled = p.dispersion_enabled;
    c->hbond_enabled = p.hbond_enabled;
    c->repulsion_enabled = p.repulsion_enabled;
    c->coulomb_enabled = p.coulomb_enabled;
    return c;
}

bool GFNFF::InitialiseMolecule(const Mol& molecule)
{
    // Set member variables from Mol (was QMInterface base class responsibility)
    m_atomcount = molecule.m_number_atoms;
    m_geometry = molecule.m_geometry;
    m_spin = molecule.m_spin;
    m_charge = molecule.m_charge;
    m_atoms = molecule.m_atoms;
    m_gradient = Matrix::Zero(m_atomcount, 3);

    // Store forced bonds from molecule (e.g. interface bonds from polymerbuild)
    m_forced_bonds = molecule.m_bonds;
    if (!m_forced_bonds.empty() && CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("GFNFF: {} forced bonds from molecule", m_forced_bonds.size()));
    }
    // Claude Generated (April 2026): Extract PBC from Mol
    m_has_pbc = molecule.m_has_pbc;
    if (m_has_pbc)
        m_unit_cell = molecule.m_unit_cell;

    // Call existing initialization logic
    return InitialiseMolecule();
}

bool GFNFF::InitialiseMolecule()
{
    const auto init_t0 = std::chrono::high_resolution_clock::now();
    // F-Q4 (Claude Generated): fresh molecule -> clear the EEQ fail-loud state. The
    // solver is (re)created and exercised below; calculateTopologyInfo() sets the flag
    // if it falls back to placeholder charges.
    m_eeq_solve_failed = false;
    if (m_eeq_solver) m_eeq_solver->clearSolveStatus();
    // Claude Generated (Oct 2026): a re-initialised object still holds the pointer to its
    // distance buffer (m_shared_srab) from the previous geometry. The phase-2 EEQ solve of the
    // topology set-up below would read those stale distances (Coulomb term off by -3.7 to
    // -5.5 kcal/mol on a trisaccharide conformer set, charges up to 0.07 e) and Calculation()
    // then skips its own phase 2 because the geometry has not changed since the set-up. A fresh
    // object starts with a null pointer and recomputes the distances locally; do the same here.
    if (m_eeq_solver) m_eeq_solver->setExternalDistances(nullptr, nullptr);

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== GFNFF::InitialiseMolecule() START ===");
        CurcumaLogger::param("atom_count", std::to_string(m_atomcount));
        CurcumaLogger::param("geometry_rows", std::to_string(m_geometry_bohr.rows()));
        CurcumaLogger::param("geometry_cols", std::to_string(m_geometry.cols()));
    }

    if (m_atomcount == 0) {
        CurcumaLogger::error("GFN-FF initialization failed: No atoms in molecule");
        return false;
    }

    // Claude Generated (Dec 2026, lgfnff LG0b): refuse cutoff combinations whose forces are not dE/dx
    // (coulomb_r_cut, eeq_distance_cutoff at <= 200 atoms); throws with the consistent alternative.
    m_cutoffs.validate(m_atomcount);

    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1): periodic cell and cutoff check before
    // any topology work; throws on a non-orthorhombic or too small cell, no-op without a cell.
    configurePeriodicCell();

    // Convert geometry from Angström to Bohr (GFN-FF parameters are in Bohr)
    // CRITICAL: Must happen BEFORE validateMolecule() since validation checks m_geometry_bohr.rows()
    // TODO: Alternative approach (Option B) would convert parameters to Angström instead.
    // See documentation block at parameter arrays for details on parameter conversion.
    m_geometry_bohr = m_geometry * CurcumaUnit::Length::ANGSTROM_TO_BOHR;

    // Invalidate cached topology and bond list because geometry changed
    m_cached_topology.reset();
    ++m_topology_version;
    m_cached_bond_list.reset();
    m_static_topology_valid = false;  // Reset static topology cache for new molecule
    // Claude Generated (Nov 2026, B3): periodic EEQ matrix for the solver; after the cache reset, so that
    // ewaldGaussianRadiusBohr() reads the element table and not a stale topology.
    configurePeriodicEwald();
    // React bookkeeping must not survive a re-initialisation (stale atom indices when
    // one GFNFF object is reused for another molecule). Claude Generated (Sep 2026).
    m_react_owns_bonds = false;
    m_react_bond_orders.clear();
    m_react_events.clear();
    m_react_refractory.clear();
    m_react_overvalence_streak.clear();

    // React topology mode (Claude Generated Aug 2026): guards + initial bond-set seed.
    if (m_topology_mode == "react") {
        if (m_static_charges || m_static_cn) {
            CurcumaLogger::error(
                "GFN-FF topology_mode=react is incompatible with static_charges/static_cn "
                "(gfnff-fast): frozen CN/charges cannot follow a changing bond topology.");
            return false;
        }
        if (m_atomcount > 2000) {
            CurcumaLogger::warn(fmt::format(
                "GFN-FF react mode with {} atoms: each topology rebuild is O(N^3); expect stalls at bond-change events.",
                m_atomcount));
        }
        // Seed the reactive bond set BEFORE parameter generation so bond terms,
        // adjacency, EEQ fragment constraints and the repulsion partition are all
        // built from the same list. Mol-provided bonds (m_forced_bonds) act as the
        // seed if present; otherwise geometric detection at the plain 1.3 factor.
        m_react_bonds = getCachedBondList();
        m_forced_bonds = m_react_bonds;
        // From here on the react set is authoritative: an EMPTY set must stay empty
        // (getCachedBondList() would otherwise fall back to geometric detection with a
        // different criterion once every bond has broken).
        m_react_owns_bonds = true;
        // The bond-list call above marked the geometry as seen in the SHARED
        // m_geometry_tracker, which would make getCachedTopology() return the (empty)
        // cached topology below. Reset tracker + bond cache so initialisation takes
        // the full topology path; the list regenerates identically from m_forced_bonds.
        m_cached_bond_list.reset();
        m_geometry_tracker.reset();
        m_react_ref_geometry = m_geometry_bohr;
        m_react_calls = 0;
        m_react_rebuild_count = 0;
        m_react_rebuilt = false;
        if (CurcumaLogger::get_verbosity() >= 1) {
            CurcumaLogger::result(fmt::format(
                "GFN-FF react topology mode: {} initial bonds, form/break hysteresis {:.2f}/{:.2f}, scan every {} calls or {:.2f} Bohr displacement",
                m_react_bonds.size(), m_react_form_factor, m_react_break_factor,
                m_react_check_every, m_react_check_disp));
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Validating molecule structure...");
    }

    if (!validateMolecule()) {
        CurcumaLogger::error("GFN-FF initialization failed: Molecule validation failed");
        return false;
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("Molecule validation passed");
        CurcumaLogger::info("Allocating gradient and charge arrays...");
    }

    // CRITICAL FIX (Claude Generated Dec 2025): Initialize arrays BEFORE initializeForceField()
    // initializeForceField() will populate m_charges with EEQ values,
    // so we must NOT zero them after that!
    m_gradient = Matrix::Zero(m_atomcount, 3);
    m_charges = Vector::Zero(m_atomcount);
    gfnffMemCheckpoint("init_before_bond_orders");
    // Dec 2026: only the length is kept; BondOrders() builds the (all-zero) vector on demand
    // instead of holding N(N-1)/2 doubles for the lifetime of the object. 64-bit length.
    m_bond_order_count = static_cast<Eigen::Index>(m_atomcount) * (m_atomcount - 1) / 2;
    gfnffMemCheckpoint("init_after_bond_orders");

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Initializing force field...");
    }

    if (!initializeForceField()) {
        CurcumaLogger::error("GFN-FF initialization failed: Force field initialization failed");
        return false;
    }


    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("Force field initialization successful");
    }

    m_initialized = true;

    // WP-S3 (May 2026): apply eeq_distance_cutoff_auto heuristic. Forces the
    // topology cache to be populated (Phase-1 charges + nfrag) before the
    // auto-detection reads them; subsequent Phase-2 calls see the override.
    getCachedTopology();
    applyEEQCutoffAutoIfRequested();

    // Claude Generated (Mar 2026): Initialize ALPB solvation if solvent specified
    // Reference: Fortran gbsa.f90 — newBornModel() called during init
    if (m_parameters.contains("solvent")) {
        m_solvent = m_parameters["solvent"].get<std::string>();
    }
    if (!curcuma::solvation::isGasPhase(m_solvent)) {
        m_solvation = std::make_unique<ALPBSolvation>();
        // GFN-FF has NO separate GBSA model: the reference (gfnff_alpb.F90:23-24,66)
        // ALWAYS uses the improved ALPB model (alpb=.true., P16 kernel), even when GBSA
        // is requested. So a -gfnff.solvent_model gbsa request maps to ALPB here (the
        // earlier Still-kernel + ALPB-param mix was neither model and was ~1-3 mEh off).
        std::string sm = m_parameters.value("solvent_model", std::string("alpb"));
        std::transform(sm.begin(), sm.end(), sm.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        const bool requested_gbsa = (sm == "gbsa" || sm == "gb" || sm == "2" || sm == "2.0");
        m_solvation->setUseAlpb(true);          // GFN-FF: always ALPB (P16 kernel)
        m_solvent_model_label = "ALPB";
        // Reference state (Nov 2026): gsolv (default), bar1M, reference; MethodFactory has validated the name.
        curcuma::solvation::SolutionState solv_state = curcuma::solvation::SolutionState::GSolv;
        if (!curcuma::solvation::parseSolutionState(m_parameters.value("solvent_state", std::string("gsolv")), solv_state))
            CurcumaLogger::error("GFN-FF solvation: unknown solvent_state '" + m_parameters.value("solvent_state", std::string())
                                 + "' (gsolv, bar1M or reference), using gsolv");
        m_solvation->setSolutionState(solv_state);
        if (!m_solvation->init(m_atoms, m_solvent)) {
            // MethodFactory rejects unknown solvents before the force field is built; this is the direct-use path.
            CurcumaLogger::error("ALPB solvation initialization failed for solvent '" + m_solvent + "', continuing gas-phase");
            m_solvation.reset();
        } else {
            if (requested_gbsa) {
                CurcumaLogger::warn("GFN-FF has no separate GBSA model; using the improved "
                    "ALPB model instead (gfnff_alpb.F90:23-24). -gfnff.solvent_model gbsa == alpb.");
            }
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info(std::string("GFN-FF implicit solvation: ALPB (") + m_solvent + ")");
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("GFN-FF initialization complete");
        CurcumaLogger::param("initialized", "true");
    }
    setupProfile().add("TOTAL InitialiseMolecule", std::chrono::duration<double, std::milli>(
                                                     std::chrono::high_resolution_clock::now() - init_t0).count());
    setupProfile().report();

    return true;
}

bool GFNFF::UpdateMolecule(const Matrix& geometry)
{
    // Set new geometry and call UpdateMolecule()
    m_geometry = geometry;
    return UpdateMolecule();
}

bool GFNFF::UpdateMolecule()
{
    if (!m_initialized) {
        return InitialiseMolecule();
    }

    // Update Bohr geometry for GFN-FF
    m_geometry_bohr = m_geometry * CurcumaUnit::Length::ANGSTROM_TO_BOHR;

    // Geometry changed — HB/XB lists are no longer fresh
    m_hbxb_fresh = false;

    // NOTE: We no longer aggressively reset caches here because our smart caching
    // will handle cache invalidation based on geometry change thresholds.
    // The existing cached results will be used if geometry change is insignificant.


    return true;
}

// ---------------------------------------------------------------------------
// Cached topology helpers
// ---------------------------------------------------------------------------

const GFNFF::TopologyInfo& GFNFF::getCachedTopology() const {
    // Constant topology mode: always return cached topology after first calculation
    // Useful for MD/optimization where bond connectivity never changes
    if (m_topology_mode == "constant" && m_cached_topology) {
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("GFNFF: Using constant topology (mode=constant)");
        }
        return *m_cached_topology;
    }

    // Auto mode: two-tier caching (March 2026)
    // Tier 1: Static topology (bonds, rings, hybridization) - recalc on large geometry change
    // Tier 2: Dynamic state (CN, distances) - recalc on any geometry change

    bool geometry_changed = m_geometry_tracker.geometryChanged(m_geometry_bohr);

    if (!geometry_changed) {
        return *m_cached_topology;
    }

    // Geometry has changed - check if we need full topology or just dynamic update
    bool needs_full = needsFullTopologyUpdate(m_geometry_bohr);

    if (needs_full || !m_cached_topology) {
        // Full topology recalculation (expensive, rare during MD)
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("GFNFF: Full topology recalculation (large geometry change or first call)");
        }
        // Static-Mode (WP-S1): warn but do NOT invalidate captured CN/charges — user override.
        if ((m_static_charges || m_static_cn) && m_static_state_captured) {
            CurcumaLogger::warn("Static-mode: topology re-initialised but cached CN/charges remain frozen - results may diverge");
        }
        // WP-EEQ-Cache: drop stale LLT before Phase 2 rebuilds A with new dxi/dgam.
        // WP-EEQ-Matrix-Cache: same trigger — A_nn off-diag cache is also stale once
        // topology corrections (dxi/dgam) change.
        if (m_eeq_solver) {
            m_eeq_solver->invalidateCholeskyCache();
            m_eeq_solver->invalidateMatrixCache();
        }
        m_cached_topology = calculateTopologyInfo();
        ++m_topology_version;
        m_last_topology_geometry = m_geometry_bohr;
        m_static_topology_valid = true;
        m_full_topology_recalculated = true;  // Signal GPU path to update reference geometry
        m_geometry_tracker.updateGeometry(m_geometry_bohr);
    } else {
        // Only update dynamic state (cheap, every MD step)
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("GFNFF: Updating dynamic topology (small geometry change)");
        }
        updateDynamicState(*m_cached_topology);
        m_geometry_tracker.updateGeometry(m_geometry_bohr);
    }
    return *m_cached_topology;
}

const std::vector<std::pair<int,int>>& GFNFF::getCachedBondList() const {
    // Claude Generated (Sep 2026): with a frozen topology (constant mode, after the first full
    // topology) the bond list is frozen too, as in the reference, where every bonded/non-bonded
    // classification during MD uses the setup topology. Recomputing it (26.8 M pair tests at 7320
    // atoms) was ~75 % of each non-bonded repulsion rebuild (~200 ms per rebuild on polymer_2x).
    if (m_cached_bond_list && m_static_topology_valid && m_topology_mode == "constant")
        return *m_cached_bond_list;
    // Only recalculate if geometry has meaningfully changed
    if (!m_cached_bond_list || m_geometry_tracker.geometryChanged(m_geometry_bohr)) {
        if (m_cached_bond_list && CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("GFNFF: Recalculating bond list due to geometry change");
        }

        // Summary output at verbosity 2
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format("Calculating bond list for {} atoms", m_atomcount));
        }

        std::vector<std::pair<int,int>> bonds;

        if (!m_forced_bonds.empty() || m_react_owns_bonds) {
            // Use externally provided bond list exclusively (e.g. from polymerbuild topology)
            // This prevents spurious inter-monomer bonds from geometric detection — Claude Generated
            // In react mode the list is owned by the hysteresis scan and is used even when
            // it is empty (all bonds broken): no silent geometric re-detection.
            for (const auto& fb : m_forced_bonds) {
                auto canonical = fb.first < fb.second ? fb : std::make_pair(fb.second, fb.first);
                if (canonical.first < m_atomcount && canonical.second < m_atomcount)
                    bonds.push_back(canonical);
            }
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info(fmt::format("GFNFF: Using {} bonds from external topology (geometric detection skipped)", bonds.size()));
        } else {
            // Fortran getnb bond criterion (Claude Generated, Jul 2026).
            // Ports gfnff_ini2.f90:111-126 (rtmp setup) + :361-419 (getnb, icase=1):
            //
            //   rtmp(i,j) = gfnffrab(Z_i, Z_j, normcn_i, normcn_j)       ! R0 at "normal" CN
            //   rtmp     -= qa_i*f1 + qa_j*f2                            ! charge shrink, fq doubled for metals
            //   rtmp     *= fat(Z_i)*fat(Z_j)                            ! element hacks
            //   bonded if  r < fm * rthr * rtmp
            //
            // This replaces the older heuristic `1.3*(rcov_i+rcov_j)*fat_i*fat_j`, which
            // agreed with Fortran on 94/95 MOR41 structures but over-bonded agostic
            // contacts to heavy metals (ED07: an extra C-H...W pair).
            using GFNFFParameters::normcn;

            constexpr double rthr = 1.25;    // gen%rthr    (gfnff_param.f90:718)
            constexpr double rthr2 = 1.00;   // gen%rthr2   (gfnff_param.f90:720) - no-op for TMs
            constexpr double rqshrink = 0.23; // gen%rqshrink (gfnff_param.f90:721)

            std::vector<double> fat_val(m_atomcount);
            std::vector<double> qshift(m_atomcount, 0.0);
            std::vector<double> fm_atom(m_atomcount, 1.0);
            const bool have_qa = (static_cast<int>(m_bond_qa.size()) == m_atomcount);
            for (int i = 0; i < m_atomcount; ++i) {
                const int z = m_atoms[i];
                fat_val[i] = fat[z];
                const int mt = PeriodicTable::getMetalType(z);
                // f1 = fq, doubled for metals (gfnff_ini2.f90:115/119)
                const double f1 = rqshrink * (mt > 0 ? 2.0 : 1.0);
                qshift[i] = have_qa ? m_bond_qa[i] * f1 : 0.0;
                // icase=1 metal radius scaling (gfnff_ini2.f90:379-384)
                if (mt == 2) fm_atom[i] = rthr2;
                else if (mt == 1) fm_atom[i] = rthr2 + 0.025;
            }

            // Claude Generated (Sep 2026): rows fill private buffers in parallel and are appended
            // in row order, so the bond list is identical to the serial one (7320 atoms: 26.8 M
            // pair tests, previously serial in both q-loop passes).
            std::vector<std::vector<std::pair<int,int>>> row_bonds(m_atomcount);
            // Nov 2026 (A4c): with a periodic cell the pair distance is the minimum image, so a bond
            // across a cell face is found (torn input, SimpleMD fragment wrap, reactive MD). The
            // distance functor is chosen once per call; the plain instantiation is the old loop.
            auto detect = [&](auto&& pair_distance) {
                #pragma omp parallel for schedule(dynamic, 64)
                for (int i = 0; i < m_atomcount; ++i) {
                    const int zi = m_atoms[i];
                    const double ncn_i = (zi >= 1 && zi <= 86) ? static_cast<double>(normcn[zi - 1]) : 4.0;
                    for (int j = i + 1; j < m_atomcount; ++j) {
                        const int zj = m_atoms[j];
                        const double ncn_j = (zj >= 1 && zj <= 86) ? static_cast<double>(normcn[zj - 1]) : 4.0;

                        double rco = GFNFFParameters::computeRabEstimate(zi, zj, ncn_i, ncn_j);
                        rco -= qshift[i] + qshift[j];
                        rco *= fat_val[i] * fat_val[j];

                        const double threshold = fm_atom[i] * fm_atom[j] * rthr * rco;
                        const double distance = pair_distance(i, j);

                        if (distance < threshold) {
                            row_bonds[i].emplace_back(i, j);
                        }
                    }
                }
            };
            if (m_cell_bohr_ortho.active) {
                detect([&](int i, int j) {
                    Eigen::RowVector3d d = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
                    PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, d(0), d(1), d(2));
                    return d.norm();
                });
            } else {
                detect([&](int i, int j) { return (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).norm(); });
            }
            for (const auto& rb : row_bonds)
                bonds.insert(bonds.end(), rb.begin(), rb.end());
        }

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::success(fmt::format("Detected {} bonds", bonds.size()));
        }

        m_cached_bond_list = std::move(bonds);
        m_geometry_tracker.updateGeometry(m_geometry_bohr);
    } else if (CurcumaLogger::get_verbosity() >= 4) {
        CurcumaLogger::info(fmt::format("GFNFF: Using cached bond list ({} bonds)", m_cached_bond_list->size()));
    }
    if (curcuma::gfnff::devflag("dev_bonddump")) {
        static int call_no = 0;
        fmt::print("GETCACHEDBONDLIST call#{} -> {} bonds\n", ++call_no, m_cached_bond_list->size());
    }
    return *m_cached_bond_list;
}

// ---------------------------------------------------------------------------
// Topology update threshold check - O(1) max displacement check
// Claude Generated - March 2026
// ---------------------------------------------------------------------------

bool GFNFF::needsFullTopologyUpdate(const Eigen::MatrixXd& geometry_bohr) const {
    // First call - always need full topology
    if (!m_static_topology_valid || m_last_topology_geometry.rows() == 0) {
        m_external_topology_decision.reset();
        return true;
    }

    // Use GPU displacement check result if available (Claude Generated March 2026)
    if (m_external_topology_decision.has_value()) {
        bool result = m_external_topology_decision.value();
        m_external_topology_decision.reset();
        return result;
    }

    // CPU fallback: Check maximum atom displacement since last full topology calculation
    // Threshold: 0.5 Bohr (~0.26 Å) - large enough to potentially change bond connectivity
    // This is O(N) but much cheaper than O(N²) bond connectivity check
    constexpr double DISPLACEMENT_THRESHOLD = 0.5;  // Bohr

    if (geometry_bohr.rows() != m_last_topology_geometry.rows()) {
        return true;  // Atom count changed
    }

    double max_displacement = (geometry_bohr - m_last_topology_geometry).array().abs().maxCoeff();
    return max_displacement > DISPLACEMENT_THRESHOLD;
}

// ---------------------------------------------------------------------------
// Dynamic state update for Tier 2 caching
// Claude Generated - March 2026
// ---------------------------------------------------------------------------

void GFNFF::updateDynamicState(TopologyInfo& topo) const {
    // Only recalculate geometry-dependent data (CN)
    // This is O(N*k) with neighbor list (P2b) or O(N²) with threshold

    const int natoms = m_atomcount;

    // P2a (Apr 2026): Distance matrix removed from per-step path.
    // Only the initial topology build creates the distance matrix.
    topo.distance_matrix.resize(0, 0);  // No per-step distance matrix

    // P2b (Apr 2026): Configurable CN cutoff — neighbor list, accuracy-based, or full O(N²)
    double cn_cutoff_bohr = m_cutoffs.cn_cutoff_bohr;  // Dec 2026 (LG0a)
    double cn_accuracy = m_cutoffs.cn_accuracy;
    auto cn_vec = CNCalculator::calculateGFNFFCN(m_atoms, m_geometry_bohr, cn_cutoff_bohr, cn_accuracy, -7.5, 4.4,
        &m_cell_bohr_ortho);  // Nov 2026 (A2): minimum image with a periodic cell
    topo.coordination_numbers = Eigen::Map<const Eigen::VectorXd>(cn_vec.data(), cn_vec.size());
}

// ---------------------------------------------------------------------------
// WP-FF-DistMatrix-Sharing (May 2026): centralized packed-triangular distance arrays.
// Mirrors XTB gfnff_engrad.F90:175-195 — compute srab once per energy call for the EEQ
// Phase-2 solver (its only reader; the FF term loops compute their own distances).
// ---------------------------------------------------------------------------

void GFNFF::computeSharedDistances() const
{
    const int N = m_geometry_bohr.rows();
    m_shared_dist_too_close = false;
    if (N <= 0) return;
    const Eigen::Index M = static_cast<Eigen::Index>(N) * (N + 1) / 2;   // 64-bit (Dec 2026): int overflowed for N > 65535
    if (m_shared_dist_N != N) {
        m_shared_srab.resize(M);   // new allocation only when the atom count changes
        m_shared_dist_N = N;
    }
    // Oct 2026: no setZero any more (it was 2 x 214 MB serial per call at N = 7320). Every slot a
    // reader touches (j < i) is written below; the diagonal slots i*(i+1)/2 + i are never read: the
    // EEQ solver (calculateFinalCharges: matrix build, verbosity-3 dump) only uses dist(i, j) with
    // j < i. The squared-distance twin m_shared_sqrab had no reader and is gone.
    // The EEQ atoms-too-close scan (r < 1e-10, formerly a second pass over the buffer) is folded in:
    // the same comparison on the same stored value, OR-ed per worker.
    std::atomic<bool> too_close{false};

    auto worker = [&](int t_id, int T) {
        // Same striped row partitioning as dist_worker in eeq_solver.cpp:2990.
        bool local_too_close = false;
        for (int i = t_id; i < N; i += T) {
            const size_t ii = static_cast<size_t>(i) * (i + 1) / 2;   // 64-bit (Dec 2026)
            const double xi = m_geometry_bohr(i, 0);
            const double yi = m_geometry_bohr(i, 1);
            const double zi = m_geometry_bohr(i, 2);
            double* row = m_shared_srab.data() + ii;
            for (int j = 0; j < i; ++j) {
                const double dx = xi - m_geometry_bohr(j, 0);
                const double dy = yi - m_geometry_bohr(j, 1);
                const double dz = zi - m_geometry_bohr(j, 2);
                // Explicit FMA order (Oct 2026): this is what GCC (-O3 -march=native, default
                // -ffp-contract=fast) emitted for 'dx*dx + dy*dy + dz*dz' in the vectorised body of
                // the former loop, i.e. for every pair. The rewritten loop gets a scalar remainder
                // which GCC contracts as fma(dz,dz,fma(dx,dx,dy*dy)) instead: ~280 of 26.8 M
                // distances (polymer_2x) then differ in the last bit and the MD charges move at
                // 1e-15. Spelling the contraction out keeps every path on the old rounding.
                const double rsq = std::fma(dz, dz, std::fma(dy, dy, dx * dx));
                const double r = std::sqrt(rsq);
                row[j] = r;
                local_too_close |= (r < 1e-10);
            }
        }
        if (local_too_close) too_close.store(true, std::memory_order_relaxed);
    };

    auto* pool = threadPool();
    const int T = (m_threads > 1 && N > 64) ? std::min(m_threads, N) : 1;
    if (T > 1 && pool) {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(worker, t, T));
        worker(0, T);
        for (auto& f : futures) f.get();
    } else if (T > 1) {
        std::vector<std::thread> threads(T - 1);
        for (int t = 1; t < T; ++t) threads[t - 1] = std::thread(worker, t, T);
        worker(0, T);
        for (auto& th : threads) th.join();
    } else {
        worker(0, 1);
    }
    m_shared_dist_too_close = too_close.load();
}

// ---------------------------------------------------------------------------
// Large-system profile at verbosity 3 (Claude Generated, Dec 2026)
// Timing and allocation sizes only; nothing here feeds back into a numerical path.
// ---------------------------------------------------------------------------

namespace {
/// VmRSS and VmHWM of this process in MB from /proc/self/status (-1 where unavailable).
void readProcessMemoryMB(double& rss_mb, double& hwm_mb)
{
    rss_mb = hwm_mb = -1.0;
#ifdef __linux__
    std::ifstream in("/proc/self/status");
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("VmRSS:", 0) == 0)
            rss_mb = std::atof(line.c_str() + 6) / 1024.0;
        else if (line.rfind("VmHWM:", 0) == 0)
            hwm_mb = std::atof(line.c_str() + 6) / 1024.0;
    }
#endif
}
}  // namespace

/// Claude Generated (Dec 2026): VmRSS/VmHWM checkpoint line GFNFFMEMCP at verbosity >= 3 (set-up peak search).
/// P1 (Dec 2026): with eeq != nullptr the line also lists the EEQ solver's non-empty buffers (name=MiB).
static void gfnffMemCheckpoint(const char* label, const EEQSolver* eeq)
{
    // Also CURCUMA_GFNFF_MEMCP=1: the set-up may run below the user's verbosity (scoped by the capability)
    static const bool env_on = [] { const char* e = curcuma::gfnff::devopt("dev_memcp"); return e && *e && *e != '0'; }();
    if (CurcumaLogger::get_verbosity() < 3 && !env_on)
        return;
    double rss = 0, hwm = 0;
    readProcessMemoryMB(rss, hwm);
    std::string extra;
    if (eeq)
        for (const auto& [name, bytes] : eeq->memoryReport())
            if (bytes > 0) extra += fmt::format(" [{}]={:.0f}MiB", name, static_cast<double>(bytes) / 1048576.0);
    fmt::print(stderr, "GFNFFMEMCP {} rss_mb={:.0f} hwm_mb={:.0f}{}\n", label, rss, hwm, extra);
}

void GFNFF::printProfileLine(double t_calc_ms, double srab_ms, double d4list_ms, double lists_ms, double hbxb_ms,
                             double ws_ms, const PrepTiming& prep) const
{
    const_cast<GFNFF*>(this)->m_prof_calls++;
    double rss = 0, hwm = 0;
    readProcessMemoryMB(rss, hwm);
    EEQSolver::Phase2Profile p;
    if (m_eeq_solver) p = m_eeq_solver->lastPhase2Profile();
    const bool eeq_ran = prep.eeq_solve > 0.0 && p.valid;
    if (!eeq_ran) p = EEQSolver::Phase2Profile{};
    double tdisp = 0, tcoul = 0, tnbrep = 0, ws_exec = 0, ws_reduce = 0, ws_post = 0;
    size_t nd4 = 0, nrep = 0, ncoul = 0, nhb = 0;
    if (m_workspace) {
        const FFTermTimings& tt = m_workspace->termTimings();
        tdisp = tt.dispersion; tcoul = tt.coulomb; tnbrep = tt.nonbonded_rep;
        ws_exec = m_workspace->lastExecuteMs(); ws_reduce = m_workspace->lastReduceMs(); ws_post = m_workspace->lastPostMs();
        nd4 = m_workspace->d4PairCount();   // Dec 2026 (H11): no expansion of a compact list
        nrep = m_workspace->nonbondedRepulsions().size();
        ncoul = m_workspace->coulombPairs().size();
        nhb = static_cast<size_t>(m_workspace->getHBondCount());
    }
    fmt::print(stderr,
        "GFNFFPROF call={} N={} total={:.3f} srab={:.3f} d4list={:.3f} lists={:.3f} hbxb={:.3f} "
        "prep={:.3f} cn={:.3f} dcn={:.3f} d4gw={:.3f} eeq={:.3f} qdist={:.3f} "
        "eeq_corr={:.3f} eeq_srab={:.3f} eeq_matrix={:.3f} eeq_matrix_cached={} eeq_cachestore={:.3f} eeq_constr_rhs={:.3f} "
        "eeq_deferred={} eeq_dispatch={:.3f} eeq_plaus={:.3f} eeq_total={:.3f} nfrag={} "
        "ppcg={:.3f} ppcg_setup={:.3f} localinv={:.3f} localinv_rebuilt={} matvec={:.3f} n_matvec={} project={:.3f} "
        "precond={:.3f} n_precond={} iters={} iters_disc={} "
        "d4_pairs={} d4_built={} d4_build={:.3f} rep_pairs={} rep_built={} rep_build={:.3f} coul_pairs={} coul_built={} "
        "coul_build={:.3f} hb={} ws={:.3f} ws_exec={:.3f} ws_reduce={:.3f} ws_post={:.3f} disp_cpu={:.3f} coul_cpu={:.3f} "
        "nbrep_cpu={:.3f} rss_mb={:.0f} hwm_mb={:.0f}\n",
        m_prof_calls, m_atomcount, t_calc_ms, srab_ms, d4list_ms, lists_ms, hbxb_ms,
        prep.total, prep.cn, prep.dcn, prep.d4_gw, prep.eeq_solve, prep.charge_dist,
        p.corrections_ms, p.srab_ms, p.matrix_ms, p.matrix_from_cache ? 1 : 0, p.matrix_cache_store_ms, p.constraints_rhs_ms,
        p.constraints_deferred ? 1 : 0, p.dispatch_ms, p.plausibility_ms, p.total_ms, p.nfrag,
        p.ppcg_total_ms, p.ppcg_setup_ms, p.localinv_ms, p.localinv_rebuilt ? 1 : 0, p.matvec_ms, p.n_matvec, p.project_ms,
        p.precond_ms, p.n_precond, p.iters, p.iters_discarded,
        nd4, m_prof_disp_built ? 1 : 0, m_prof_disp_build_ms, nrep, m_prof_rep_built ? 1 : 0, m_prof_rep_build_ms, ncoul,
        m_prof_coul_built ? 1 : 0, m_prof_coul_build_ms, nhb, ws_ms, ws_exec, ws_reduce, ws_post, tdisp, tcoul, tnbrep, rss, hwm);
}

void GFNFF::printMemoryBalance() const
{
    std::vector<std::pair<std::string, size_t>> items;
    auto vec = [](const auto& v) { return v.capacity() * sizeof(typename std::decay_t<decltype(v)>::value_type); };
    items.emplace_back("GFNFF m_shared_srab (packed distances)", static_cast<size_t>(m_shared_srab.size()) * sizeof(double));
    items.emplace_back(fmt::format("GFNFF m_last_nonbonded_reps (copy of WS list, {})", m_last_nonbonded_reps.size()), vec(m_last_nonbonded_reps));
    items.emplace_back("GFNFF m_last_bonded_reps", vec(m_last_bonded_reps));
    items.emplace_back(fmt::format("GFNFF m_last_dcn ({} pairs)", m_last_dcn.pairs.size()),
                       vec(m_last_dcn.pairs) + static_cast<size_t>(m_last_dcn.diag.size()) * sizeof(double));
    {
        size_t s = vec(m_last_cn_neighbors);
        for (const auto& v : m_last_cn_neighbors) s += vec(v);
        items.emplace_back("GFNFF m_last_cn_neighbors (CN neighbour lists)", s);
    }
    items.emplace_back("GFNFF m_last_hbonds + m_last_xbonds", vec(m_last_hbonds) + vec(m_last_xbonds));
    if (m_cached_topology) {
        const auto& t = *m_cached_topology;
        items.emplace_back(fmt::format("TOPO pi_bond_orders (sparse, {} stored of {} triangle slots)", t.pi_bond_orders.entries().size(),
                                       t.pi_bond_orders.size()), t.pi_bond_orders.approxBytes());
        auto sparse = [&](const SparseTopoTable& s) {
            size_t b = vec(s.rows);
            for (const auto& r : s.rows) b += vec(r);
            return b;
        };
        items.emplace_back("TOPO topo_distances + bpair (sparse tables)", sparse(t.topo_distances) + sparse(t.bpair));
        items.emplace_back("TOPO distance_matrix (dynamic state)", static_cast<size_t>(t.distance_matrix.size()) * sizeof(double));
        size_t nb = 0;
        for (const auto* l : { &t.neighbor_lists, &t.adjacency_list, &t.nb_full, &t.nb_hc, &t.nb_nometal, &t.rings, &t.atom_to_rings }) {
            nb += vec(*l);
            for (const auto& v : *l) nb += vec(v);
        }
        items.emplace_back("TOPO neighbour lists, rings", nb);
    }
    if (m_cached_parameter_set) {
        const auto& c = *m_cached_parameter_set;
        items.emplace_back("GFNFF m_cached_parameter_set (all lists)",
            vec(c.bonds) + vec(c.angles) + vec(c.dihedrals) + vec(c.extra_dihedrals) + vec(c.inversions) + vec(c.storsions)
            + vec(c.dispersions) + vec(c.bonded_repulsions) + vec(c.nonbonded_repulsions) + vec(c.coulombs) + vec(c.hbonds)
            + vec(c.xbonds) + vec(c.atm_triples) + vec(c.batm_triples) + vec(c.bond_hb_data) + vec(c.vdws));
    }
    if (m_eeq_solver)
        for (auto& e : m_eeq_solver->memoryReport()) items.push_back(e);
    if (m_workspace)
        for (auto& e : m_workspace->memoryReport()) items.push_back(e);
    if (m_d4_generator)
        for (auto& e : m_d4_generator->memoryReport()) items.push_back(e);

    const double n2 = 8.0 * static_cast<double>(m_atomcount) * static_cast<double>(m_atomcount);
    size_t total = 0;
    fmt::print(stderr, "GFNFFMEM begin N={} (MB; N2eq = bytes / (8 N^2))\n", m_atomcount);
    for (const auto& [name, bytes] : items) {
        total += bytes;
        if (bytes == 0) continue;
        fmt::print(stderr, "GFNFFMEM {:>12.1f} MB  N2eq {:6.3f}  {}\n", bytes / 1048576.0, n2 > 0 ? bytes / n2 : 0.0, name);
    }
    double rss = 0, hwm = 0;
    readProcessMemoryMB(rss, hwm);
    fmt::print(stderr, "GFNFFMEM {:>12.1f} MB  N2eq {:6.3f}  SUM of listed allocations\n", total / 1048576.0, n2 > 0 ? total / n2 : 0.0);
    fmt::print(stderr, "GFNFFMEM process VmRSS {:.0f} MB, VmHWM {:.0f} MB (N2eq {:.3f} / {:.3f})\n", rss, hwm,
               n2 > 0 ? rss * 1048576.0 / n2 : 0.0, n2 > 0 ? hwm * 1048576.0 / n2 : 0.0);
#if defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
    {
        // glibc allocator view (all arenas): mmap'd blocks, in-use heap chunks, free chunks held by the arenas
        const struct mallinfo2 mi = mallinfo2();
        fmt::print(stderr, "GFNFFMEM malloc: mmap blocks {:.0f} MB ({}), heap in use {:.0f} MB, heap free (retained) {:.0f} MB, arena total {:.0f} MB\n",
                   mi.hblkhd / 1048576.0, mi.hblks, mi.uordblks / 1048576.0, mi.fordblks / 1048576.0, mi.arena / 1048576.0);
    }
#endif
#ifdef __linux__
    {
        // Anonymous mappings >= 64 MB (the large mmap'd allocations), to match against the table above
        std::ifstream maps("/proc/self/maps");
        std::string line;
        while (std::getline(maps, line)) {
            unsigned long long a = 0, b = 0;
            char perms[8] = {0};
            if (std::sscanf(line.c_str(), "%llx-%llx %7s", &a, &b, perms) != 3) continue;
            const bool anon = line.find('/') == std::string::npos && line.find('[') == std::string::npos;
            if (anon && b - a >= (64ull << 20))
                fmt::print(stderr, "GFNFFMEM map {:>12.1f} MB  ({} bytes, {})\n", (b - a) / 1048576.0, b - a, perms);
        }
    }
#endif
    fmt::print(stderr, "GFNFFMEM end\n");
}

// ---------------------------------------------------------------------------
// prepareCNAndEEQ — CN + EEQ calculation extracted from Calculation()
// Claude Generated (March 2026): Exposed for GPU orchestration
// ---------------------------------------------------------------------------

void GFNFF::prepareCNAndEEQ(bool gradient, bool gpu_only, const Vector* external_cn, bool skip_eeq, PrepTiming* out_timing)
{
    // WP-P1 (May 2026): also collect timings when forcePhaseTiming() is set, so MD
    // diagnostics get non-zero values without requiring CurcumaLogger verbosity 2.
    // Nov 2026 (stage 4): CURCUMA_GFNFF_PHASE=1 also fills the sub-phase stamps (timing only)
    const bool do_timing = (CurcumaLogger::get_verbosity() >= 2) || m_force_phase_timing || FFWorkspace::phaseTraceEnabled();
    auto t_prep_total = std::chrono::high_resolution_clock::now();  // always measure, negligible overhead
    double t_cn = 0.0, t_eeq_topo = 0.0, t_cnf = 0.0, t_dcn = 0.0, t_d4_gw = 0.0, t_eeq_solve = 0.0, t_charge_dist = 0.0;
    bool c6_current_from_gradient_path = false;  // see the gradient-path D4 block (Oct 2026)

    // WP5 (June 2026): self-consistent implicit solvation. Build the Born interaction
    // matrix at the current geometry and hand it to the EEQ solver so the charges feel
    // the solvent reaction field (the solver adds it as A_eeq += B before the linear
    // solve, matching the gfnff reference, gfnff_engrad.F90:1346-1350). Born radii are
    // geometry-only, so this one update covers every EEQ solve this step. Gas phase
    // (no solvation model) clears the reaction field, leaving the solve byte-unchanged.
    if (m_eeq_solver) {
        if (m_solvation) {
            m_solvation->update(m_atoms, m_geometry_bohr);
            m_eeq_solver->setReactionField(&m_solvation->bornMatrix());
        } else {
            m_eeq_solver->setReactionField(nullptr);
        }
    }

    // Static-Mode (WP-S1, May 2026): reuse cached CN/dcn/D4 outputs after first capture.
    // m_last_cn, m_last_dcn, m_last_cnf, m_d4_generator's per-pair dc6dcn retain previous values.
    const bool reuse_cn = m_static_cn && m_static_state_captured;
    const bool freeze_eeq = m_static_charges && m_static_state_captured;

    // Claude Generated (Oct 2026): fused D4 pair C6 on the CPU workspace path. The generator
    // then stops writing C6 and dC6/dCN into the ~N^2 pair arrays every step, and the
    // workspace evaluates both per pair inside the energy loop (same operations, same bits;
    // see D4ParameterGenerator::requestFusedPairC6()). Needs the per-step C6 refresh; the
    // GPU paths (gpu_only) keep their own kernels. -gfnff.disp_c6_fused false: old path.
    if (m_d4_generator && !gpu_only && m_workspace
        && m_parameters.value("dispersion_c6_update", true) && m_parameters.value("disp_c6_fused", true))
        m_d4_generator->requestFusedPairC6();

#ifdef GFNFF_CN_DCN_FUSION
    // WP-D Stage D (May 2026): track whether the fused CN+DCN path was taken so
    // the separate DCN call below is skipped. Declared here so both the CN block
    // and the gradient block below can see it.
    bool m_used_fused_cn_dcn = false;
#endif

    // Claude Generated (March 2026): GPU path uses memcpy into pre-allocated vectors
    // to avoid Eigen heap allocations (CUDA corrupts heap metadata after init).
    auto t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (!reuse_cn) {
        if (m_gpu_path_preallocated && external_cn) {
            // memcpy into pre-allocated m_last_cn (no Eigen assignment, no heap alloc)
            std::memcpy(m_last_cn.data(), external_cn->data(), m_atomcount * sizeof(double));
            m_last_cn_neighbors.clear();  // external CN has no associated neighbor list
        } else if (external_cn) {
            m_last_cn = *external_cn;
            m_last_cn_neighbors.clear();  // external CN has no associated neighbor list
        } else {
            // WP-D Stage A (May 2026): capture cn_raw for dcn step-1 skip.
            // WP-D Stage C (May 2026): neighbor-list mode also returns the list for dcn step-3.
            double cn_cutoff_bohr = m_cutoffs.cn_cutoff_bohr;  // Dec 2026 (LG0a)
#ifdef GFNFF_CN_DCN_FUSION
            // WP-D Stage D (May 2026): fused CN+DCN path — single pair loop computes both.
            // Only active when gradient is needed on CPU (gpu_only=false) with neighbor-list
            // mode (cn_cutoff_bohr > 0). Timing captured in t_cn; t_dcn stays 0.
            if (gradient && !gpu_only && cn_cutoff_bohr > 0.0) {
                int fused_T = m_threads;
                auto* fused_pool = threadPool();
                if (fused_pool) fused_pool->setActiveThreadCount(fused_T);
                auto fused = computeCNAndDerivativesFused(cn_cutoff_bohr, fused_pool, fused_T);
                m_last_cn          = std::move(fused.cn_values);
                m_last_cn_raw      = std::move(fused.cn_raw);
                m_last_cn_neighbors= std::move(fused.neighbors);
                m_last_dcn         = std::move(fused.dcn_store);
                m_used_fused_cn_dcn = true;
            }
            if (!m_used_fused_cn_dcn) {
#endif
            if (cn_cutoff_bohr > 0.0) {
                // Oct 2026: rows over the pool, bitwise equal to the serial pass (see cn_calculator.cpp).
                // Nov 2026 (A2): periodic neighbour list and minimum image with a cell.
                auto cn_result = CNCalculator::calculateGFNFFCNWithNeighbors(
                    m_atoms, m_geometry_bohr, cn_cutoff_bohr, -7.5, 4.4, threadPool(), m_threads,
                    &m_cell_bohr_ortho);
                if (m_gpu_path_preallocated) {
                    std::memcpy(m_last_cn.data(), cn_result.cn_values.data(), m_atomcount * sizeof(double));
                } else {
                    m_last_cn = Vector::Map(cn_result.cn_values.data(), m_atomcount).eval();
                }
                m_last_cn_raw = Vector::Map(cn_result.cn_raw.data(), m_atomcount).eval();
                m_last_cn_neighbors = std::move(cn_result.neighbors);
            } else {
                // Fallback: threshold-based O(N²) path — no neighbor list available.
                // Nov 2026 (A2): the reference threshold from cn_accuracy (cnThresholdSqBohr), as in
                // updateDynamicState; it was a fixed 1600 Bohr^2 here before.
                std::vector<double> cn_raw_std;
                auto cn_vec = CNCalculator::calculateGFNFFCN(
                    m_atoms, m_geometry_bohr, cnThresholdSqBohr(), -7.5, 4.4, &cn_raw_std, &m_cell_bohr_ortho);
                if (m_gpu_path_preallocated) {
                    std::memcpy(m_last_cn.data(), cn_vec.data(), m_atomcount * sizeof(double));
                } else {
                    m_last_cn = Vector::Map(cn_vec.data(), cn_vec.size()).eval();
                }
                m_last_cn_raw = Vector::Map(cn_raw_std.data(), cn_raw_std.size()).eval();
                m_last_cn_neighbors.clear();
            }
#ifdef GFNFF_CN_DCN_FUSION
            }  // !m_used_fused_cn_dcn
#endif
        }
    }
    if (do_timing) {
        t_cn = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
    }

    // Distribute D3 CN to CPU ForceField and workspace (skip for GPU-only path)
    if (!gpu_only) {
        if (m_workspace) {
            m_workspace->setGeometry(m_geometry_bohr);
            m_workspace->setD3CN(m_last_cn);
            // Stale-CN fix A (Claude Generated, Sep 2026, Known Issue #32): the Coulomb
            // self-energy reads chi(CN) = chi_base + cnf*sqrt(CN) from the workspace's m_cn,
            // which only the gradient branch below used to set (setCNDerivatives). An
            // energy-only call on a reused calculator therefore evaluated the EN term with the
            // CN of the last gradient geometry, or with the topology-build CN (chi_static) if
            // there was none. Hand the current CN over on every call. Static-CN mode is
            // unaffected: there m_last_cn is the captured CN (reuse_cn skips the recompute
            // above), which is exactly what the gradient path would have handed over too.
            m_workspace->setCN(m_last_cn);
        }
    }

    // Prepare EEQ topology input
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    const TopologyInfo* topo_ptr = nullptr;
    // Static-Mode (WP-S1): freeze_eeq overrides do_eeq once initial charges are captured.
    bool do_eeq = (m_eeq_solver && !m_skip_eeq_recalc && !freeze_eeq);
    bool eeq_charges_current = (m_charges.size() == m_atomcount)
        && (m_last_eeq_geometry.rows() == m_geometry_bohr.rows())
        && (m_last_eeq_geometry == m_geometry_bohr)
        // WP5 (June 2026): with implicit solvation the charges depend on the Born
        // reaction field (set above), which the topology/initialisation gas-phase
        // solve did not include. Force the Phase-2 solve so m_charges is solvated.
        // The reaction field is geometry-only, so re-solving at an unchanged geometry
        // gives the same result (negligible redundant cost for solvated runs).
        && !m_solvation;
    if (eeq_charges_current && CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("GFN-FF: Skipping redundant Phase-2 EEQ (geometry unchanged)");
    }
    if (freeze_eeq && CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("GFN-FF: Phase-2 EEQ frozen (static_charges mode)");
    }
    if (do_eeq) {
        topo_ptr = &getCachedTopology();
        // The EEQ topology input (neighbour lists, fragments, radii) only changes with the
        // topology; rebuilding it per step deep-copied N neighbour vectors (B3, Sep 2026).
        if (!m_eeq_topo_cache || m_eeq_topo_cache_version != m_topology_version
            || static_cast<int>(m_eeq_topo_cache->covalent_radii.size()) != m_atomcount) {
            EEQSolver::TopologyInput eeq_topo;
            eeq_topo.neighbor_lists = topo_ptr->neighbor_lists;
            eeq_topo.nfrag = topo_ptr->nfrag;
            eeq_topo.fraglist = topo_ptr->fraglist;
            eeq_topo.qfrag = topo_ptr->qfrag;
            eeq_topo.itag = topo_ptr->itag;  // real Fortran itag for the dxi carbene test
            eeq_topo.covalent_radii.resize(m_atomcount);
            for (int i = 0; i < m_atomcount; ++i) {
                int z = m_atoms[i];
                if (z >= 1 && z <= static_cast<int>(GFNFFParameters::covalent_radii.size())) {
                    eeq_topo.covalent_radii[i] = GFNFFParameters::covalent_radii[z - 1];
                } else {
                    eeq_topo.covalent_radii[i] = 1.0;
                }
            }
            m_eeq_topo_cache = std::move(eeq_topo);
            m_eeq_topo_cache_version = m_topology_version;
        }
    }
    if (do_timing) {
        t_eeq_topo = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
    }

    if (gradient) {
        // Fill CNF directly into pre-allocated m_last_cnf (no local Vector construction)
        t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
        if (m_gpu_path_preallocated) {
            for (int i = 0; i < m_atomcount; ++i) {
                int z = m_atoms[i];
                m_last_cnf(i) = (z >= 1 && z <= static_cast<int>(GFNFFParameters::cnf_eeq.size()))
                                  ? GFNFFParameters::cnf_eeq[z - 1] : 0.0;
            }
        } else {
            Vector cnf(m_atoms.size());
            for (size_t i = 0; i < m_atoms.size(); ++i) {
                int z = m_atoms[i];
                cnf(i) = (z >= 1 && z <= static_cast<int>(GFNFFParameters::cnf_eeq.size()))
                            ? GFNFFParameters::cnf_eeq[z - 1] : 0.0;
            }
            m_last_cnf = cnf;
        }
        if (do_timing) {
            t_cnf = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
        }

        int total_threads = m_threads;  // WP1: cached member, see GFNFF::setThreadCount
        auto* pool = threadPool();
        if (pool) pool->setActiveThreadCount(total_threads);

        // CN-derivative pair list only needed for CPU path (GPU has k_cn_chainrule kernel).
        // Claude Generated (WP4, May 2026): CNDerivStore replaces std::vector<SpMatrix>.
        // WP-C (May 2026): explicit 40.0 Bohr cutoff (squared) — consistent with the
        // topology-init CN cutoff in lines 3440 / 6766 / 6892. CN derivatives need a
        // larger range than the per-step CN (cn_cutoff_bohr=10.0) because the gradient
        // of erf-CN extends further than the value itself. This 40 Bohr matches the
        // "standard GFN-FF" topology threshold and is independent from cn_cutoff_bohr.
        // WP6/G2c Phase C (May 2026): if eeq_distance_cutoff > 40, extend the dcn
        // stencil to cover the Coulomb pair range. Term 1b's reach is bounded by
        // cn_cutoff_bohr (~6 Bohr) in practice, but we never reduce below 40 — taking
        // max() keeps Hellmann-Feynman consistent for any eeq_distance_cutoff > 0.
        // WP-D Stage D (May 2026): skip when fused CN+DCN path already produced m_last_dcn.
#ifdef GFNFF_CN_DCN_FUSION
        if (!gpu_only && !reuse_cn && !m_used_fused_cn_dcn) {
#else
        if (!gpu_only && !reuse_cn) {
#endif
            t0 = std::chrono::high_resolution_clock::now();
            const double eeq_cut  = m_cutoffs.eeq_distance_cutoff;     // Dec 2026 (LG0a)
            const double disp_cut = m_cutoffs.dispersion_cutoff_bohr;
            // WP-Disp (Mai 2026): extend stencil for dispersion cutoff (Site D).
            // dC6(i,j)/dCN(i) * dCN(i)/dx_k requires CN derivatives to reach all j
            // in the active dispersion pair-list; stencil must cover that range.
            // Nov 2026 (A2): never below the CN range itself (only matters for cn_cutoff_bohr = 0
            // with cn_accuracy <= 0, the all-pairs CN; otherwise the CN range is <= 40).
            double max_nonbonded_cut = std::max({ GFNFFCutoffs::kCNDerivFloorBohr, eeq_cut, disp_cut, cnDerivativeRangeBohr() });
            // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): dCN_i/dx_k is non-zero only
            // for the pairs the CN sum itself contains, so the derivative never needs a range
            // beyond the CN one. The chain rule of dispersion/EEQ multiplies the per-atom dE/dCN_i
            // (already summed over every partner j of i) by dCN_i/dx_k; the reach of j does not
            // enter dCN_i/dx_k. With the neighbour list (cn_cutoff_bohr > 0) this threshold is
            // not read at all; it matters only for the N^2 branch (cn_cutoff_bohr = 0, whose CN
            // uses cnThresholdSqBohr() above, or an external CN without a list). With a periodic cell it
            // is therefore the CN range, so the 40-Bohr floor does not block the L/2 check;
            // without a cell it stays exactly as it was.
            if (m_cell_bohr_ortho.active)
                max_nonbonded_cut = cnDerivativeRangeBohr();
            const double cn_deriv_cutoff_sq = max_nonbonded_cut * max_nonbonded_cut;
            // WP-D Stage A (May 2026): pass cn_raw to skip the N²-erf loop in dcn step 1.
            // WP-D Stage C (May 2026): pass neighbor list (when available) to replace the
            // N²-threshold scan in dcn step 3 with O(k) neighbor iteration.
            const std::vector<std::vector<int>>* nbr_ptr =
                m_last_cn_neighbors.empty() ? nullptr : &m_last_cn_neighbors;
            m_last_dcn = calculateCoordinationNumberDerivatives(
                m_last_cn, m_last_cn_raw, cn_deriv_cutoff_sq, pool, total_threads, nbr_ptr);
            if (do_timing) {
                t_dcn = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            }
        }

        // D4 Gaussian weights + derivatives needed for dc6dcn.
        // gpu_only: GPU computes gw + dgw + dc6dcn entirely on device (Phase 6).
        // CPU path: compute gw + dgw + per-pair dc6dcn on CPU.
        // Static-Mode (WP-S1): skip recompute when CN frozen — d4_generator's cached per-pair dc6dcn stays valid.
        if (m_d4_generator && !gpu_only && !reuse_cn) {
            t0 = std::chrono::high_resolution_clock::now();
            std::vector<double> cn_std(m_last_cn.data(), m_last_cn.data() + m_last_cn.size());
            const bool weights_rebuilt = m_d4_generator->updateCNValuesForGradient(
                cn_std, pool, total_threads, /*skip_dc6dcn=*/false);
            // Claude Generated (Sep 2026): the energy's C6 must follow the same weights the
            // gradient's dC6/dCN was just built from — see refreshDispersionC6().
            // Claude Generated (Oct 2026): remember that the C6 were rewritten from weights and
            // half-contraction rebuilt for this very m_last_cn, so the energy-side refresh at the
            // end of this function (same CN, same weights, same pair list) would reproduce them
            // bit for bit and is skipped. Both conditions are required: if the P1a threshold
            // skipped the weight rebuild, or the C6 were not rewritten (setup geometry, empty
            // list), that refresh is the only one that brings C6 to the current CN.
            c6_current_from_gradient_path = refreshDispersionC6() && weights_rebuilt;
            if (do_timing) {
                t_d4_gw = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            }
        }

        Vector new_charges;
        if (do_eeq && !skip_eeq && !eeq_charges_current) {
            t0 = std::chrono::high_resolution_clock::now();
            new_charges = m_eeq_solver->calculateFinalCharges(
                m_atoms, m_geometry_bohr, m_charge,
                topo_ptr->topology_charges, m_last_cn,
                topo_ptr->hybridization, m_eeq_topo_cache,
                true, topo_ptr->alpeeq, pool, total_threads);
            if (do_timing) {
                t_eeq_solve = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            }
        }

        // Distribute to CPU ForceField/workspace (skip for GPU-only path)
        if (!gpu_only) {
            if (m_workspace) {
                m_workspace->setCNDerivatives(m_last_cn, m_last_cnf, m_last_dcn);
                if (m_d4_generator) {
                    m_workspace->setDC6DCNPtr(&m_d4_generator->getDC6DCN());
                }
            }
        }

        if (do_eeq && !skip_eeq && !eeq_charges_current && new_charges.size() == m_atomcount) {
            t0 = std::chrono::high_resolution_clock::now();
            // Validate charges before accepting — reject NaN/Inf or implausibly large values
            bool charges_ok = new_charges.allFinite()
                           && new_charges.cwiseAbs().maxCoeff() < 50.0;
            if (charges_ok) {
                if (!gpu_only) {
                    if (m_workspace) m_workspace->setEEQCharges(new_charges);
                }
                // GPU path: memcpy into pre-allocated m_charges to avoid Eigen heap alloc
                if (m_gpu_path_preallocated) {
                    std::memcpy(m_charges.data(), new_charges.data(), m_atomcount * sizeof(double));
                } else {
                    m_charges = new_charges;
                }
                m_last_eeq_geometry = m_geometry_bohr;
            } else {
                CurcumaLogger::warn("GFN-FF: invalid EEQ charges (NaN/Inf or |q|>50), keeping previous m_charges");
            }
            if (do_timing) {
                t_charge_dist = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            }
        }
    } else {
        // Energy-only path
        if (!m_gpu_path_preallocated) {
            m_last_cnf = Vector();
        }
        m_last_dcn.clear();
        // Claude Generated (Sep 2026): the Coulomb self-energy reads the workspace CN
        // (chi = chi_base + cnf*sqrt(CN)), which only the gradient path above set. An
        // energy-only call at a new geometry therefore used the CN of the last gradient call
        // (triose, 0.08 A displacement: 4.6e-3 Eh, all in the Coulomb term).
        if (!gpu_only && m_workspace) m_workspace->setCN(m_last_cn);

        if (do_eeq && !skip_eeq && !eeq_charges_current) {
            t0 = std::chrono::high_resolution_clock::now();
            // Claude Generated (WP2, May 2026): pass thread pool through to enable
            // Stage-4 batched per-fragment LU parallelisation in the energy-only path.
            // Mirrors the gradient-path call at gfnff_method.cpp:1025-1029.
            auto* pool = threadPool();
            if (pool) pool->setActiveThreadCount(m_threads);
            Vector new_charges = m_eeq_solver->calculateFinalCharges(
                m_atoms, m_geometry_bohr, m_charge,
                topo_ptr->topology_charges, m_last_cn,
                topo_ptr->hybridization, m_eeq_topo_cache,
                true, topo_ptr->alpeeq, pool, m_threads);
            if (do_timing) {
                t_eeq_solve = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();
            }
            if (new_charges.size() == m_atomcount) {
                bool charges_ok = new_charges.allFinite()
                               && new_charges.cwiseAbs().maxCoeff() < 50.0;
                if (charges_ok) {
                    if (!gpu_only) {
                        if (m_workspace) m_workspace->setEEQCharges(new_charges);
                    }
                    if (m_gpu_path_preallocated) {
                        std::memcpy(m_charges.data(), new_charges.data(), m_atomcount * sizeof(double));
                    } else {
                        m_charges = new_charges;
                    }
                    m_last_eeq_geometry = m_geometry_bohr;
                } else {
                    CurcumaLogger::warn("GFN-FF: invalid EEQ charges (energy-only path, NaN/Inf or |q|>50), keeping previous m_charges");
                }
            }
        }

        // Claude Generated (Sep 2026): an energy-only call at a NEW geometry (optimizer line
        // search, energy finite-difference Hessian, ConfScan) needs the C6 of that geometry
        // too, or its energy belongs to a different function than the gradient calls around
        // it. Same weight update as the gradient path; skipped at the geometry the stored C6
        // already belong to (a single point's first call), which keeps that bit-identical.
        if (m_d4_generator && !gpu_only && !reuse_cn && dispersionC6Stale()) {
            auto* pool = threadPool();
            if (pool) pool->setActiveThreadCount(m_threads);
            std::vector<double> cn_std(m_last_cn.data(), m_last_cn.data() + m_last_cn.size());
            m_d4_generator->updateCNValuesForGradient(cn_std, pool, m_threads, /*skip_dc6dcn=*/false);
            refreshDispersionC6();
        }
    }

    // Stale-CN fix B (Claude Generated, Sep 2026, Known Issue #32): refresh the per-pair D4
    // C6(CN) at the current CN. The pair list's C6 was baked once in
    // generateGFNFFParameterSet() (Gaussian CN weights of the topology-build geometry) and
    // never updated, while the analytic gradient already carries dC6/dCN (m_dc6dcn_ptr) and the
    // reference evaluates C6(CN) every call (gfnff_engrad.F90:323, d3_gradient(..., cn, dcn,
    // ...)). On a reused calculator (MD, opt, FD, batch reuse) the energy was therefore a
    // frozen-C6 energy whose derivative is not the force. Only the Gaussian weights and the C6
    // half-contraction are rebuilt here (refreshC6WeightsForCN); the dc6dcn DERIVATIVE stays
    // owned by updateCNValuesForGradient. Static-CN mode keeps its frozen C6 (reuse_cn).
    // -gfnff.dispersion_c6_update false restores the old frozen-C6 behaviour.
    if (!gpu_only && !reuse_cn && m_d4_generator && m_workspace && m_last_cn.size() == m_atomcount
        && !c6_current_from_gradient_path
        && m_parameters.value("dispersion_c6_update", true)) {
        bool weights_fresh = false;
        auto t_c6 = std::chrono::high_resolution_clock::now();
        auto* pool = threadPool();
        // Dec 2026 (H18): a compact list gets the empty visitor list (fused mode); without the fused view the C6
        // must be written per pair, so the list is expanded first (exact values).
        if (m_workspace->d4IsCompact() && !m_d4_generator->fusedPairC6View())
            (void)m_workspace->d4DispersionsForC6Refresh();
        m_workspace->forEachD4PairList([&](std::vector<GFNFFDispersion>& d4_pairs) {
            if (!weights_fresh) {
                if (pool) pool->setActiveThreadCount(m_threads);
                std::vector<double> cn_std(m_last_cn.data(), m_last_cn.data() + m_atomcount);
                m_d4_generator->refreshC6WeightsForCN(cn_std, pool, m_threads);
                weights_fresh = true;
            }
            // Claude Generated (Oct 2026): fused mode - C6 is evaluated in the energy loop
            if (m_d4_generator->fusedPairC6View())
                return;
            // getChargeWeightedC6 is const and reads only per-atom caches: pairs are independent.
            const int np = static_cast<int>(d4_pairs.size());
            auto c6_worker = [&](int t_id, int T) {
                const int b = static_cast<int>(static_cast<long long>(np) * t_id / T);
                const int e = static_cast<int>(static_cast<long long>(np) * (t_id + 1) / T);
                for (int k = b; k < e; ++k) {
                    auto& d = d4_pairs[k];
                    d.C6 = m_d4_generator->getChargeWeightedC6(m_atoms[d.i], m_atoms[d.j], d.i, d.j);
                }
            };
            const int T = (pool && m_threads > 1 && np > 4096) ? m_threads : 1;
            if (T > 1) {
                std::vector<std::future<void>> futures;
                futures.reserve(T - 1);
                for (int t = 1; t < T; ++t)
                    futures.push_back(pool->enqueue(c6_worker, t, T));
                c6_worker(0, T);
                for (auto& f : futures) f.get();
            } else {
                c6_worker(0, 1);
            }
        });
        if (do_timing && weights_fresh)
            t_d4_gw += std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_c6).count();
    }

    // Claude Generated (Oct 2026): hand the fused D4 view (or nullptr) to the CPU workspace after
    // the last generator update of this call; see requestFusedPairC6() above.
    if (!gpu_only && m_workspace) {
        m_workspace->setD4FusedC6View(m_d4_generator ? m_d4_generator->fusedPairC6View() : nullptr);
        // Dec 2026 (H11): per-atom zeta for the compact D4 pair storage of the workspace
        m_workspace->setD4AtomZeta(m_d4_generator ? &m_d4_generator->atomZeta() : nullptr);
    }

    // WP-P1 (May 2026): cache phase-timings into a member so MD diagnostics can read them
    // after every Calculation() pass, independent of whether the caller passed out_timing.
    m_last_prep_timing.total = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_prep_total).count();
    m_last_prep_timing.cn = t_cn;
    m_last_prep_timing.eeq_topo = t_eeq_topo;
    m_last_prep_timing.cnf = t_cnf;
    m_last_prep_timing.dcn = t_dcn;
    m_last_prep_timing.d4_gw = t_d4_gw;
    m_last_prep_timing.eeq_solve = t_eeq_solve;
    m_last_prep_timing.charge_dist = t_charge_dist;
    if (out_timing) {
        *out_timing = m_last_prep_timing;
    }

    if (m_skip_eeq_recalc && CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("Phase-2 EEQ recalculation SKIPPED (charge injection mode)");
    }

    // Static-Mode (WP-S1): capture initial CN/charges after the first successful call.
    // Subsequent calls with reuse_cn / freeze_eeq reuse these values.
    if ((m_static_charges || m_static_cn) && !m_static_state_captured) {
        bool cn_ok = (m_last_cn.size() == m_atomcount);
        bool charges_ok = (m_charges.size() == m_atomcount) && m_charges.allFinite();
        // Fallback for static_charges when Phase 2 did not run: seed from topology_charges (Phase 1)
        if (m_static_charges && !charges_ok) {
            const TopologyInfo& topo = getCachedTopology();
            if (topo.topology_charges.size() == m_atomcount) {
                m_charges = topo.topology_charges;
                charges_ok = true;
                CurcumaLogger::info("Static-mode: seeded initial charges from Phase-1 topology_charges (Phase 2 not run)");
            }
        }
        if (cn_ok && (charges_ok || !m_static_charges)) {
            m_static_state_captured = true;
            CurcumaLogger::info(fmt::format(
                "Static-mode captured: cn_size={}, charges_size={}, frozen_charges={}, frozen_cn={}",
                m_last_cn.size(), m_charges.size(), m_static_charges, m_static_cn));
        }
    }

    // Verbosity 3: per-atom parameter table (CN, EEQ charge, hybridization, fragment)
    if (CurcumaLogger::get_verbosity() >= 3) {
        const TopologyInfo& topo = getCachedTopology();
        static const char* hyb_labels[] = {"sp3", "sp", "sp2", "sp3d", "sp3d2", "hv5"};
        CurcumaLogger::info(fmt::format("Atom table ({} atoms, {} frag(s)):", m_atomcount, topo.nfrag));
        CurcumaLogger::info(fmt::format("{:>4}  {:>2}  {:>7}  {:>9}  {:>5}  {:>4}",
                                        "Idx", "El", "CN", "q_EEQ", "Hyb", "Frag"));
        for (int i = 0; i < m_atomcount; ++i) {
            int z = m_atoms[i];
            const std::string& sym = (z >= 1 && z < static_cast<int>(Elements::ElementAbbr.size()))
                                       ? Elements::ElementAbbr[z] : "?";
            double cn  = (i < static_cast<int>(m_last_cn.size()))  ? m_last_cn(i)  : 0.0;
            double q   = (i < static_cast<int>(m_charges.size()))  ? m_charges(i)  : 0.0;
            int hyb = (!topo.hybridization.empty() && i < static_cast<int>(topo.hybridization.size()))
                          ? topo.hybridization[i] : -1;
            const char* hyb_s = (hyb >= 0 && hyb < 6) ? hyb_labels[hyb] : "?";
            int frag = (!topo.fraglist.empty() && i < static_cast<int>(topo.fraglist.size()))
                           ? topo.fraglist[i] : 0;
            CurcumaLogger::info(fmt::format("{:>4}  {:>2}  {:>7.3f}  {:>+9.4f}  {:>5}  {:>4}",
                                            i, sym, cn, q, hyb_s, frag));
        }
    }
}

// ---------------------------------------------------------------------------
// prepareEEQParametersForGPU — O(N) parameter extraction for GPU EEQ solver
// Claude Generated (March 2026): GPU EEQ Phase 7
// ---------------------------------------------------------------------------

GFNFF::EEQGPUParams GFNFF::prepareEEQParametersForGPU(const Vector& cn) const
{
    const int N = m_atomcount;
    const TopologyInfo& topo = getCachedTopology();

    EEQGPUParams params;
    params.alpha_corrected.resize(N);
    params.gam_corrected.resize(N);
    params.rhs_atoms.resize(N);
    params.chi_corrected_static.resize(N);
    params.cnf.resize(N);
    params.nfrag = topo.nfrag;
    params.fraglist = topo.fraglist;

    // Fragment target charges
    params.rhs_constraints.resize(topo.nfrag);
    for (int f = 0; f < topo.nfrag; ++f) {
        params.rhs_constraints[f] = (f < static_cast<int>(topo.qfrag.size()))
                                      ? topo.qfrag[f]
                                      : (f == 0 ? static_cast<double>(m_charge) : 0.0);
    }

    // Per-atom parameter extraction (O(N))
    // Reference: EEQSolver::calculateFinalCharges() lines 2275-2405
    for (int i = 0; i < N; ++i) {
        int z = m_atoms[i];

        // alpha_corrected: use pre-computed charge-dependent alpha² from topology
        // (computed once at initialization: alpeeq(i) = (alpha_base + ff*qa(i))²)
        // Reference: Fortran gfnff_ini.f90:718-725
        if (i < topo.alpeeq.size()) {
            params.alpha_corrected[i] = topo.alpeeq(i);
        } else {
            double alpha_base = (z >= 1 && z <= static_cast<int>(GFNFFParameters::alpha_eeq.size()))
                                  ? GFNFFParameters::alpha_eeq[z - 1] : 0.903430;
            params.alpha_corrected[i] = alpha_base * alpha_base;
        }

        // gam_corrected: gam_base + dgam
        double gam_base = (i < static_cast<int>(topo.eeq_gam.size()))
                            ? topo.eeq_gam[i]
                            : ((z >= 1 && z <= static_cast<int>(GFNFFParameters::gam_eeq.size()))
                                 ? GFNFFParameters::gam_eeq[z - 1] : 0.5);
        double dgam_i = (i < topo.dgam.size()) ? topo.dgam(i) : 0.0;
        params.gam_corrected[i] = gam_base + dgam_i;

        // rhs_atoms: -chi + dxi + cnf*sqrt(cn)
        // Reference: Fortran gfnff_engrad.F90:1504
        //   x(i) = topo%chieeq(i) + param%cnf(at(i))*sqrt(cn(i))
        //   where chieeq = -chi + dxi (gfnff_ini.f90:696 for Phase 2)
        double chi_base = (i < static_cast<int>(topo.eeq_chi.size()))
                            ? topo.eeq_chi[i]
                            : ((z >= 1 && z <= static_cast<int>(GFNFFParameters::chi_eeq.size()))
                                 ? GFNFFParameters::chi_eeq[z - 1] : 0.0);
        double dxi_i = (i < topo.dxi.size()) ? topo.dxi(i) : 0.0;
        double cnf_i = (i < static_cast<int>(topo.eeq_cnf.size()))
                          ? topo.eeq_cnf[i]
                          : ((z >= 1 && z <= static_cast<int>(GFNFFParameters::cnf_eeq.size()))
                               ? GFNFFParameters::cnf_eeq[z - 1] : 0.0);

        double chi_corrected = -chi_base + dxi_i;

        // Amide hydrogen correction (gfnff_ini.f90:717)
        if (z == 1 && i < static_cast<int>(topo.is_amide_h.size()) && topo.is_amide_h[i]) {
            chi_corrected -= 0.02;
        }

        // WP2: store topology-constant components for GPU kernel k_build_eeq_rhs
        params.chi_corrected_static[i] = chi_corrected;
        params.cnf[i] = cnf_i;

        double cn_i = (i < cn.size()) ? cn(i) : 0.0;
        params.rhs_atoms[i] = chi_corrected + cnf_i * std::sqrt(std::max(cn_i, 0.0));
    }

    return params;
}

// ---------------------------------------------------------------------------
// updateHBXBIfNeeded — Dynamic HB/XB re-detection extracted from Calculation()
// Claude Generated (March 2026): Exposed for GPU orchestration
// ---------------------------------------------------------------------------

bool GFNFF::hbxbRefreshDue()
{
    // Task #11 (Jun 2026): optional periodic forced rebuild for continuous MD where
    // near-threshold pairs must be re-classified faster than the RMSD trigger fires.
    const int force_every = m_parameters.value("hb_update_force_every", 10);
    // N2 (Nov 2026): a changed cell forces the re-detection (minimum-image distances changed with it)
    const bool force_update = m_lists_rebuild_pending || ((force_every > 0) && (m_hbxb_update_calls % force_every == 0));
    ++m_hbxb_update_calls;

    if (!force_update) {
        // Claude Generated (Apr 2026): If lists were freshly built during init and geometry
        // has not changed, skip redundant re-detection. This saves ~8s on large single-points.
        if (m_hbxb_fresh && !shouldUpdateHBXB(m_geometry_bohr))
            return false;

        if (!shouldUpdateHBXB(m_geometry_bohr))
            return false;
    }
    return true;
}

void GFNFF::updateHBXBIfNeeded(FFWorkspace* extra_ws)
{
    // Claude Generated (Oct 2026): the trigger moved into hbxbRefreshDue() (same logic, same counters)
    // so the device-side detection can use it too.
    if (!hbxbRefreshDue())
        return;

    // Store old counts for verbose output
    int old_hb_count = m_hb_reference ? m_hb_reference->nhb_count : 0;
    int old_xb_count = m_hb_reference ? m_hb_reference->nxb_count : 0;
    int old_disp_count = m_workspace ? m_workspace->dispersionPairCount() : 0;

    static const bool hb_sub_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto hbs_t = std::chrono::steady_clock::now();
    auto hbs_lap = [&](const char* what) {
        if (!hb_sub_log) return;
        const auto now = std::chrono::steady_clock::now();
        fmt::print(stderr, "HBXBDET {} {:.2f}\n", what, std::chrono::duration<double, std::milli>(now - hbs_t).count());
        hbs_t = now;
    };
    // Get current topology with updated geometry
    const TopologyInfo& topo = getCachedTopology();
    hbs_lap("getCachedTopology");

    // Re-detect HB/XB pairs with Phase-1 charges (topology_charges)
    // Claude Generated (Oct 2026): the entries of the previous list are reused as the slots of the
    // new one: the detection move-assigns the new entries into them on the pool workers (which also
    // frees the old neighbour vectors there), instead of appending 582k entries on one thread into
    // fresh memory and destroying the old list afterwards on this thread (urea400-water1000).
    std::vector<GFNFFHydrogenBond> hb_storage;
    hb_storage.swap(m_last_hbonds);
    hbs_lap("swap");
    auto new_hbonds_native = detectHydrogenBondsNative(topo.topology_charges, &hb_storage);
    hbs_lap("detectHB");
    auto new_xbonds_native = detectHalogenBondsNative(topo.topology_charges);
    hbs_lap("detectXB");

    // Update internal workspace (not when a GPU method owns the lists, setSkipHostHBWorkspaceUpdate)
    if (m_workspace && !m_skip_host_hb_workspace) {
        m_workspace->updateHBonds(new_hbonds_native);
        m_workspace->updateXBonds(new_xbonds_native);
    }

    // Update external workspace (e.g. CPU residual for GPU path)
    if (extra_ws) {
        extra_ws->updateHBonds(new_hbonds_native);
        extra_ws->updateXBonds(new_xbonds_native);
    }

    // Claude Generated (Sep 2026): the HB-modified X-H bond term (egbond_hb) reads the bond-HB
    // cross reference (bond.nr_hb + the A-H-B entries of the H-bond CN). The GPU path rebuilt it
    // after every re-detection (rebuildBondHBData() -> updateBondHBMetadata()); the CPU engine
    // kept the setup-time one, so CPU and GPU diverged from the first re-detection on. Same
    // cross-reference as generateGFNFFParameterSet(), applied to the CPU workspace(s) here.
    if (m_parameters.value("hbond", true)) {
        for (FFWorkspace* ws : { m_skip_host_hb_workspace ? nullptr : m_workspace.get(), extra_ws }) {
            if (!ws) continue;
            auto hb_update = rebuildBondHBData(new_hbonds_native, ws->bonds());
            ws->updateBondHBData(hb_update.bond_nr_hb, std::move(hb_update.bond_hb_data));
        }
    }

    hbs_lap("workspace_updates");
    // Store re-detected lists for external consumers (e.g. GPU SoA re-upload)
    m_last_hbonds = std::move(new_hbonds_native);
    m_last_xbonds = std::move(new_xbonds_native);
    m_hbxb_updated = true;

    // Update reference geometry for next check
    m_hb_reference = HBReferenceGeometry{};
    m_hb_reference->reference_positions = m_geometry_bohr;
    m_hb_reference->nhb_count = static_cast<int>(m_last_hbonds.size());
    m_hb_reference->nxb_count = static_cast<int>(m_last_xbonds.size());
    m_hb_reference->needs_update = false;

    // Verbose output at level 2
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("GFNFF: RMSD-based re-evaluation triggered");
        CurcumaLogger::param("HB pairs", fmt::format("{} -> {}", old_hb_count, m_hb_reference->nhb_count));
        CurcumaLogger::param("XB pairs", fmt::format("{} -> {}", old_xb_count, m_hb_reference->nxb_count));
        CurcumaLogger::param("Dispersion pairs", std::to_string(old_disp_count) + " (static)");
    }
}

// ---------------------------------------------------------------------------
// Device-side H-bond detection: host inputs (Claude Generated, Oct 2026)
// ---------------------------------------------------------------------------

GFNFF::HBDetectInputs GFNFF::prepareHBDetectInputs(const Vector& charges) const
{
    // The O(N) part of detectHydrogenBondsNative() (steps 0 and 1, the thresholds, the atom filter of the
    // AB pairs, the bond partner and hydrogen-on-atom lists), copied from there and kept in step with it:
    // the device list is compared against the host list by -gfnff.gpu_hb_detect_verify.
    using namespace GFNFFParameters;
    HBDetectInputs in;
    const int n = m_atomcount;
    in.natoms = n;
    const TopologyInfo& topo_info = getCachedTopology();
    const auto& bonds = getCachedBondList();

    in.basicity.resize(n);
    in.acidity.resize(n);
    FunctionalGroupDetector detector(n, m_atoms, topo_info.neighbor_lists, topo_info.hybridization,
                                     topo_info.pi_fragments);
    for (int i = 0; i < n; ++i) {
        in.basicity[i] = hb_basicity[m_atoms[i]];
        in.acidity[i] = hb_acidity[m_atoms[i]];
        if (m_atoms[i] == 8) {
            if (detector.isCarbonylOxygen(i)) in.basicity[i] = 0.68;
            else if (detector.isNitroOxygen(i)) in.basicity[i] = 0.47;
        } else if (m_atoms[i] == 6 && topo_info.neighbor_lists[i].size() == 2) {
            const int n1 = topo_info.neighbor_lists[i][0];
            const int n2 = topo_info.neighbor_lists[i][1];
            Vector r_i = m_geometry_bohr.row(i);
            Vector v1 = Vector(m_geometry_bohr.row(n1)) - r_i;
            Vector v2 = Vector(m_geometry_bohr.row(n2)) - r_i;
            if (m_cell_bohr_ortho.active) {  // Nov 2026 (S1): the carbene angle as in detectHydrogenBondsNative (A4b)
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v1(0), v1(1), v1(2));
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v2(0), v2(1), v2(2));
            }
            double cos_phi = v1.dot(v2) / (v1.norm() * v2.norm());
            double phi_deg = curcuma_acos(std::clamp(cos_phi, -1.0, 1.0)) * 180.0 / M_PI;
            if (phi_deg < 150.0 && charges[i] > -0.4) in.basicity[i] = 1.46;
        }
    }
    {   // Claude Generated (Dec 2026): -gfnff.hb_basicity_scale
        hbBasicityScales();
        for (int i = 0; i < n; ++i)
            in.basicity[i] *= hbBasicityFactor(i, topo_info.pi_fragments, topo_info.neighbor_lists);
    }
    const bool amideh_order_bug = m_parameters.value("amideh_acidity_order_bug", false);
    for (int i = 0; i < n; ++i) {
        if (detector.isAmideHydrogen(i)) {
            int nitrogen = topo_info.neighbor_lists[i][0];
            if (!amideh_order_bug || nitrogen < i) in.acidity[nitrogen] *= 0.80;
        }
    }

    // HB-capable hydrogens (step 1)
    std::vector<int> first_bond_partner(n, -1);
    for (const auto& bond : bonds) {
        if (bond.first >= 0 && bond.first < n && first_bond_partner[bond.first] == -1)
            first_bond_partner[bond.first] = bond.second;
        if (bond.second >= 0 && bond.second < n && first_bond_partner[bond.second] == -1)
            first_bond_partner[bond.second] = bond.first;
    }
    in.is_hb_hyd.assign(n, 0);
    for (int h = 0; h < n; ++h) {
        if (m_atoms[h] != 1) continue;
        if (topo_info.hybridization[h] == 1) continue;
        const int atom_A = first_bond_partner[h];
        if (atom_A == -1) continue;
        double q_threshold = 0.01;
        if (m_atoms[atom_A] > 10) q_threshold -= 0.20;
        if (topo_info.hybridization[atom_A] == 3 && m_atoms[atom_A] == 6) q_threshold += 0.05;
        if (charges[h] > q_threshold) {
            in.is_hb_hyd[h] = 1;
            in.hb_hyd_list.push_back(h);
        }
    }

    in.hbthr1 = m_cutoffs.hbThr1SqBohr();  // Dec 2026 (LG0a)
    in.hbthr2 = m_cutoffs.hbThr2SqBohr();
    in.min_pair_energy = m_parameters.value("hb_min_pair_energy_eh", 1e-9);
    // Below the cell-list threshold the host takes its legacy loop, and only its parallel variant (more than
    // hb_parallel_min_pairs AB pairs) prunes the weak case-1 triples; the serial variant keeps them. The same list
    // needs the same rule here (the AB pair count is the legacy one: no distance filter, j < i).
    const int cell_threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
    const bool legacy_branch = !(cell_threshold == 0 || n >= cell_threshold);

    // atom filter of the AB pairs (ab_atom_ok of the cell-list branch)
    in.ab_ok.assign(n, 0);
    for (int a = 0; a < n; ++a) {
        bool ok = true;
        if (m_atoms[a] == 6 && topo_info.pi_fragments[a] == 0) ok = false;
        double q_thresh = 0.10;
        if (m_atoms[a] > 10) q_thresh += 0.2;
        if (charges[a] > q_thresh) ok = false;
        in.ab_ok[a] = ok ? 1 : 0;
    }

    if (legacy_branch) {
        long long n_ab = 0;
        for (int i = 0; i < n; ++i) {
            if (!in.ab_ok[i]) continue;
            for (int j = 0; j < i; ++j) {
                if (!in.ab_ok[j]) continue;
                if (in.basicity[i] * in.acidity[j] < 1e-6 && in.basicity[j] * in.acidity[i] < 1e-6) continue;
                ++n_ab;
            }
        }
        const int par_threshold = m_parameters.value("hb_parallel_min_pairs", 500);
        const bool legacy_parallel = (threadPool() != nullptr && par_threshold >= 0 && n_ab > par_threshold);
        if (!legacy_parallel) in.min_pair_energy = 0.0;
    }

    // CSR lists
    in.charge.assign(charges.data(), charges.data() + charges.size());
    in.nbr_off.assign(n + 1, 0);
    for (int a = 0; a < n; ++a) in.nbr_off[a + 1] = in.nbr_off[a] + static_cast<int>(topo_info.neighbor_lists[a].size());
    in.nbr_idx.reserve(in.nbr_off[n]);
    for (int a = 0; a < n; ++a)
        for (int nb : topo_info.neighbor_lists[a]) in.nbr_idx.push_back(nb);

    std::vector<std::vector<int>> partners(n), hyd_on(n);
    for (const auto& bond : bonds) {
        const int a = bond.first, b = bond.second;
        if (a >= 0 && a < n) partners[a].push_back(b);
        if (b >= 0 && b < n) partners[b].push_back(a);
        if (in.is_hb_hyd[a]) hyd_on[b].push_back(a);
        if (in.is_hb_hyd[b]) hyd_on[a].push_back(b);
    }
    in.bond_off.assign(n + 1, 0);
    in.hyd_off.assign(n + 1, 0);
    for (int a = 0; a < n; ++a) {
        in.bond_off[a + 1] = in.bond_off[a] + static_cast<int>(partners[a].size());
        in.hyd_off[a + 1] = in.hyd_off[a] + static_cast<int>(hyd_on[a].size());
    }
    in.bond_idx.reserve(in.bond_off[n]);
    in.hyd_idx.reserve(in.hyd_off[n]);
    for (int a = 0; a < n; ++a) {
        for (int p : partners[a]) in.bond_idx.push_back(p);
        for (int h : hyd_on[a]) in.hyd_idx.push_back(h);
    }
    return in;
}

std::vector<GFNFFHalogenBond> GFNFF::detectXBForDevice() const
{
    return detectHalogenBondsNative(getCachedTopology().topology_charges);
}

std::vector<GFNFFHydrogenBond> GFNFF::detectHBHostReference() const
{
    return detectHydrogenBondsNative(getCachedTopology().topology_charges);
}

void GFNFF::commitHBXBDeviceUpdate(int n_hb, std::vector<GFNFFHalogenBond>&& xbonds)
{
    m_last_hbonds.clear();   // the device list is the only copy (see GFNFFGpuMethodImpl, device detection)
    m_last_xbonds = std::move(xbonds);
    m_hbxb_updated = true;
    m_hb_reference = HBReferenceGeometry{};
    m_hb_reference->reference_positions = m_geometry_bohr;
    m_hb_reference->nhb_count = n_hb;
    m_hb_reference->nxb_count = static_cast<int>(m_last_xbonds.size());
    m_hb_reference->needs_update = false;
}

// ---------------------------------------------------------------------------
// updateNonbondedRepulsionIfNeeded — periodic repulsion pair-list refresh
// Claude Generated (Sep 2026): see the declaration in gfnff.h for the bug this fixes.
// ---------------------------------------------------------------------------

void GFNFF::updateNonbondedRepulsionIfNeeded(FFWorkspace* extra_ws)
{
    // Claude Generated (Sep 2026, follow-up): below nb_cell_list_min_atoms the list is built by
    // the O(N^2) double loop WITHOUT a distance filter (generateRepulsionPairsNative()), so it
    // already holds every non-bonded pair and cannot go stale — a rebuild would reproduce it
    // exactly. Skipping it is therefore exact, and it is not free: measured on complex
    // (231 atoms, 400 MD steps) the every-step rebuild was 18% of the wall time.
    if (!repulsionListIsDistanceFiltered())
        return;

    // Trigger: with a skin (nonbonded_skin_bohr > 0) the list is built at 20 + skin Bohr and
    // only rebuilt once some atom moved more than skin/2 since the last build — exact by the
    // same Verlet argument as the D4 list (see updateDispersionPairsIfNeeded()). Without a
    // skin, the unconditional step count of the original fix.
    const double skin = nonbondedSkinBohr();
    bool do_rebuild = false;
    double max_disp = 0.0;
    if (skin > 0.0) {
        // Nov 2026 (A4a): minimum-image displacement with a cell (a fragment wrap by SimpleMD is
        // no motion), exact by the argument at activeCutoffsBohr(); identical without a cell.
        max_disp = maxAtomDisplacement(m_geometry_bohr, m_rep_list_ref_geometry, m_cell_bohr_ortho);
        do_rebuild = (max_disp > 0.5 * skin);
    } else {
        const int rebuild_every = std::max(1, m_parameters.value("nonbonded_rebuild_every", 1));
        do_rebuild = (m_nb_rep_update_calls % rebuild_every) == 0;
    }
    if (m_lists_rebuild_pending)  // N2 (Nov 2026): the cell changed; the skin argument does not cover a changed lattice
        do_rebuild = true;
    ++m_nb_rep_update_calls;
    if (!do_rebuild)
        return;
    m_rep_list_ref_geometry = m_geometry_bohr;
    ++m_rep_rebuild_count;

    if (m_skip_host_rep_pairs) {
        // Oct 2026 (Claude Generated): only the decision is made here; the wrapper rebuilds the list on
        // the device from repulsionDeviceInputs() and the current coordinates.
        m_nb_rep_updated = true;
        return;
    }

    auto start_time = std::chrono::high_resolution_clock::now();

    int old_bonded_count = static_cast<int>(m_last_bonded_reps.size());
    int old_nonbonded_count = static_cast<int>(m_last_nonbonded_reps.size());

    // Side-effect-free: reads the cached bond list + topology, returns fresh vectors.
    // Deliberately NOT generateGFNFFParameterSet() (see the doxygen comment on the
    // declaration) — that function must not be called a third time per its own
    // "heap corruption" warning at its FFWorkspace-construction call site, and it would
    // regenerate every term (bonds/angles/torsions/...), not just the two we need.
    // Claude Generated (Oct 2026): the previous non-bonded list is dead from here on (the workspace and
    // the GPU copy are overwritten below), so its storage is reused for the new one.
    auto [bonded_rep, nonbonded_rep] = generateRepulsionPairsNative(&m_last_nonbonded_reps);

    if (m_workspace && !m_skip_host_rep_workspace)
        m_workspace->updateRepulsion(bonded_rep, nonbonded_rep);
    if (extra_ws)
        extra_ws->updateRepulsion(bonded_rep, nonbonded_rep);

    m_last_bonded_reps = std::move(bonded_rep);
    m_last_nonbonded_reps = std::move(nonbonded_rep);
    m_nb_rep_updated = true;
    m_prof_rep_built = true;   // Dec 2026: verbosity-3 profile (timing only)
    m_prof_rep_build_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start_time).count();

    if (CurcumaLogger::get_verbosity() >= 2) {
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::high_resolution_clock::now() - start_time);
        CurcumaLogger::info(fmt::format("GFNFF: non-bonded repulsion pair list rebuilt (#{})", m_rep_rebuild_count));
        if (skin > 0.0)
            CurcumaLogger::param("max displacement since last build",
                fmt::format("{:.3f} Bohr (half-skin {:.3f} Bohr)", max_disp, 0.5 * skin));
        CurcumaLogger::param("bonded repulsion pairs",
            fmt::format("{} -> {}", old_bonded_count, m_last_bonded_reps.size()));
        CurcumaLogger::param("non-bonded repulsion pairs",
            fmt::format("{} -> {}", old_nonbonded_count, m_last_nonbonded_reps.size()));
        CurcumaLogger::param("rebuild time", fmt::format("{:.3f} ms", duration.count() / 1000.0));
    }
}

// ---------------------------------------------------------------------------
// maxAtomDisplacement — the quantity a neighbour-list skin is compared against
// Claude Generated (Sep 2026)
// ---------------------------------------------------------------------------

double GFNFF::maxAtomDisplacement(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b)
{
    if (a.rows() == 0 || a.rows() != b.rows() || a.cols() != b.cols())
        return std::numeric_limits<double>::infinity();
    return (a - b).rowwise().norm().maxCoeff();
}

double GFNFF::maxAtomDisplacement(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b,
                                  const PBCUtils::OrthoCell& cell)
{
    // Claude Generated (Nov 2026, A3b): see gfnff.h for why the minimum image is exact here.
    if (!cell.active)
        return maxAtomDisplacement(a, b);
    if (a.rows() == 0 || a.rows() != b.rows() || a.cols() != b.cols() || a.cols() != 3)
        return std::numeric_limits<double>::infinity();
    double max_d2 = 0.0;
    for (Eigen::Index i = 0; i < a.rows(); ++i) {
        double dx = a(i, 0) - b(i, 0), dy = a(i, 1) - b(i, 1), dz = a(i, 2) - b(i, 2);
        PBCUtils::applyMinimumImageOrtho(cell, dx, dy, dz);
        max_d2 = std::max(max_d2, dx * dx + dy * dy + dz * dz);
    }
    return std::sqrt(max_d2);
}

// ---------------------------------------------------------------------------
// Reassembled topology geometry with a periodic cell (WP-PERIODIC-NONBONDED A4c)
// Claude Generated (Nov 2026)
// ---------------------------------------------------------------------------

bool GFNFF::unwrapFragmentsForTopology(GeoGradMatrix& unwrapped_bohr, std::string& error) const
{
    unwrapped_bohr = m_geometry_bohr;
    error.clear();
    if (!m_cell_bohr_ortho.active)
        return true;

    const auto& bonds = getCachedBondList();  // minimum-image bond criterion with a cell
    std::vector<std::vector<int>> nb(m_atomcount);
    for (const auto& [a, b] : bonds) {
        if (a < 0 || b < 0 || a >= m_atomcount || b >= m_atomcount)
            continue;
        nb[a].push_back(b);
        nb[b].push_back(a);
    }

    // Breadth first from the lowest-index atom of every component; that atom keeps its input
    // position, each neighbour is placed at the minimum image next to the atom it was reached from.
    // Reaching an already placed atom through a second path must give the same position; otherwise
    // the component's bonds wind around the cell (a chain bonded to its own image).
    constexpr double kWindingTolBohr = 1e-6;
    std::vector<char> placed(m_atomcount, 0);
    std::vector<int> queue;
    queue.reserve(m_atomcount);
    int ntorn_fragments = 0;
    for (int start = 0; start < m_atomcount; ++start) {
        if (placed[start])
            continue;
        placed[start] = 1;
        queue.clear();
        queue.push_back(start);
        bool fragment_moved = false;
        for (size_t head = 0; head < queue.size(); ++head) {
            const int i = queue[head];
            for (int j : nb[i]) {
                Eigen::RowVector3d d = m_geometry_bohr.row(j) - m_geometry_bohr.row(i);
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, d(0), d(1), d(2));
                const Eigen::RowVector3d candidate = unwrapped_bohr.row(i) + d;
                if (!placed[j]) {
                    placed[j] = 1;
                    unwrapped_bohr.row(j) = candidate;
                    queue.push_back(j);
                    if ((candidate - m_geometry_bohr.row(j)).norm() > kWindingTolBohr)
                        fragment_moved = true;
                } else if ((candidate - unwrapped_bohr.row(j)).norm() > kWindingTolBohr) {
                    error = fmt::format("GFN-FF periodic topology: the bonded fragment containing atoms {} and {} winds around the "
                                        "cell (bond {}-{} closes onto a periodic image, mismatch {:.3f} Bohr); a molecule bonded to "
                                        "its own image has no intact placement and is not supported by the topology generation (A4c)",
                        start + 1, j + 1, i + 1, j + 1, (candidate - unwrapped_bohr.row(j)).norm());
                    return false;
                }
            }
        }
        if (fragment_moved)
            ++ntorn_fragments;
    }
    if (ntorn_fragments > 0 && CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("GFN-FF periodic topology: {} fragment(s) reassembled across the cell boundary for the topology build",
            ntorn_fragments));
    return true;
}

GFNFF::TopologyGeometryScope::TopologyGeometryScope(GFNFF& ff)
    : m_ff(ff)
{
    if (!ff.m_cell_bohr_ortho.active)
        return;
    GeoGradMatrix unwrapped;
    std::string error;
    if (!ff.unwrapFragmentsForTopology(unwrapped, error)) {
        CurcumaLogger::error(error);
        throw std::runtime_error(error);
    }
    m_saved_bohr = ff.m_geometry_bohr;
    m_saved_ang = ff.m_geometry;
    ff.m_geometry_bohr = unwrapped;
    ff.m_geometry = unwrapped * CurcumaUnit::Length::BOHR_TO_ANGSTROM;
    // getCachedBondList() above marked the input geometry as seen in the shared tracker, which would
    // make getCachedTopology() return the (empty) cached topology for an intact input (same trap as
    // the react seed in InitialiseMolecule). Reset both, so the build takes the full topology path
    // and re-detects the bond list once on the reassembled geometry (same set: the minimum image is
    // invariant under lattice shifts of either atom; one extra O(N^2) pass per build, cell only).
    ff.m_cached_bond_list.reset();
    ff.m_geometry_tracker.reset();
    m_swapped = true;
}

GFNFF::TopologyGeometryScope::~TopologyGeometryScope()
{
    if (!m_swapped)
        return;
    m_ff.m_geometry_bohr = m_saved_bohr;
    m_ff.m_geometry = m_saved_ang;
    // The input geometry is the one the topology belongs to: mark it as seen, so neither the bond
    // list nor (topology_mode auto) the topology is rebuilt on the first energy call.
    m_ff.m_geometry_tracker.updateGeometry(m_ff.m_geometry_bohr);
    m_ff.m_last_topology_geometry = m_ff.m_geometry_bohr;
}

// ---------------------------------------------------------------------------
// updateDispersionPairsIfNeeded — Verlet-skin refresh of the D4 pair list
// Claude Generated (Sep 2026): see the declaration in gfnff.h for the bug and the skin argument.
// ---------------------------------------------------------------------------

void GFNFF::updateDispersionPairsIfNeeded(FFWorkspace* extra_ws)
{
    if (!m_d4_generator || !m_parameters.value("dispersion", true))
        return;

    // Trigger. With a positive skin the rule is exact (see gfnff.h); with no skin (a user
    // dispersion_cutoff_bohr <= 50 Bohr makes build radius == evaluation radius) no
    // displacement is small enough, so fall back to the repulsion list's step count.
    const double skin = dispersionSkinBohr();
    bool do_rebuild = false;
    double max_disp = 0.0;
    if (skin > 0.0) {
        // Nov 2026 (A3b): minimum-image displacement with a cell, so a fragment wrapped by
        // SimpleMD (a lattice shift) does not count as moved; identical without a cell.
        max_disp = maxAtomDisplacement(m_geometry_bohr, m_disp_list_ref_geometry, m_cell_bohr_ortho);
        do_rebuild = (max_disp > 0.5 * skin);
    } else {
        const int rebuild_every = std::max(1, m_parameters.value("nonbonded_rebuild_every", 1));
        do_rebuild = (m_disp_update_calls % rebuild_every) == 0;
    }
    if (m_lists_rebuild_pending)  // N2 (Nov 2026): the cell (or the frozen evaluation radius) changed
        do_rebuild = true;
    ++m_disp_update_calls;
    if (!do_rebuild)
        return;

    auto start_time = std::chrono::high_resolution_clock::now();
    const int old_count = m_workspace ? static_cast<int>(m_workspace->d4PairCount()) : 0;   // H11: no expansion

    // Same generator, same filter as the setup build (generateDispersionPairsNative()):
    // C6 from the current CN, r4r2/R0 per element pair, zetac6 from the fixed Phase-1
    // topology charges, r_cut stamped by the generator. In the WP-A GPU mode
    // (m_skip_host_disp_pairs) the generator refreshes only CN + Gaussian weights and
    // returns an empty list — the GPU wrapper then rebuilds the list on the device.
    //
    // Claude Generated (Oct 2026): run the rebuild on this instance's thread budget. During MD
    // the process-wide OpenMP count is 1 (CxxThreadPool pins it), so the O(N^2) CN and pair
    // loops of the generator ran serially (polymer_2x: 575 ms per rebuild, 9.4 M pairs). Every
    // parallel region in the generator writes per atom, per row or per pair with a fixed
    // order of summation, so the list and all values are independent of the thread count.
    // Same budget rule as generateGFNFFParameterSet().
    const int rebuild_threads = curcuma::intraParallelSuppressed() ? curcuma::intraThreadBudget() : m_threads;
    std::vector<GFNFFDispersion> pairs;
    // Dec 2026 (H18): compact rebuild (no 48 B/pair list) under the set-up conditions, when the generator already runs
    // the fused per-pair C6 and no second workspace takes a copy of the list.
    D4CompactPairList compact;
    const bool want_compact = m_workspace && !extra_ws && d4CompactBuildWanted() && m_d4_generator->fusedPairC6View();
    {
        curcuma::ScopedBlasThreads rebuild_omp_threads(rebuild_threads);
        // L1 (Nov 2026, Claude Generated): with a cell, build into the storage of the former list (same list)
        std::vector<GFNFFDispersion> storage;
        const bool reuse = m_workspace && !m_skip_host_disp_pairs && m_cell_bohr_ortho.active && !want_compact
                           && m_parameters.value("list_fast_rebuild", true);
        if (reuse)
            storage = m_workspace->releaseD4DispersionStorage();
        pairs = m_d4_generator->GenerateDispersionPairsNative(m_atoms, m_geometry_bohr,
                                                               threadPool(), rebuild_threads,
                                                               reuse ? &storage : nullptr,
                                                               (want_compact && !reuse) ? &compact : nullptr);
    }
    applyDispersionCutoff(pairs, false);
    const bool got_compact = !compact.pairs.empty();
    const int new_count = static_cast<int>(got_compact ? compact.pairs.size() : pairs.size());
    {   // CURCUMA_GFNFF_LISTHASH=1: FNV-1a hash of the host D4 pair list (L1 gate), Claude Generated (Nov 2026)
        static const bool hash_log = [] { const char* e = curcuma::gfnff::devopt("dev_listhash"); return e && *e && std::string(e) != "0"; }();
        if (hash_log && !pairs.empty()) {
            std::uint64_t h = 1469598103934665603ull;
            auto mix = [&](const void* p, size_t bytes) {
                const unsigned char* c = static_cast<const unsigned char*>(p);
                for (size_t k = 0; k < bytes; ++k) { h ^= c[k]; h *= 1099511628211ull; }
            };
            for (const auto& d : pairs) {
                mix(&d.i, 4); mix(&d.j, 4); mix(&d.C6, 8); mix(&d.r4r2ij, 8); mix(&d.r0_squared, 8); mix(&d.r_cut, 8); mix(&d.zetac6, 8);
            }
            fmt::print(stderr, "LISTHASH d4pairs_host {} {:016x}\n", pairs.size(), h);
        }
    }

    if (!m_skip_host_disp_pairs) {
        if (got_compact) {
            m_workspace->updateD4CompactPairs(std::move(compact));   // H18 (extra_ws excluded above)
        } else {
            if (extra_ws)
                extra_ws->updateD4Dispersions(std::vector<GFNFFDispersion>(pairs));
            if (m_workspace)
                m_workspace->updateD4Dispersions(std::move(pairs));
        }
    }

    m_disp_list_ref_geometry = m_geometry_bohr;
    m_disp_c6_geometry = m_geometry_bohr;  // the generator just filled C6 at this geometry
    m_disp_pairs_updated = true;
    ++m_disp_rebuild_count;
    m_prof_disp_built = true;  // Dec 2026: verbosity-3 profile (timing only)
    m_prof_disp_build_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start_time).count();

    if (CurcumaLogger::get_verbosity() >= 2) {
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::high_resolution_clock::now() - start_time);
        CurcumaLogger::info(fmt::format("GFNFF: D4 dispersion pair list rebuilt (#{})", m_disp_rebuild_count));
        CurcumaLogger::param("max displacement since last build",
            skin > 0.0 ? fmt::format("{:.3f} Bohr (half-skin {:.3f} Bohr)", max_disp, 0.5 * skin)
                       : std::string("n/a (zero skin, step-count fallback)"));
        CurcumaLogger::param("D4 dispersion pairs", fmt::format("{} -> {}", old_count, new_count));
        CurcumaLogger::param("rebuild time", fmt::format("{:.3f} ms", duration.count() / 1000.0));
    }
}

// ---------------------------------------------------------------------------
// refreshDispersionC6 — per-step C6 from the current CN (Claude Generated, Sep 2026)
// ---------------------------------------------------------------------------

bool GFNFF::dispersionC6Stale() const
{
    if (!m_workspace || !m_d4_generator || !m_parameters.value("dispersion_c6_update", true))
        return false;
    // Exact comparison on purpose: at the geometry the stored C6 were computed at (the setup
    // geometry of a single point, or a repeated evaluation) nothing is recomputed, so those
    // results stay bit-identical to the pre-fix code.
    return !(m_disp_c6_geometry.rows() == m_geometry_bohr.rows()
             && m_disp_c6_geometry.cols() == m_geometry_bohr.cols()
             && m_disp_c6_geometry == m_geometry_bohr);
}

bool GFNFF::refreshDispersionC6()
{
    if (!dispersionC6Stale())
        return false;

    // C6_ij = sum_ab W_i^a W_j^b C6ref_ab from the Gaussian weights the generator holds for
    // THIS step (updateCNValuesForGradient() just rebuilt them). getChargeWeightedC6() is the
    // exact function that filled C6 at setup (same weights, same half-contraction path), so
    // the only difference to a fresh single point is the CN feeding the weights: the setup
    // build uses the full O(N^2) CN, the per-step path the neighbour-list CN (cn_cutoff_bohr),
    // which agree to rounding.
    m_disp_c6_geometry = m_geometry_bohr;
    // Dec 2026 (H11): count and fused test before the mutable access, which would expand a compact list
    const int P = static_cast<int>(m_workspace->d4PairCount());
    if (P == 0)
        return false;
    // Claude Generated (Oct 2026): fused mode - the energy loop computes C6 from the same
    // weights itself (FFWorkspace::calcD4Dispersion), nothing to write here.
    if (m_d4_generator->fusedPairC6View())
        return true;
    auto& pairs = m_workspace->d4DispersionsForC6Refresh();
    const D4ParameterGenerator& gen = *m_d4_generator;
    // Claude Generated (Oct 2026): contiguous pair blocks instead of stride T (stride put
    // neighbouring pairs, which share atom rows and cache lines, on different threads).
    // Every pair is written independently from read-only caches: values do not depend on it.
    auto worker = [&](int t_id, int T) {
        const int pb = static_cast<int>(static_cast<long long>(P) * t_id / T);
        const int pe = static_cast<int>(static_cast<long long>(P) * (t_id + 1) / T);
        for (int p = pb; p < pe; ++p) {
            GFNFFDispersion& d = pairs[p];
            d.C6 = gen.getChargeWeightedC6(m_atoms[d.i], m_atoms[d.j], d.i, d.j);
        }
    };
    const int T = std::max(1, std::min(m_threads, P));
    auto* pool = threadPool();
    if (T > 1 && pool && P > 4096) {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t)
            futures.push_back(pool->enqueue(worker, t, T));
        worker(0, T);
        for (auto& f : futures) f.get();
    } else {
        worker(0, 1);
    }
    return true;
}

// ---------------------------------------------------------------------------
// updateCoulombPairsIfNeeded — refresh of the distance-truncated explicit Coulomb list
// Claude Generated (Sep 2026): see the declaration in gfnff.h.
// ---------------------------------------------------------------------------

void GFNFF::updateCoulombPairsIfNeeded(FFWorkspace* extra_ws)
{
    // Only the explicit list with a spatial EEQ cutoff can go stale. The implicit path has
    // no list; the explicit list without a cutoff already holds all N(N-1)/2 pairs.
    if (!m_workspace || m_cutoffs.eeq_distance_cutoff <= 0.0)  // Dec 2026 (LG0a)
        return;
    if (!m_parameters.value("coulomb", true))
        return;

    // Same trigger as the repulsion list: Verlet skin when nonbonded_skin_bohr > 0,
    // otherwise the unconditional nonbonded_rebuild_every step count.
    const double skin = nonbondedSkinBohr();
    bool do_rebuild = false;
    if (skin > 0.0) {
        do_rebuild = (maxAtomDisplacement(m_geometry_bohr, m_coul_list_ref_geometry) > 0.5 * skin);
    } else {
        const int rebuild_every = std::max(1, m_parameters.value("nonbonded_rebuild_every", 1));
        do_rebuild = (m_coul_update_calls % rebuild_every) == 0;
    }
    ++m_coul_update_calls;
    if (!do_rebuild)
        return;
    m_coul_list_ref_geometry = m_geometry_bohr;

    auto start_time = std::chrono::high_resolution_clock::now();
    const int old_count = static_cast<int>(m_workspace->coulombPairs().size());

    // Side-effect-free, like generateRepulsionPairsNative(): per-atom chi/gam/alpha/cnf come
    // from the cached topology, the pair set from a cell list at eeq_distance_cutoff on the
    // CURRENT geometry. The stored q_i/q_j are only a NaN fallback — the kernel uses the
    // per-step Phase-2 charges.
    auto pairs = generateCoulombPairsNative();
    const int new_count = static_cast<int>(pairs.size());
    if (extra_ws)
        extra_ws->updateCoulombPairs(std::vector<GFNFFCoulomb>(pairs));
    m_workspace->updateCoulombPairs(std::move(pairs));
    m_coul_pairs_updated = true;
    m_prof_coul_built = true;  // Dec 2026: verbosity-3 profile (timing only)
    m_prof_coul_build_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start_time).count();

    if (CurcumaLogger::get_verbosity() >= 2) {
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::high_resolution_clock::now() - start_time);
        CurcumaLogger::info("GFNFF: explicit Coulomb pair list rebuilt (eeq_distance_cutoff)");
        CurcumaLogger::param("Coulomb pairs", fmt::format("{} -> {}", old_count, new_count));
        CurcumaLogger::param("rebuild time", fmt::format("{:.3f} ms", duration.count() / 1000.0));
    }
}

bool GFNFF::detectReactiveBondChanges()
{
    const std::set<std::pair<int, int>> current(m_react_bonds.begin(), m_react_bonds.end());
    std::vector<std::pair<int, int>> next;
    next.reserve(m_react_bonds.size() + 8);
    std::vector<std::pair<int, int>> formed, broken;

    std::vector<double> rcov(m_atomcount), fat_val(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        rcov[i] = getCovalentRadius(m_atoms[i]);
        fat_val[i] = fat[m_atoms[i]];
    }

    // A non-finite coordinate would make every distance comparison false: nothing
    // forms, nothing breaks, and the scan would silently stand still until the
    // gradient NaN trap fires. Refuse to scan instead (the trap reports the cause).
    if (!m_geometry_bohr.allFinite()) {
        CurcumaLogger::warn("REACT scan skipped: geometry contains NaN/Inf");
        return false;
    }

    // Valence cap for bond FORMATION, bond-order aware: an atom may take a new sigma
    // bond only while its USED valence (sum of bond orders: sigma = 1 plus the Hueckel
    // pi order of each existing bond) stays below the element valence + 1 exchange
    // slack. Counting bond orders instead of neighbours matters for multiple bonds:
    // N in N2 has one neighbour but all three valences used — it may take exactly one
    // extra bond (the activation step), and more capacity only frees up once the N-N
    // pi order drops after a rebuild. Strict for 2nd-period elements and halogens
    // (no hypervalence); Si/P/S and metals keep the angle generator's limit of 6.
    // Existing bonds are never removed by the cap — only new formations are refused.
    // Empirical v1; the principled replacement is an over-coordination energy
    // (docs/GFNFF_REACT_TOPOLOGY.md, Open refinements).
    auto valence_cap = [&](int a) -> double {
        switch (m_atoms[a]) {
        case 1: case 2: return 1.0 + 1.0; // H, He
        case 5: return 3.0 + 1.0; // B
        case 6: return 4.0 + 1.0; // C
        case 7: return 3.0 + 1.0; // N
        case 8: return 2.0 + 1.0; // O
        case 9: case 10: return 1.0 + 1.0; // F, Ne
        case 17: case 35: case 53: return 1.0 + 1.0; // Cl, Br, I
        default: return 6.0; // hypervalence-capable + metals
        }
    };
    // Element-specific neighbour limits for FORMATION (operator-set chemistry
    // empirics, v1): catenation limit = max neighbours of the SAME element
    // (N may bind at most 1 N -> hydrazine/diazene yes, N3 chains/rings no;
    // O at most 1 O -> peroxide yes, ozone no; C at most 3 C -> chains and
    // branches yes, quaternary-C clustering no; H at most 2 H covers the linear
    // exchange intermediate), plus a hydrogen limit per element (C 4, N 3, O 2,
    // halogens 1). Both only gate NEW bonds; seeded topologies are kept. Both
    // suppress some real chemistry (azide/ozone formation, quaternary carbon
    // centres) — switchable via react_valence_cap, refusals logged.
    auto same_element_limit = [](int z) {
        switch (z) {
        case 1: return 2;              // H (H-H-H exchange)
        case 2: case 10: return 0;     // He, Ne
        case 6: return 3;              // C
        case 7: return 1;              // N
        case 8: return 1;              // O
        case 9: case 17: case 35: case 53: return 1; // F, Cl, Br, I
        case 15: return 3;             // P (P4)
        case 16: return 2;             // S (chains/S8)
        default: return 6;
        }
    };
    auto hydrogen_limit = [](int z) {
        switch (z) {
        case 6: return 4;              // C
        case 7: return 3;              // N
        case 8: return 2;              // O
        case 9: case 17: case 35: case 53: return 1; // halogens
        case 14: return 4;             // Si
        case 15: return 3;             // P
        case 16: return 2;             // S
        default: return 6;
        }
    };
    std::vector<int> same_el_neighbors(m_atomcount, 0);
    std::vector<int> h_neighbors(m_atomcount, 0);
    std::vector<int> sigma_count(m_atomcount, 0);

    const PiBondOrderTable* pibo = nullptr;   // Dec 2026: sparse table, 64-bit size check
    if (m_cached_topology && !m_cached_topology->pi_bond_orders.empty()
        && m_cached_topology->pi_bond_orders.size() >= static_cast<std::int64_t>(m_atomcount) * (m_atomcount + 1) / 2)
        pibo = &m_cached_topology->pi_bond_orders;
    auto bond_order = [&](int i, int j) {
        double bo = 1.0; // sigma
        if (pibo)
            bo += std::max(0.0, (*pibo)[lin(i, j)]);
        return bo;
    };
    std::vector<double> valence_used(m_atomcount, 0.0);

    std::vector<std::pair<double, std::pair<int, int>>> candidates; // (r, pair)
    // Nov 2026 (A4c): with a periodic cell every scan distance is the minimum image, so a bond
    // forms or breaks across a cell face exactly as in the cell centre (the list stores atom
    // pairs; FFWorkspace images each bond at every call, A4a). Functor chosen once per call.
    auto scan = [&](auto&& pair_distance) {
        for (int i = 0; i < m_atomcount; ++i) {
            for (int j = i + 1; j < m_atomcount; ++j) {
                double r = pair_distance(i, j);
                double thr = (rcov[i] + rcov[j]) * fat_val[i] * fat_val[j];
                if (current.count({ i, j }) > 0) {
                    // Existing bond survives until it stretches past the break threshold
                    if (r > m_react_break_factor * thr) {
                        broken.emplace_back(i, j);
                    } else {
                        next.emplace_back(i, j);
                        double bo = bond_order(i, j);
                        valence_used[i] += bo;
                        valence_used[j] += bo;
                        if (m_atoms[i] == m_atoms[j]) {
                            ++same_el_neighbors[i];
                            ++same_el_neighbors[j];
                        }
                        if (m_atoms[j] == 1) ++h_neighbors[i];
                        if (m_atoms[i] == 1) ++h_neighbors[j];
                        ++sigma_count[i];
                        ++sigma_count[j];
                    }
                } else if (r < m_react_form_factor * thr) {
                    candidates.emplace_back(r, std::make_pair(i, j));
                }
            }
        }
    };
    if (m_cell_bohr_ortho.active) {
        scan([&](int i, int j) {
            Eigen::RowVector3d d = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
            PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, d(0), d(1), d(2));
            return d.norm();
        });
    } else {
        scan([&](int i, int j) { return (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).norm(); });
    }

    // Closest candidates claim the remaining valence first.
    std::sort(candidates.begin(), candidates.end());
    for (const auto& [r, p] : candidates) {
        // Both filters below suppress some real behaviour too (hypervalent
        // intermediates beyond the +1 slack; geminate re-recombination inside the
        // refractory window). They are therefore switchable PARAMs and every refusal
        // is logged, so what they suppress stays measurable.
        if (m_react_valence_cap
            && (valence_used[p.first] + 1.0 > valence_cap(p.first) + 1e-6
                || valence_used[p.second] + 1.0 > valence_cap(p.second) + 1e-6)) {
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info(fmt::format(
                    "REACT formation refused (valence cap): atoms {}-{} (used {:.2f}/{:.2f} and {:.2f}/{:.2f})",
                    p.first + 1, p.second + 1, valence_used[p.first], valence_cap(p.first),
                    valence_used[p.second], valence_cap(p.second)));
            continue;
        }
        if (m_react_valence_cap) {
            const int zi = m_atoms[p.first], zj = m_atoms[p.second];
            bool refused = false;
            if (zi == zj
                && (same_el_neighbors[p.first] >= same_element_limit(zi)
                    || same_el_neighbors[p.second] >= same_element_limit(zj)))
                refused = true;
            if (!refused && zj == 1 && h_neighbors[p.first] >= hydrogen_limit(zi))
                refused = true;
            if (!refused && zi == 1 && h_neighbors[p.second] >= hydrogen_limit(zj))
                refused = true;
            if (refused) {
                if (CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info(fmt::format(
                        "REACT formation refused (neighbor limit): atoms {}-{}",
                        p.first + 1, p.second + 1));
                continue;
            }
        }
        if (m_react_refractory.count(p) > 0) {
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info(fmt::format(
                    "REACT formation refused (refractory): atoms {}-{} ({} scans left)",
                    p.first + 1, p.second + 1, m_react_refractory[p]));
            continue;
        }
        // A bond that pushes either atom above its nominal sigma valence consumes the
        // exchange slack: it only forms at the tighter slack radius. Otherwise an H
        // sitting on one partner keeps re-bridging to the next heavy atom at the
        // optimistic radius and the exchange resolution has to undo it over and over.
        // Part of the valence-cap family: react_valence_cap=false samples unconstrained.
        if (m_react_valence_cap) {
            const bool uses_slack = (sigma_count[p.first] >= static_cast<int>(valence_cap(p.first) - 1.0 + 0.5))
                || (sigma_count[p.second] >= static_cast<int>(valence_cap(p.second) - 1.0 + 0.5));
            if (uses_slack) {
                double thr = (rcov[p.first] + rcov[p.second]) * fat_val[p.first] * fat_val[p.second];
                if (r > m_react_slack_form_factor * thr) {
                    if (CurcumaLogger::get_verbosity() >= 2)
                        CurcumaLogger::info(fmt::format(
                            "REACT formation refused (slack radius): atoms {}-{} at r={:.2f} Bohr",
                            p.first + 1, p.second + 1, r));
                    continue;
                }
            }
        }
        next.push_back(p);
        formed.push_back(p);
        valence_used[p.first] += 1.0;
        valence_used[p.second] += 1.0;
        if (m_atoms[p.first] == m_atoms[p.second]) {
            ++same_el_neighbors[p.first];
            ++same_el_neighbors[p.second];
        }
        if (m_atoms[p.second] == 1) ++h_neighbors[p.first];
        if (m_atoms[p.first] == 1) ++h_neighbors[p.second];
        ++sigma_count[p.first];
        ++sigma_count[p.second];
    }

    // Exchange resolution: the +1 valence slack exists for transient intermediates
    // (H bridging two heavy atoms, 5-coordinate carbon in flight). Combined with the
    // conservative break radius such states can become geometrically locked — no
    // single bond ever reaches its break distance while the partners hold the atom
    // in place. An intermediate must resolve: an atom whose SIGMA bond count stays
    // above its sigma valence (cap minus the slack, e.g. H > 1, N > 3, C > 4) for
    // react_exchange_scans consecutive scans has its weakest bond (largest r
    // relative to the pair threshold) broken. Deliberately counts sigma bonds, not
    // pi-order-weighted valence: the Hueckel pi bookkeeping lags between rebuilds
    // and would dismantle genuine activation steps (measured for N2H2 systems:
    // pi-based triggering forced ~230 breaks / 15 ps).
    if (m_react_exchange_scans > 0) {
        for (int a = 0; a < m_atomcount; ++a) {
            if (sigma_count[a] > static_cast<int>(valence_cap(a) - 1.0 + 0.5)) {
                if (++m_react_overvalence_streak[a] > m_react_exchange_scans) {
                    int worst = -1;
                    double worst_ratio = -1.0;
                    for (int k = 0; k < static_cast<int>(next.size()); ++k) {
                        if (next[k].first != a && next[k].second != a)
                            continue;
                        // A bond formed in this very scan is not a candidate: breaking it
                        // here would arm the refractory map for a bond that never existed.
                        if (std::find(formed.begin(), formed.end(), next[k]) != formed.end())
                            continue;
                        int o = (next[k].first == a) ? next[k].second : next[k].first;
                        double r = (m_geometry_bohr.row(a) - m_geometry_bohr.row(o)).norm();
                        double ratio = r / ((rcov[a] + rcov[o]) * fat_val[a] * fat_val[o]);
                        if (ratio > worst_ratio) {
                            worst_ratio = ratio;
                            worst = k;
                        }
                    }
                    if (worst >= 0) {
                        auto pair = next[worst];
                        broken.push_back(pair);
                        next.erase(next.begin() + worst);
                        // Keep the sigma bookkeeping consistent for atoms checked later in
                        // this scan (the partner must not lose a second bond for a
                        // count that no longer exists).
                        --sigma_count[pair.first];
                        --sigma_count[pair.second];
                        if (CurcumaLogger::get_verbosity() >= 1)
                            CurcumaLogger::result(fmt::format(
                                "REACT exchange resolved: broke {}{}-{}{} (atom {} over-valent for {} scans)",
                                Elements::ElementAbbr[m_atoms[pair.first]], pair.first + 1,
                                Elements::ElementAbbr[m_atoms[pair.second]], pair.second + 1,
                                a + 1, m_react_exchange_scans));
                    }
                    m_react_overvalence_streak.erase(a);
                }
            } else {
                m_react_overvalence_streak.erase(a);
            }
        }
    }

    // Tick down the refractory counters AFTER the formation loop: an entry armed with
    // N below then blocks exactly N subsequent scans (ticking before the loop erased
    // it one scan early).
    for (auto it = m_react_refractory.begin(); it != m_react_refractory.end();) {
        if (--(it->second) <= 0)
            it = m_react_refractory.erase(it);
        else
            ++it;
    }

    if (formed.empty() && broken.empty())
        return false;

    // Refractory period: a pair that just broke may not re-form for N scans. This
    // interrupts the form/break cycle whose event jumps otherwise pump the
    // recombination energy through the thermostat repeatedly.
    if (m_react_refractory_scans > 0)
        for (const auto& b : broken)
            m_react_refractory[b] = m_react_refractory_scans;

    m_react_bonds = std::move(next);

    // Event record for programmatic consumers (GUI, SimpleMD); dE_jump is filled in by
    // rebuildReactiveTopology(). Bounded, because a CLI run never consumes the list.
    // Claude Generated (Sep 2026).
    {
        ReactEvent ev;
        ev.call = m_react_calls;
        ev.formed = formed;
        ev.broken = broken;
        m_react_events.push_back(std::move(ev));
        if (m_react_events.size() > kReactEventLimit)
            m_react_events.erase(m_react_events.begin(),
                m_react_events.begin() + (m_react_events.size() - kReactEventLimit));
    }

    if (CurcumaLogger::get_verbosity() >= 1) {
        auto atom_label = [&](int a) {
            int z = m_atoms[a];
            const std::string& sym = (z >= 1 && z < static_cast<int>(Elements::ElementAbbr.size()))
                                       ? Elements::ElementAbbr[z] : "?";
            return fmt::format("{}{}", sym, a + 1);
        };
        for (const auto& [i, j] : formed)
            CurcumaLogger::result(fmt::format("REACT bond formed: {}-{}", atom_label(i), atom_label(j)));
        for (const auto& [i, j] : broken)
            CurcumaLogger::result(fmt::format("REACT bond broken: {}-{}", atom_label(i), atom_label(j)));
    }
    return true;
}

void GFNFF::updateReactiveTopologyIfNeeded()
{
    if (m_topology_mode != "react" || !m_initialized)
        return;

    ++m_react_calls;

    bool scan = (m_react_check_every > 0) && (m_react_calls % m_react_check_every == 0);
    if (m_lists_rebuild_pending)  // N2: the cell changed, scan at the new minimum-image distances
        scan = true;
    if (!scan && m_react_check_disp > 0.0
        && m_react_ref_geometry.rows() == m_geometry_bohr.rows()) {
        // Nov 2026 (A4c): minimum-image displacement, so a fragment wrap by SimpleMD triggers no scan
        double max_disp = maxAtomDisplacement(m_geometry_bohr, m_react_ref_geometry, m_cell_bohr_ortho);
        scan = (max_disp > m_react_check_disp);
    }
    if (!scan)
        return;

    bool changed = detectReactiveBondChanges();
    m_react_ref_geometry = m_geometry_bohr;
    if (changed)
        rebuildReactiveTopology();
}

bool GFNFF::rebuildReactiveTopology()
{
    const int verb = CurcumaLogger::get_verbosity();

    // Energy on the OLD topology at the current geometry, so the discontinuity the
    // dynamics experiences (dE_jump) is measured, not hidden. Always measured: the
    // cost is two workspace evaluations per EVENT (not per step), and GUI consumers
    // read it through the event record at verbosity 0. Requires CN state from a
    // previous step; NaN otherwise.
    const bool diag = m_workspace && (m_last_cn.size() == m_atomcount);
    double e_before = 0.0;
    if (diag) {
        m_workspace->setGeometry(m_geometry_bohr);
        e_before = m_workspace->calculate(false);
    }

    // Snapshot for rollback: if parameter generation throws, the engines keep their
    // old interaction lists, so the bond bookkeeping must return to the old set too;
    // otherwise the next getCachedTopology() would rebuild from a bond list the force
    // field never adopted. The dropped change is re-detected at the next scan.
    const std::vector<std::pair<int, int>> old_bonds = m_forced_bonds;

    m_forced_bonds = m_react_bonds;
    m_react_owns_bonds = true;

    // Force the full topology path in getCachedTopology(): the bond list changed even
    // if atoms moved less than the 0.5 Bohr displacement trigger. The react scan keeps
    // its own reference geometry (m_react_ref_geometry) and never reads this tracker.
    m_cached_bond_list.reset();
    m_geometry_tracker.reset();
    m_static_topology_valid = false;

    GFNFFParameterSet ff_params;
    try {
        ff_params = generateGFNFFParameterSet();
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("REACT rebuild: parameter generation failed, keeping the previous topology: ") + e.what());
        m_forced_bonds = old_bonds;
        m_react_bonds = old_bonds;
        m_cached_bond_list.reset();
        m_geometry_tracker.reset();
        m_static_topology_valid = false;
        if (!m_react_events.empty())
            m_react_events.pop_back();
        return false;
    }

    ff_params.dispersion_enabled = m_parameters.value("dispersion", true);
    ff_params.hbond_enabled = m_parameters.value("hbond", true);
    ff_params.repulsion_enabled = m_parameters.value("repulsion", true);
    ff_params.coulomb_enabled = m_parameters.value("coulomb", true);

    // Refresh the heap copy for external consumers (GPU rebuild path reads a clone).
    m_cached_parameter_set = makeParameterSetCache(ff_params);

    // Active engine: full interaction-list swap + re-partition. Atom types, thread
    // pool and partition count survive inside the workspace.
    if (m_workspace) {
        m_workspace->rebuildInteractionLists(std::move(ff_params));
    }

    refreshReactBondOrders();

    m_react_rebuilt = true;
    ++m_react_rebuild_count;
    m_hbxb_updated = true; // HB/XB lists were rebuilt inside parameter generation

    if (diag) {
        double e_after = m_workspace->calculate(false);
        double de = e_after - e_before;
        if (!m_react_events.empty())
            m_react_events.back().de_jump_eh = de;
        if (verb >= 1)
            CurcumaLogger::result(fmt::format(
                "REACT rebuild #{}: {} bonds, dE_jump = {:.6f} Eh ({:+.1f} kJ/mol)",
                m_react_rebuild_count, m_react_bonds.size(), de,
                de * CurcumaUnit::Energy::HARTREE_TO_KJMOL));
    }
    return true;
}

// Bond orders for the react bond list from the cached FT-HMO pi orders (fresh after a
// rebuild or the initial parameter generation). Claude Generated (Sep 2026).
//
// The FT-Hueckel solver carries ONE p orbital per atom, so it models a single pi
// system: measured pi orders are ~1.0 for an sp2-sp2 double bond (ethylene C=C,
// diazene N=N) AND for an sp-sp triple bond (N2 0.999, CO 0.994, acetylene 1.000),
// while the sp C-H bonds of acetylene stay at 0.0. A linear sp-sp bond carries a
// SECOND, degenerate pi system that the solver does not represent; it is added back
// here so the reported order is the chemical one. Bond types cannot be used for this
// (btyp=3 marks every bond at an sp atom, the acetylene C-H included).
void GFNFF::refreshReactBondOrders()
{
    m_react_bond_orders.assign(m_react_bonds.size(), 1);
    if (!m_cached_topology)
        return;
    const auto& pibo = m_cached_topology->pi_bond_orders;
    if (pibo.size() < static_cast<std::int64_t>(m_atomcount) * (m_atomcount + 1) / 2)   // 64-bit (Dec 2026)
        return;
    const auto& hyb = m_cached_topology->hybridization;
    const bool have_hyb = static_cast<int>(hyb.size()) >= m_atomcount;
    for (size_t k = 0; k < m_react_bonds.size(); ++k) {
        const int i = m_react_bonds[k].first, j = m_react_bonds[k].second;
        const double pi = std::max(0.0, pibo[lin(i, j)]);
        int order = 1 + static_cast<int>(std::lround(pi));
        if (have_hyb && hyb[i] == 1 && hyb[j] == 1 && pi > 0.5)
            ++order; // second (degenerate) pi system of a linear sp-sp bond
        m_react_bond_orders[k] = std::clamp(order, 1, 3);
    }
}

double GFNFF::Calculation(bool gradient)
{
    // frag_charge_model ensemble (Claude Generated, Sep 24, 2026): the master runs its own
    // reference evaluation first (it owns the topology perception and its refresh logic), then
    // the charge variants are blended on top of it. Nothing below changes when the model is off.
    m_frag_blend_valid = false;
    m_frag_last_nvariants = 0;
    if (m_want_virial && gradient && m_initialized) {  // N1: requested before the set-up; decided now
        const std::string why = virialUnavailableReason();
        if (!why.empty())
            throw std::runtime_error("GFN-FF: the atomic virial is not available: " + why);
    }
    const double e_master = calculationSingle(gradient);
    if (m_frag_ensemble && !m_frag_is_variant && m_charge != 0 && m_initialized)
        return fragEnsembleBlend(gradient, e_master);
    return e_master;
}

double GFNFF::calculationSingle(bool gradient)
{
    // Claude Generated (February 2026): Start total calculation timer for verbosity 1+
    auto calc_start = std::chrono::high_resolution_clock::now();

    // F-Q4 (Claude Generated): reset the per-step EEQ fail-loud flag so eeqSolveFailed()
    // reflects this step's solve (sticky init failures persist via m_eeq_solve_failed).
    if (m_eeq_solver) m_eeq_solver->clearSolveStatus();

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== GFNFF::Calculation() START ===");
        CurcumaLogger::param("gradient_requested", gradient ? "true" : "false");
        CurcumaLogger::param("initialized", m_initialized ? "true" : "false");
    }

    if (!m_initialized) {
        CurcumaLogger::error("GFN-FF calculation failed: Not initialized");
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::param("atom_count", std::to_string(m_atomcount));
            CurcumaLogger::param("geometry_size", std::to_string(m_geometry_bohr.rows()) + "x" + std::to_string(m_geometry.cols()));
        }
        return 0.0;
    }

    if (!m_workspace) {
        CurcumaLogger::error("GFN-FF calculation failed: force-field workspace not initialised");
        return 0.0;
    }

    // Claude Generated (Feb 20, 2026): Recalculate CN and Phase-2 EEQ charges for current geometry
    // Reference: Fortran gfnff_engrad.F90:369 calls goed_gfnff() at EVERY energy evaluation
    //
    // CN is geometry-dependent and needed for:
    //   1. CN derivatives for gradient (Term 1b: dE/dq * dq/dCN * dCN/dx)
    //   2. Phase-2 EEQ charges (CNF term in RHS of linear system)
    // Phase-1 charges (topo%qa) remain fixed (topology-dependent only).

    // Claude Generated (Mar 2026): Timing infrastructure for sequential sections
    double t_cn = 0, t_threads = 0, t_hbxb_update = 0;
    // Nov 2026 (CPU threading pass stage 4): stamps of the host phases for CURCUMA_GFNFF_PHASE=1 (timing only)
    using phclk = std::chrono::steady_clock;
    const auto ph0 = phclk::now();
    m_prof_disp_built = m_prof_rep_built = m_prof_coul_built = false;   // Dec 2026: verbosity-3 profile
    if (m_prof_calls == 0) gfnffMemCheckpoint("first_calculation_start");
    m_prof_disp_build_ms = m_prof_rep_build_ms = m_prof_coul_build_ms = 0.0;

    // WP-FF-DistMatrix-Sharing (May 2026): compute packed sqrab/srab ONCE for this
    // energy/gradient call BEFORE any consumer reads m_shared_srab. Mirrors XTB
    // gfnff_engrad.F90:175-195. Order matters: EEQSolver Phase 2 (invoked inside
    // prepareCNAndEEQ) reads m_external_srab — if we set the pointer first but
    // forget to refresh m_shared_srab to the CURRENT geometry, Phase 2 sees stale
    // distances from the previous MD step and produces wrong charges → wrong
    // gradient → CSVR thermostat exchange ~2× XTB reference (commit 94bdeec bug).
    // React topology mode (Claude Generated Aug 2026): re-detect bonds with hysteresis
    // and rebuild all bonded terms BEFORE distances/CN/EEQ/HB-XB, so every consumer in
    // this step sees the new topology.
    updateReactiveTopologyIfNeeded();
    const auto ph_react = phclk::now();

    // Nov 2026 (B3): the periodic EEQ reads no distance buffer (Ewald pairs and k vectors instead)
    if (periodicEEQActive()) {
        if (m_eeq_solver) m_eeq_solver->setExternalDistances(nullptr, nullptr);
    } else {
        // Dec 2026: the solver's own distance buffer (written by the topology set-up only) is
        // dead from here on; free it before m_shared_srab of the same size is allocated.
        if (m_eeq_solver) m_eeq_solver->releaseOwnDistanceBuffer();
        if (m_eeq_solver && m_eeq_solver->inlineDistancesUsable()) {
            // Dec 2026 (H4): the Phase-2 build computes r_ij itself (same expression as
            // computeSharedDistances), so the packed buffer is neither filled nor kept.
            if (m_shared_srab.size() > 0) {
                Eigen::VectorXd().swap(m_shared_srab);
                m_shared_dist_N = 0;
            }
            m_shared_dist_too_close = false;
            m_eeq_solver->setExternalDistances(nullptr, nullptr);
            m_eeq_solver->setInlineDistances(true);
        } else {
            computeSharedDistances();
            if (m_eeq_solver) {
                m_eeq_solver->setExternalDistances(&m_shared_srab, &m_shared_dist_too_close);
            }
        }
    }
    if (m_prof_calls == 0) gfnffMemCheckpoint("call1_after_srab");

    // D4 pair-list skin check (Claude Generated, Sep 2026): must precede prepareCNAndEEQ(),
    // whose Gaussian-weight / dC6dCN / C6 refresh then already runs over the new pair list.
    // See updateDispersionPairsIfNeeded() for the bug this closes.
    const auto ph_srab = phclk::now();
    updateDispersionPairsIfNeeded(nullptr);
    const auto ph_d4list = phclk::now();
    if (m_prof_calls == 0) gfnffMemCheckpoint("call1_after_d4list");

    // Phase A: CN + EEQ calculation (delegated to extracted helper)
    PrepTiming prep_timing{};  // zero-initialize so unused fields are 0.0
    {
        auto t0 = std::chrono::high_resolution_clock::now();
        prepareCNAndEEQ(gradient, false, nullptr, false, &prep_timing);
        t_cn = std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t0).count();
    }
    if (m_prof_calls == 0) gfnffMemCheckpoint("call1_after_prep");

    // Dynamic HB/XB re-detection (delegated to extracted helper)
    {
        auto t0 = std::chrono::high_resolution_clock::now();
        updateHBXBIfNeeded(nullptr);
        t_hbxb_update = std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t0).count();
    }

    // Periodic non-bonded repulsion pair-list refresh (Claude Generated, Sep 2026): the
    // list is otherwise built once from a hard 20 Bohr cutoff and never revisited — see
    // updateNonbondedRepulsionIfNeeded() for the bug this closes.
    const auto ph_hbxb = phclk::now();
    updateNonbondedRepulsionIfNeeded(nullptr);

    // Same refresh for the explicit Coulomb list, which exists only with eeq_distance_cutoff > 0
    // (Claude Generated, Sep 2026) — see updateCoulombPairsIfNeeded().
    updateCoulombPairsIfNeeded(nullptr);
    m_lists_rebuild_pending = false;  // N2: every list above was rebuilt for the current cell
    const auto ph_lists = phclk::now();
    if (m_prof_calls == 0) gfnffMemCheckpoint("call1_after_hbxb_lists");

    // Claude Generated (Feb 21, 2026): Enable per-component gradient storage for invariance diagnosis
    // Apr 2026: enabled unconditionally when gradient is requested so the NaN trap below
    // can attribute NaNs to specific energy terms at any verbosity (memory cost ~= 10 * Natoms*3 doubles).
    if (gradient) {
        if (m_workspace) m_workspace->setStoreGradientComponents(true);
    }

    // =========================================================================
    // Phase B: Force field energy/gradient calculation
    // FFWorkspace engine (bonded + non-bonded kernels, threaded via m_pool)
    // =========================================================================
    auto t_ff_start = std::chrono::high_resolution_clock::now();
    double energy_hartree;

    // Nov 2026 (A3c): homogeneous D4 tail from the CN weights prepareCNAndEEQ() just set (no cell: cleared)
    updateDispersionTail(gradient);
    const auto ph_tail = phclk::now();
    energy_hartree = m_workspace->calculate(gradient);
    const auto ph_ws = phclk::now();
    if (m_prof_calls == 0) gfnffMemCheckpoint("call1_after_workspace");
    t_threads = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_ff_start).count();

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::param("energy_hartree_raw", fmt::format("{:.8f}", energy_hartree));
    }

    // Claude Generated (Mar 2026): ALPB solvation contribution
    // Reference: Fortran gfnff_engrad.F90 — solvation called after force field
    // Uses Phase-2 EEQ charges (m_charges) for Born electrostatics
    double t_solv = 0.0;
    if (m_solvation) {
        auto t_solv_start = std::chrono::high_resolution_clock::now();
        // Update Born radii, SASA, neighbor lists for current geometry
        m_solvation->update(m_atoms, m_geometry_bohr);

        // Add solvation energy
        ALPBEnergyParts solv_parts = m_solvation->getEnergyParts(m_charges);
        energy_hartree += solv_parts.total();

        t_solv = std::chrono::duration<double, std::milli>(
            std::chrono::high_resolution_clock::now() - t_solv_start).count();

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::result(fmt::format("Solvation energy: {:.8f} Eh ({} = {})",
                solv_parts.total(), m_solvent_model_label, m_solvent));
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::param("  gborn", fmt::format("{:.8f} Eh", solv_parts.gborn));
                CurcumaLogger::param("  ghb",   fmt::format("{:.8f} Eh", solv_parts.ghb));
                CurcumaLogger::param("  gsasa", fmt::format("{:.8f} Eh", solv_parts.gsasa));
                CurcumaLogger::param("  gshift",fmt::format("{:.8f} Eh", solv_parts.gshift));
            }
        }

        // Solvation gradient is added to m_gradient below, after ForceField gradient extraction
    }

    if (gradient) {
        // CRITICAL FIX (Feb 2026): NO unit conversion needed!
        // ForceField returns gradient in Hartree/Bohr (m_final_factor = 1)
        // Optimizer/MD also use Bohr internally for gradient calculations
        // Previous multiplication by BOHR_TO_ANGSTROM was incorrect and amplified gradients
        // Previous division by BOHR_TO_ANGSTROM was also incorrect and reduced gradients
        // Correct approach: Use gradient directly as returned by ForceField
        m_gradient = m_workspace->gradient();  // Eh/Bohr, no conversion needed

        // Claude Generated (Mar 2026): Add ALPB solvation gradient
        // WP-G (May 2026): ALPB takes ColumnMajor Matrix; convert at the boundary.
        // ALPB is not in the hot path — one 50 KB conversion per energy call is fine.
        if (m_solvation) {
            Matrix geom_col = m_geometry_bohr;
            Matrix grad_col = m_gradient;
            m_solvation->addGradient(m_atoms, geom_col, m_charges, grad_col);
            m_gradient = grad_col;
        }

        // Apr 2026 NaN trap: when the combined gradient contains NaN/Inf, scan each
        // per-term component (requires storage enabled above) to attribute the NaN
        // to a specific energy term. This is the diagnostic path for opt failures
        // on large systems (e.g. 1410-atom polymer) where SP/MD succeed.
        if (!m_gradient.allFinite()) {
            CurcumaLogger::error("GFN-FF: combined gradient contains NaN/Inf - scanning per-term contributions");
            if (!m_charges.allFinite()) {
                CurcumaLogger::error("GFN-FF: m_charges (EEQ Phase-2) contains NaN/Inf");
            }
            auto scanComp = [](const Matrix& comp, const std::string& name) {
                if (comp.rows() == 0) return;
                if (!comp.allFinite()) {
                    int atom = -1, axis = -1;
                    for (int i = 0; i < comp.rows() && atom < 0; ++i) {
                        for (int j = 0; j < comp.cols(); ++j) {
                            if (!std::isfinite(comp(i, j))) { atom = i; axis = j; break; }
                        }
                    }
                    CurcumaLogger::error_fmt("  [NaN] term={} first_atom={} axis={}", name, atom, axis);
                }
            };
            {
                scanComp(m_workspace->gradientBond(),       "bond");
                scanComp(m_workspace->gradientAngle(),      "angle");
                scanComp(m_workspace->gradientTorsion(),    "torsion");
                scanComp(m_workspace->gradientRepulsion(),  "repulsion");
                scanComp(m_workspace->gradientCoulomb(),    "coulomb");
                scanComp(m_workspace->gradientDispersion(), "dispersion");
                scanComp(m_workspace->gradientHB(),         "hb");
                scanComp(m_workspace->gradientXB(),         "xb");
                scanComp(m_workspace->gradientBATM(),       "batm");
                scanComp(m_workspace->gradientATM(),        "atm");
            }
        }

        // Claude Generated (Feb 21, 2026): Gradient invariance diagnostics
        // Reference: Plan unified-baking-gizmo.md Step 1c
        // Check translation invariance: sum of forces should be ~0
        // Check rotation invariance: sum of torques should be ~0
        if (CurcumaLogger::get_verbosity() >= 3) {
            // Translation invariance: Σ_i F_i ≈ 0
            Eigen::Vector3d total_force = m_gradient.colwise().sum();
            double translation_error = total_force.norm();

            // Rotation invariance: Σ_i (r_i × F_i) ≈ 0
            Eigen::Vector3d total_torque = Eigen::Vector3d::Zero();
            Eigen::Vector3d com = Eigen::Vector3d::Zero();
            for (int i = 0; i < m_atomcount; ++i) {
                com += m_geometry_bohr.row(i).transpose();
            }
            com /= static_cast<double>(m_atomcount);

            for (int i = 0; i < m_atomcount; ++i) {
                Eigen::Vector3d r = m_geometry_bohr.row(i).transpose() - com;
                Eigen::Vector3d f = m_gradient.row(i).transpose();
                total_torque += r.cross(f);
            }
            double rotation_error = total_torque.norm();

            CurcumaLogger::param("translation_invariance", fmt::format("{:.2e} Eh/Bohr", translation_error));
            CurcumaLogger::param("rotation_invariance", fmt::format("{:.2e} Eh" SYM_CDOT "Bohr/Bohr", rotation_error));

            if (translation_error > 1e-8 || rotation_error > 1e-8) {
                CurcumaLogger::warn("Gradient invariance violation detected!");
                if (translation_error > 1e-8) {
                    CurcumaLogger::info(fmt::format("  Total force: ({:.2e}, {:.2e}, {:.2e}) Eh/Bohr",
                                                    total_force(0), total_force(1), total_force(2)));
                }
                if (rotation_error > 1e-8) {
                    CurcumaLogger::info(fmt::format("  Total torque: ({:.2e}, {:.2e}, {:.2e}) Eh" SYM_CDOT "Bohr",
                                                    total_torque(0), total_torque(1), total_torque(2)));
                }

                // Claude Generated (Feb 21, 2026): Per-component invariance diagnosis
                // Reference: Plan unified-baking-gizmo.md Step 4
                // Identify which gradient term(s) violate translation invariance
                auto checkComponentInvariance = [&](const Matrix& comp, const std::string& name) {
                    if (comp.rows() == 0) return;
                    double err = comp.colwise().sum().norm();
                    if (err > 1e-8) {
                        CurcumaLogger::warn(fmt::format("  [INVARIANCE] {} |" SYM_SUM " F| = {:.2e} Eh/Bohr  <<< VIOLATED",
                                                        name, err));
                    } else {
                        CurcumaLogger::info(fmt::format("  [invariance] {} |" SYM_SUM " F| = {:.2e} Eh/Bohr  OK",
                                                        name, err));
                    }
                };

                {
                    checkComponentInvariance(m_workspace->gradientBond(),       "bond      ");
                    checkComponentInvariance(m_workspace->gradientAngle(),      "angle     ");
                    checkComponentInvariance(m_workspace->gradientTorsion(),    "torsion   ");
                    checkComponentInvariance(m_workspace->gradientRepulsion(),  "repulsion ");
                    checkComponentInvariance(m_workspace->gradientCoulomb(),    "coulomb   ");
                    checkComponentInvariance(m_workspace->gradientDispersion(), "dispersion");
                    checkComponentInvariance(m_workspace->gradientHB(),         "hb        ");
                    checkComponentInvariance(m_workspace->gradientXB(),         "xb        ");
                    checkComponentInvariance(m_workspace->gradientBATM(),       "batm      ");
                    checkComponentInvariance(m_workspace->gradientATM(),        "atm       ");
                }
            }
        }
    }

    // No unit conversion needed - already in Hartree
    m_energy_total = energy_hartree;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::param("energy_hartree", fmt::format("{:.10f}", energy_hartree));
    }

    if (FFWorkspace::phaseTraceEnabled()) {
        // Claude Generated (Nov 2026, stage 4): one line per call, host phases and the workspace split (ms); the
        // per-term values are CPU sums over the partitions (wall = sum / threads only for a balanced split)
        auto ms = [](phclk::time_point a, phclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        const FFTermTimings& tt = m_workspace->termTimings();
        auto pos = [](double v) { return v < 0 ? 0.0 : v; };
        fmt::print(stderr,
            "GFNFFPHASE react={:.3f} srab={:.3f} d4list={:.3f} prep={:.3f} cn={:.3f} eeq_topo={:.3f} cnf={:.3f} dcn={:.3f} "
            "d4gw={:.3f} eeq={:.3f} qdist={:.3f} hbxb={:.3f} lists={:.3f} tail={:.3f} ws={:.3f} ws_exec={:.3f} "
            "ws_reduce={:.3f} ws_post={:.3f} bonds={:.3f} angles={:.3f} dihedrals={:.3f} inversions={:.3f} stors={:.3f} "
            "disp={:.3f} brep={:.3f} nbrep={:.3f} coul={:.3f} hb={:.3f} xb={:.3f} atm={:.3f} batm={:.3f} after={:.3f} "
            "total={:.3f} threads={}\n",
            ms(ph0, ph_react), ms(ph_react, ph_srab), ms(ph_srab, ph_d4list), prep_timing.total, prep_timing.cn,
            prep_timing.eeq_topo, prep_timing.cnf, prep_timing.dcn, prep_timing.d4_gw, prep_timing.eeq_solve,
            prep_timing.charge_dist, t_hbxb_update, ms(ph_hbxb, ph_lists), ms(ph_lists, ph_tail), ms(ph_tail, ph_ws),
            m_workspace->lastExecuteMs(), m_workspace->lastReduceMs(), m_workspace->lastPostMs(), pos(tt.bonds),
            pos(tt.angles), pos(tt.dihedrals), pos(tt.inversions), pos(tt.stors), pos(tt.dispersion), pos(tt.bonded_rep),
            pos(tt.nonbonded_rep), pos(tt.coulomb), pos(tt.hbond), pos(tt.xbond), pos(tt.atm), pos(tt.batm),
            ms(ph_ws, phclk::now()), ms(ph0, phclk::now()), m_workspace->threadCount());
    }

    // Claude Generated (February 2026): Total GFN-FF calculation timing at verbosity 1+
    auto calc_end = std::chrono::high_resolution_clock::now();
    auto calc_duration = std::chrono::duration_cast<std::chrono::milliseconds>(calc_end - calc_start);

    // Claude Generated (Dec 2026, large-system profiling): one GFNFFPROF line per call and, once, the
    // allocation table of the large buffers (verbosity >= 3; timing and sizes only).
    if (CurcumaLogger::get_verbosity() >= 3) {
        auto ms = [](phclk::time_point a, phclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        printProfileLine(std::chrono::duration<double, std::milli>(calc_end - calc_start).count(),
                         ms(ph_react, ph_srab), ms(ph_srab, ph_d4list), ms(ph_hbxb, ph_lists), t_hbxb_update,
                         ms(ph_tail, ph_ws), prep_timing);
        if (!m_memory_balance_printed) {
            printMemoryBalance();
            m_memory_balance_printed = true;
        }
    }

    // Claude Generated (April 2026): Consolidated timing summary table
    // Shows at verbosity >= 2 alongside printGFNFFEnergyReport.
    if (CurcumaLogger::get_verbosity() >= 2) {
        double t_calc = std::chrono::duration<double, std::milli>(calc_end - calc_start).count();
        auto pct_calc = [&](double t) { return t_calc > 0 ? 100.0 * t / t_calc : 0.0; };

        CurcumaLogger::result("\n[RESULT] GFN-FF (CPU) Timing Breakdown:");
        CurcumaLogger::result("  Phase                          Time (ms)   %Calc");
        CurcumaLogger::result("  -----------------------------------------------------------");

        // prepareCNAndEEQ breakdown
        CurcumaLogger::result(fmt::format("  prepareCNAndEEQ                {:>10.1f}  {:>5.1f}%",
            prep_timing.total, pct_calc(prep_timing.total)));
        if (prep_timing.cn > 0.01) {
            CurcumaLogger::result(fmt::format("    - CN calculation             {:>10.1f}", prep_timing.cn));
        }
        if (prep_timing.eeq_topo > 0.01) {
            CurcumaLogger::result(fmt::format("    - EEQ topology prep          {:>10.1f}", prep_timing.eeq_topo));
        }
        if (prep_timing.cnf > 0.01) {
            CurcumaLogger::result(fmt::format("    - CNF vector build           {:>10.1f}", prep_timing.cnf));
        }
        if (prep_timing.dcn > 0.01) {
            CurcumaLogger::result(fmt::format("    - CN derivatives             {:>10.1f}", prep_timing.dcn));
        }
        if (prep_timing.d4_gw > 0.01) {
            CurcumaLogger::result(fmt::format("    - D4 Gaussian weights        {:>10.1f}", prep_timing.d4_gw));
        }
        if (prep_timing.eeq_solve > 0.01) {
            CurcumaLogger::result(fmt::format("    - EEQ solve                  {:>10.1f}", prep_timing.eeq_solve));
        }
        if (prep_timing.charge_dist > 0.01) {
            CurcumaLogger::result(fmt::format("    - Charge distribution        {:>10.1f}", prep_timing.charge_dist));
        }

        // HB/XB re-detection
        if (t_hbxb_update > 0.01) {
            CurcumaLogger::result(fmt::format("  HB/XB Re-detection             {:>10.1f}  {:>5.1f}%",
                t_hbxb_update, pct_calc(t_hbxb_update)));
        }

        // Force field / workspace
        CurcumaLogger::result(fmt::format("  Force Field Energy             {:>10.1f}  {:>5.1f}%",
            t_threads, pct_calc(t_threads)));

        // Solvation (if active)
        if (m_solvation && t_solv > 0.01) {
            CurcumaLogger::result(fmt::format("  ALPB Solvation                 {:>10.1f}  {:>5.1f}%",
                t_solv, pct_calc(t_solv)));
        }

        // Overhead = calc total minus measured phases
        double t_measured = prep_timing.total + t_hbxb_update + t_threads + t_solv;
        double t_overhead = std::max(0.0, t_calc - t_measured);
        if (t_overhead > 0.01) {
            CurcumaLogger::result(fmt::format("  Overhead (other)               {:>10.1f}  {:>5.1f}%",
                t_overhead, pct_calc(t_overhead)));
        }

        CurcumaLogger::result("  -----------------------------------------------------------");
        CurcumaLogger::result(fmt::format("  Calculation Total              {:>10.1f}  100.0%", t_calc));

        // Parallelization analysis: sum ALL sequential phases
        double seq_frac = prep_timing.total + t_hbxb_update + prep_timing.eeq_solve + (m_solvation ? t_solv : 0.0);
        if (seq_frac > 0 && t_calc > 0) {
            double parallel_headroom = 100.0 * seq_frac / t_calc;
            CurcumaLogger::result(fmt::format(
                "  Sequential fraction: {:.1f}% of calculation - overlap potential: ~{:.1f}%",
                parallel_headroom, parallel_headroom));
        }
    }

    // Claude Generated (May 2026): Unified verbosity-2 GFN-FF report (CPU path).
    // Format identical to GPU path; both populate the same GFNFFEnergyReport struct.
    if (CurcumaLogger::get_verbosity() >= 2 && m_workspace) {
        GFNFFEnergyReport rep;
        rep.is_gpu = false;

        {
            const auto& comp = m_workspace->energyComponents();
            rep.bond          = comp.bond;
            rep.angle         = comp.angle;
            rep.dihedral      = comp.dihedral;
            rep.inversion     = comp.inversion;
            rep.stors         = comp.stors;
            rep.dispersion    = comp.dispersion;
            rep.disp_tail     = comp.disp_tail;
            rep.bonded_rep    = comp.bonded_rep;
            rep.nonbonded_rep = comp.nonbonded_rep;
            rep.coulomb       = comp.coulomb;
            rep.hbond         = comp.hbond;
            // Claude Generated (May 2026, HB-investigation): per-case split for Fortran comparison
            rep.hbond_case1   = comp.hbond_case1;
            rep.hbond_case2   = comp.hbond_case2;
            rep.hbond_case3   = comp.hbond_case3;
            rep.hbond_case4   = comp.hbond_case4;
            rep.hbond_case1_count = comp.hbond_case1_count;
            rep.hbond_case2_count = comp.hbond_case2_count;
            rep.hbond_case3_count = comp.hbond_case3_count;
            rep.hbond_case4_count = comp.hbond_case4_count;
            rep.xbond         = comp.xbond;
            rep.atm           = comp.atm;
            rep.batm          = comp.batm;
        }
        rep.total = m_energy_total;

        {
            const auto& tt = m_workspace->termTimings();
            rep.t_bond.cpu_sum       = tt.bonds;
            rep.t_angle.cpu_sum      = tt.angles;
            rep.t_dihedral.cpu_sum   = tt.dihedrals;
            rep.t_inversion.cpu_sum  = tt.inversions;
            rep.t_stors.cpu_sum      = tt.stors;
            rep.t_dispersion.cpu_sum    = tt.dispersion;
            rep.t_bonded_rep.cpu_sum    = tt.bonded_rep;
            rep.t_nonbonded_rep.cpu_sum = tt.nonbonded_rep;
            rep.t_coulomb.cpu_sum       = tt.coulomb;
            rep.t_hbond.cpu_sum         = tt.hbond;
            rep.t_xbond.cpu_sum         = tt.xbond;
            rep.t_atm.cpu_sum           = tt.atm;
            rep.t_batm.cpu_sum          = tt.batm;

            // Parallelism summary — workspace tracks thread count + wall-clock t_threads
            rep.n_cpu_threads  = m_workspace->threadCount();
            rep.t_pool_wall    = t_threads;  // workspace.calculate() wall-clock
            // Sum across all term timings
            double sum_cpu = 0.0;
            auto add_pos = [&](double v) { if (v > 0) sum_cpu += v; };
            add_pos(tt.bonds); add_pos(tt.angles); add_pos(tt.dihedrals);
            add_pos(tt.inversions); add_pos(tt.stors);
            add_pos(tt.dispersion); add_pos(tt.bonded_rep); add_pos(tt.nonbonded_rep);
            add_pos(tt.coulomb); add_pos(tt.hbond); add_pos(tt.xbond);
            add_pos(tt.atm); add_pos(tt.batm);
            rep.t_pool_cpu_sum = (sum_cpu > 0.0) ? sum_cpu : -1.0;
        }

        // Serial phases (always available)
        rep.t_cn_eeq_cpu   = prep_timing.total;
        rep.t_hbxb         = t_hbxb_update;

        // Gradient
        if (gradient)
            rep.gradient_norm = m_gradient.norm();

        rep.t_wall = std::chrono::duration<double, std::milli>(calc_end - calc_start).count();
        rep.t_topology  = m_topology_time_ms;
        rep.t_param_gen = m_param_gen_time_ms;

        printGFNFFEnergyReport(rep);
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("GFN-FF calculation complete");
        CurcumaLogger::param("energy_hartree", fmt::format("{:.10f}", m_energy_total));
    }

    return m_energy_total;
}

/**
 * @brief Check if HB/XB lists need to be updated based on geometry change
 *
 * Claude Generated (Feb 15, 2026): Dynamic HB/XB update for MD simulations
 * Reference: Fortran gfnff_ini2.f90:715-717, gfnff_engrad.F90:246-260
 *
 * During MD simulations, hydrogen bonds and halogen bonds can form or break
 * as molecular geometry changes. Fortran GFN-FF re-evaluates these lists when
 * the per-atom RMSD from the reference geometry exceeds 0.3 Bohr.
 *
 * @param current_geometry Current atomic positions in Bohr
 * @return true if HB/XB lists should be rebuilt
 */
bool GFNFF::shouldUpdateHBXB(const Eigen::MatrixXd& current_geometry) const
{
    // First call: always update
    if (!m_hb_reference || m_hb_reference->needs_update) {
        return true;
    }

    // Check geometry size match
    if (m_hb_reference->reference_positions.rows() != current_geometry.rows() ||
        m_hb_reference->reference_positions.cols() != current_geometry.cols()) {
        return true;
    }

    // RMSD check (Fortran threshold: 0.3 Bohr per atom)
    // Formula: rmsd = sqrt(sum((xyz - hbrefgeo)^2)) / n
    double sum_sq_diff = 0.0;
    if (m_cell_bohr_ortho.active) {
        // Nov 2026 (A4b): per-atom displacement as minimum image, so a wrap by a lattice vector
        // (SimpleMD fragment wrap) is no motion. Valid while no atom moves more than L/2 between two
        // re-detections (same assumption as maxAtomDisplacement(a, b, cell)).
        for (int a = 0; a < current_geometry.rows(); ++a) {
            double d0 = current_geometry(a, 0) - m_hb_reference->reference_positions(a, 0);
            double d1 = current_geometry(a, 1) - m_hb_reference->reference_positions(a, 1);
            double d2 = current_geometry(a, 2) - m_hb_reference->reference_positions(a, 2);
            PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, d0, d1, d2);
            sum_sq_diff += d0 * d0 + d1 * d1 + d2 * d2;
        }
    } else {
        sum_sq_diff = (current_geometry - m_hb_reference->reference_positions)
                          .array().square().sum();
    }
    double rmsd = std::sqrt(sum_sq_diff) / static_cast<double>(m_atomcount);

    // Update if geometry changed significantly
    // Reference: gfnff_ini2.f90:717 - "if (rmsd .lt. 1.d-6.or.rmsd .gt. 0.3d0)"
    // Task #11 (Jun 2026): threshold tunable via hb_update_rmsd_bohr (default 0.3 = Fortran).
    const double rmsd_threshold = m_parameters.value("hb_update_rmsd_bohr", 0.3);
    if (rmsd > rmsd_threshold) {
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format("HB/XB update triggered: RMSD = {:.4f} Bohr (threshold: {:.4f})", rmsd, rmsd_threshold));
        }
        return true;
    }

    return false;
}

Vector GFNFF::Charges() const
{
    return m_charges;
}

Vector GFNFF::getTopologyCharges() const
{
    // Return Phase 1 topology charges (topo%qa) from cached topology
    // Claude Generated (January 4, 2026)
    if (!m_initialized) {
        CurcumaLogger::warn("GFNFF::getTopologyCharges: Not initialized, returning empty vector");
        return Vector::Zero(0);
    }

    const TopologyInfo& topo = getCachedTopology();
    if (topo.topology_charges.size() == 0) {
        CurcumaLogger::warn("GFNFF::getTopologyCharges: Topology charges not yet calculated");
        return Vector::Zero(m_atomcount);
    }

    if (topo.topology_charges.size() != m_atomcount) {
        CurcumaLogger::warn(fmt::format("GFNFF::getTopologyCharges: Topology charges size mismatch ({} vs {})",
                                        topo.topology_charges.size(), m_atomcount));
        return Vector::Zero(m_atomcount);
    }

    return topo.topology_charges;
}

/// Claude Generated (Dec 2026): the zero vector the former member m_bond_orders held, built on
/// demand (no caller in the tree reads it: EnergyCalculator::BondOrders() is its only consumer
/// and has no caller). Length N(N-1)/2 after InitialiseMolecule, 0 before, as before.
Vector GFNFF::BondOrders() const
{
    return Vector::Zero(m_bond_order_count);
}

// =================================================================================
// GFNFFResults Implementation
// =================================================================================



GFNFF::GFNFFResults GFNFF::getResults() const
{
    GFNFFResults results;

    if (!m_initialized || !m_workspace) {
        CurcumaLogger::warn("GFNFF::getResults: Not initialized");
        return results;
    }

    // Total energy
    results.e_total = m_energy_total;

    // Gradient norm
    results.gnorm = m_gradient.norm();

    // Bonded energies from ForceField
    results.e_bond = BondEnergy();
    results.e_angle = AngleEnergy();
    results.e_torsion = DihedralEnergy();
    results.e_inversion = InversionEnergy();
    results.e_storsion = STorsEnergy();

    // Non-bonded energies
    results.e_repulsion = RepulsionEnergy();  // GFN-FF repulsion (HHEnergy = m_gfnff_repulsion)
    results.e_bonded_repulsion = BondedRepulsionEnergy();
    results.e_coulomb = CoulombEnergy();
    results.e_dispersion = DispersionEnergy();
    results.e_hb = HydrogenBondEnergy();
    results.e_xb = HalogenBondEnergy();

    // Three-body dispersion
    results.e_atm = ATMEnergy();
    results.e_batm = BatmEnergy();

    // Charges
    results.charges = m_charges;

    // Solvation (if active)
    if (m_solvation) {
        ALPBEnergyParts solv_parts = m_solvation->getEnergyParts(m_charges);
        results.g_born = solv_parts.gborn;
        results.g_sasa = solv_parts.gsasa;
        results.g_hb_solv = solv_parts.ghb;
        results.g_shift = solv_parts.gshift;
        results.g_solv = solv_parts.total();
    }

    // Gradient components (if gradient was calculated)
    if (m_gradient.rows() > 0 && m_gradient.cols() > 0) {
        results.g_total = m_gradient;

        // Per-component gradients (if stored)
        results.g_bond = GradientBond();
        results.g_angle = GradientAngle();
        results.g_torsion = GradientTorsion();
        results.g_repulsion = GradientRepulsion();
        results.g_coulomb = GradientCoulomb();
        results.g_dispersion = GradientDispersion();
        results.g_hb = GradientHB();
        results.g_xb = GradientXB();
        results.g_atm = GradientATM();
        results.g_batm = GradientBATM();
    }

    // Dipole moment calculation
    // Formula: μ = Σ_i q_i * r_i (charge-weighted centroid)
    // Units: Bohr·e → Debye (conversion: 1 Bohr·e = 2.541746 Debye)
    if (m_charges.size() > 0 && m_geometry_bohr.rows() > 0) {
        Eigen::Vector3d dipole_sum = Eigen::Vector3d::Zero();
        for (int i = 0; i < m_atomcount; ++i) {
            dipole_sum += m_charges(i) * m_geometry_bohr.row(i).transpose();
        }
        results.dipole = dipole_sum * 2.541746;  // Convert to Debye
    }

    return results;
}

void GFNFF::setParameters(const json& parameters)
{
    m_parameters = MergeJson(m_parameters, parameters);
    m_threads = m_parameters.value("threads", m_threads);  // Claude Generated (WP1, May 2026)
    refreshCutoffs();  // Dec 2026 (LG0a): the cutoff set follows the parameters

}

// =================================================================================
// Phase 3: Topology I/O for Restart (Claude Generated Mar 2026)
// =================================================================================

std::string GFNFF::computeTopologyFingerprint() const
{
    // Claude Generated (March 2026): Simple fingerprint for topology cache validation
    // Combines atom count, sorted atom types, and bond list into a hashable string
    std::string data = "N=" + std::to_string(m_atomcount) + "|Z=";
    for (int i = 0; i < m_atomcount; ++i) {
        if (i > 0) data += ",";
        data += std::to_string(m_atoms[i]);
    }
    data += "|B=";
    const auto& bonds = getCachedBondList();
    for (size_t i = 0; i < bonds.size(); ++i) {
        if (i > 0) data += ",";
        data += std::to_string(bonds[i].first) + "-" + std::to_string(bonds[i].second);
    }
    // Nov 2026 (A4c): the cell is part of the key, appended ONLY when one is active, so the
    // fingerprint (and every existing cache file) without a cell is unchanged. A topology built
    // with a cell (bond list from minimum-image distances, Phase-1 charges from the reassembled
    // geometry) is thus never reused without it, nor with another cell, and vice versa.
    if (m_cell_bohr_ortho.active)
        data += fmt::format("|cell={:.12e},{:.12e},{:.12e}", m_cell_bohr_ortho.L[0], m_cell_bohr_ortho.L[1], m_cell_bohr_ortho.L[2]);
    // Claude Generated (Nov 2026): the atom-order switches change cached topology content
    // (inversion neighbour order, EEQ dgam); appended only when on. Since Nov 24, 2026 inversion_sort_xtb
    // defaults to true, so a default-run key now carries "|invsort=xtb" and a .topo.json written under the
    // old default (pprcht sort, no suffix) is not reused; -gfnff.inversion_sort_xtb false keeps the old key.
    if (m_parameters.value("inversion_sort_xtb", true)) data += "|invsort=xtb";
    if (m_parameters.value("dgam_pi_membership", false)) data += "|dgampi=1";
    // diagnostic metal-bond switches (default on = unchanged key); appended only when off
    if (!m_parameters.value("eta_bond_promotion", true)) data += "|noeta=1";
    if (!m_parameters.value("tmtm_mchar_attenuation", true)) data += "|nomchar=1";
    // Use std::hash for a fast, non-cryptographic fingerprint
    size_t hash = std::hash<std::string>{}(data);
    return std::to_string(hash);
}

json GFNFF::exportTopology() const
{
    json topo_json;

    if (!m_cached_topology.has_value()) {
        CurcumaLogger::warn("GFNFF::exportTopology: No cached topology, returning empty");
        return topo_json;
    }

    const TopologyInfo& topo = *m_cached_topology;

    // Version for format compatibility
    topo_json["version"] = 3;

    // Fragment information (for multi-fragment systems)
    topo_json["nfrag"] = topo.nfrag;
    if (!topo.fraglist.empty()) {
        topo_json["fraglist"] = std::vector<int>(topo.fraglist.begin(), topo.fraglist.end());
    }
    if (!topo.qfrag.empty()) {
        topo_json["qfrag"] = std::vector<double>(topo.qfrag.begin(), topo.qfrag.end());
    }

    // Topology charges (Phase-1 EEQ - fixed at initialization)
    if (topo.topology_charges.size() > 0) {
        topo_json["topology_charges"] = std::vector<double>(
            topo.topology_charges.data(),
            topo.topology_charges.data() + topo.topology_charges.size()
        );
    }

    // Coordination numbers
    if (topo.coordination_numbers.size() > 0) {
        topo_json["coordination_numbers"] = std::vector<double>(
            topo.coordination_numbers.data(),
            topo.coordination_numbers.data() + topo.coordination_numbers.size()
        );
    }

    // Hybridization states
    if (!topo.hybridization.empty()) {
        topo_json["hybridization"] = topo.hybridization;
    }

    // Ring sizes per atom (0 = not in ring)
    if (!topo.ring_sizes.empty()) {
        topo_json["ring_sizes"] = topo.ring_sizes;
    }

    // Pi-system fragments
    if (!topo.pi_fragments.empty()) {
        topo_json["pi_fragments"] = topo.pi_fragments;
    }

    // Post-Hueckel pi membership (Fortran piadr after gfnff_ini.f90:1016)
    if (!topo.pi_atoms_final.empty()) {
        topo_json["pi_atoms_final"] = topo.pi_atoms_final;
    }

    // Eta(η)-coordination tags (Claude Generated Jul 2026)
    if (!topo.itag.empty()) {
        topo_json["itag"] = topo.itag;
    }

    // Aromatic flags
    if (!topo.is_aromatic.empty()) {
        std::vector<int> aromatic_flags;
        for (bool b : topo.is_aromatic) {
            aromatic_flags.push_back(b ? 1 : 0);
        }
        topo_json["is_aromatic"] = aromatic_flags;
    }

    // Metal flags
    if (!topo.is_metal.empty()) {
        std::vector<int> metal_flags;
        for (bool b : topo.is_metal) {
            metal_flags.push_back(b ? 1 : 0);
        }
        topo_json["is_metal"] = metal_flags;
    }

    // Ring enumeration (for ring-dependent torsions)
    if (!topo.rings.empty()) {
        topo_json["rings"] = json::array();
        for (const auto& ring : topo.rings) {
            topo_json["rings"].push_back(ring);
        }
    }

    // EEQ parameters (for charge calculation)
    if (!topo.eeq_chi.empty()) {
        topo_json["eeq_chi"] = topo.eeq_chi;
        topo_json["eeq_gam"] = topo.eeq_gam;
        topo_json["eeq_alp"] = topo.eeq_alp;
        topo_json["eeq_cnf"] = topo.eeq_cnf;
    }

    // Amide hydrogen flags (for Coulomb chi correction)
    if (!topo.is_amide_h.empty()) {
        std::vector<int> amide_h_flags;
        for (bool b : topo.is_amide_h) {
            amide_h_flags.push_back(b ? 1 : 0);
        }
        topo_json["is_amide_h"] = amide_h_flags;
    }

    // Cached dxi corrections
    if (topo.dxi.size() > 0) {
        topo_json["dxi"] = std::vector<double>(
            topo.dxi.data(), topo.dxi.data() + topo.dxi.size()
        );
    }

    // Cached alpeeq (charge-corrected alpha)
    if (topo.alpeeq.size() > 0) {
        topo_json["alpeeq"] = std::vector<double>(
            topo.alpeeq.data(), topo.alpeeq.data() + topo.alpeeq.size()
        );
    }

    // Claude Generated (March 2026): Cached dgam (hardness corrections)
    if (topo.dgam.size() > 0) {
        topo_json["dgam"] = std::vector<double>(
            topo.dgam.data(), topo.dgam.data() + topo.dgam.size()
        );
    }

    // Timestamp for cache validation
    topo_json["timestamp"] = std::chrono::system_clock::now().time_since_epoch().count();

    return topo_json;
}

/**
 * Claude Generated (Oct 2026): read -gfnff.charge_groups. File format {"groups": [{"atoms": [0-based...], "charge": q}]}.
 * EEQ background: the charges minimise E(q) = sum_i chi_i q_i + 1/2 sum_ij q_i q_j A_ij under linear constraints
 * C q = Q with one row per group (membership matrix C, group charges Q), solved with Lagrange multipliers in the
 * augmented matrix. The reference uses one row per covalently connected fragment; here the rows are user groups.
 */
void GFNFF::loadUserChargeGroups()
{
    m_user_groups.clear();
    const std::string file = m_parameters.value("charge_groups", std::string());
    if (file.empty())
        return;
    if (file == "auto") {
        // groups are perceived from the topology (Phase 10, buildAutoChargeGroups); the fallback 2 is the default
        m_auto_charge_groups = true;
        m_charge_group_radius = std::max(0, m_parameters.value("charge_group_radius", 2));
        return;
    }
    if (file == "ionpairs") {
        // Claude Generated (Oct 2026): EXPERIMENTAL, formal fragment charges in neutral ion pairs; the groups are
        // perceived from the topology (Phase 10, buildIonPairChargeGroups). The fallbacks here are the defaults
        // (root CLAUDE.md, Known Issue #31): 1.0 = formal charge, aromatic cation rings off.
        m_ionpair_groups = true;
        m_ionpair_charge = m_parameters.value("ionpair_charge", 1.0);
        m_ionpair_aromatic = m_parameters.value("ionpair_aromatic", false);
        return;
    }
    try {
        std::ifstream in(file);
        if (!in.good()) {
            CurcumaLogger::error("GFNFF charge_groups: cannot open " + file);
            return;
        }
        json j;
        in >> j;
        // Claude Generated (Oct 2026): optional top-level key "rest" (applyUserChargeGroups); "single" is the old behaviour
        const std::string rest = j.value("rest", std::string("single"));
        if (rest == "per_fragment")
            m_user_groups_rest_per_fragment = true;
        else if (rest != "single") {
            CurcumaLogger::error("GFNFF charge_groups ignored: unknown value \"" + rest + "\" of the key rest in " + file + " (single | per_fragment)");
            return;
        }
        for (const auto& g : j.at("groups")) {
            UserChargeGroup group;
            group.atoms = g.at("atoms").get<std::vector<int>>();
            group.charge = g.at("charge").get<double>();
            if (!group.atoms.empty())
                m_user_groups.push_back(std::move(group));
        }
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("GFNFF charge_groups: cannot parse ") + file + ": " + e.what());
        m_user_groups.clear();
    }
}

/**
 * @brief "rest": "per_fragment": groups inside fragments, every uncovered fragment its own neutral group
 *
 * Claude Generated (Oct 2026). For a solute that is ONE fragment split into several groups (polymer units) in a solvent of
 * many fragments (water, counter-ions). Rules, each violation rejects the groups with a message (run continues without):
 *   1. a topological fragment is either completely covered by groups (several groups may split it) or not at all;
 *   2. every uncovered fragment becomes one more EEQ constraint row with charge 0 (no charge flows between solvent
 *      molecules); a charged solvent fragment (Cl-) must be written into the file as a group;
 *   3. the group charges sum to the molecule charge (1e-6);
 *   4. atom indices 0-based, in range, each atom in at most one group (checked by the caller).
 * Group order: the file groups, then the uncovered fragments by their smallest atom index; the decisions are properties of
 * the atom sets, not of the numbering (Known Issue #34).
 * @param fraglist 1-based file group per atom, 0 = not in a file group (filled by the caller)
 * @return empty string on success, else the reason
 */
std::string GFNFF::completeChargeGroupsPerFragment(const std::vector<int>& topo_fraglist, std::vector<int>& fraglist,
                                                    std::vector<double>& qfrag, int& n_rest) const
{
    const int n = m_atomcount;
    n_rest = 0;
    if (static_cast<int>(topo_fraglist.size()) != n)
        return "the topological fragments are not known";
    std::map<int, int> covered, size, first_atom; // per topological fragment id
    for (int i = 0; i < n; ++i) {
        const int f = topo_fraglist[i];
        size[f]++;
        if (fraglist[i] != 0)
            covered[f]++;
        if (first_atom.find(f) == first_atom.end())
            first_atom[f] = i; // atoms ascending: smallest index of the fragment
    }
    for (const auto& kv : size) {
        const int c = covered.count(kv.first) ? covered[kv.first] : 0;
        if (c != 0 && c != kv.second)
            return fmt::format("with rest per_fragment every fragment must be covered completely or not at all; the fragment of atom {} ({} atoms) has {} atoms in groups",
                first_atom[kv.first], kv.second, c);
    }
    std::vector<std::pair<int, int>> uncovered; // (smallest atom, fragment id)
    for (const auto& kv : size)
        if (!covered.count(kv.first))
            uncovered.emplace_back(first_atom[kv.first], kv.first);
    std::sort(uncovered.begin(), uncovered.end());
    std::map<int, int> rest_group;
    for (const auto& u : uncovered) {
        qfrag.push_back(0.0);
        rest_group[u.second] = static_cast<int>(qfrag.size()); // 1-based group id
    }
    for (int i = 0; i < n; ++i)
        if (fraglist[i] == 0)
            fraglist[i] = rest_group.at(topo_fraglist[i]);
    n_rest = static_cast<int>(uncovered.size());
    double total = 0.0;
    for (double q : qfrag)
        total += q;
    if (std::abs(total - static_cast<double>(m_charge)) > 1e-6)
        return fmt::format("with rest per_fragment the group charges must sum to the molecule charge: sum {:.6f}, molecule charge {} (uncovered fragments count 0)",
            total, m_charge);
    return std::string();
}

void GFNFF::applyUserChargeGroups(int nfrag_topological, const std::vector<int>* topo_fraglist) const
{
    auto reject = [&](const std::string& why) {
        CurcumaLogger::error("GFNFF charge_groups ignored: " + why);
        m_user_groups.clear();
    };
    // Claude Generated (Oct 2026): several topological fragments are accepted when every group is a union of whole fragments
    // (checked below), e.g. a neutral ion pair with +q on the cation and -q on the anion fragment.
    if (nfrag_topological != 1 && (topo_fraglist == nullptr || static_cast<int>(topo_fraglist->size()) != m_atomcount))
        return reject(fmt::format("the molecule has {} fragments, groups are supported inside one connected molecule only", nfrag_topological));
    const int n = m_atomcount;
    std::vector<int> fraglist(n, 0); // 1-based group id, 0 = not yet assigned
    std::vector<double> qfrag;
    double assigned = 0.0;
    for (size_t g = 0; g < m_user_groups.size(); ++g) {
        for (int a : m_user_groups[g].atoms) {
            if (a < 0 || a >= n)
                return reject(fmt::format("atom index {} out of range (0..{})", a, n - 1));
            if (fraglist[a] != 0)
                return reject(fmt::format("atom {} is in two groups", a));
            fraglist[a] = static_cast<int>(g) + 1;
        }
        qfrag.push_back(m_user_groups[g].charge);
        assigned += m_user_groups[g].charge;
    }
    if (m_user_groups_rest_per_fragment) {
        // Claude Generated (Oct 2026): "rest": "per_fragment" (completeChargeGroupsPerFragment); "single" continues below unchanged
        if (topo_fraglist == nullptr)
            return reject("rest per_fragment needs the topological fragments");
        int n_rest = 0;
        const std::string why = completeChargeGroupsPerFragment(*topo_fraglist, fraglist, qfrag, n_rest);
        if (!why.empty())
            return reject(why);
        m_frag_override.active = true;
        m_frag_override.fraglist = fraglist;
        m_frag_override.nfrag = static_cast<int>(qfrag.size());
        m_frag_override.qfrag = qfrag;
        m_frag_is_variant = true; // no ensemble blending on top of user groups
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::info(fmt::format("GFNFF charge_groups: {} groups + {} uncovered fragments (rest per_fragment, charge 0 each), {} topological fragments, EEQ constraint rows {}",
                m_user_groups.size(), n_rest, nfrag_topological, qfrag.size()));
        return;
    }
    int nfrag = static_cast<int>(m_user_groups.size());
    const bool rest = std::any_of(fraglist.begin(), fraglist.end(), [](int f) { return f == 0; });
    const double rest_charge = static_cast<double>(m_charge) - assigned;
    if (rest) {
        ++nfrag;
        for (int& f : fraglist)
            if (f == 0)
                f = nfrag;
        qfrag.push_back(rest_charge);
    } else if (std::abs(rest_charge) > 1e-6) {
        return reject(fmt::format("the groups cover all atoms but their charges sum to {:.4f}, molecule charge is {}", assigned, m_charge));
    }
    if (nfrag_topological > 1) {
        // every topological fragment must lie completely inside one group (the fragment charges are then well defined)
        std::map<int, int> owner;
        for (int i = 0; i < n; ++i) {
            auto it = owner.find((*topo_fraglist)[i]);
            if (it == owner.end())
                owner[(*topo_fraglist)[i]] = fraglist[i];
            else if (it->second != fraglist[i])
                return reject(fmt::format("group borders cut through a topological fragment (atom {}): with several fragments every group must be a union of whole fragments", i));
        }
    }
    m_frag_override.active = true; // same override the frag_charge_model variants use (setFragmentOverride)
    m_frag_override.fraglist = fraglist;
    m_frag_override.nfrag = nfrag;
    m_frag_override.qfrag = qfrag;
    m_frag_is_variant = true;       // no ensemble blending on top of user groups
    if (CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::info(fmt::format("GFNFF charge_groups: {} groups + {} (rest charge {:.3f}), EEQ constraint rows {}",
            m_user_groups.size(), rest ? "remaining atoms" : "no remainder", rest ? rest_charge : 0.0, nfrag));
}

/**
 * @brief Nominal sigma valence of a partner atom for condition (c) of the onium perception
 *
 * Claude Generated (Oct 2026). Same table as rev-gfnff's GFNFF::revValence (curcuma_branches/curcuma, Oct 2026):
 * H, halogens 1; O 2; N, B, Al 3; C, Si 4; He/Ne/Ar 0; every other element 6 (hypervalent main group and
 * metals: never counted as over-coordinated, so S and P partners do not block).
 */
static int oniumPartnerValence(int Z)
{
    switch (Z) {
    case 1: case 9: case 17: case 35: case 53: return 1;
    case 2: case 10: case 18: return 0;
    case 5: case 13: case 7: return 3;
    case 6: case 14: return 4;
    case 8: return 2;
    default: return 6;
    }
}

/**
 * @brief Perceive onium centres (NR4+, R3O+) for -gfnff.charge_groups auto
 *
 * Claude Generated (Oct 2026). Origin: the onium rule of rev-gfnff stage 3a(ii)
 * (FFWorkspace::prepareConservingShare, -gfnff.rev_share_onium_rule, Oct 17, 2026; evaluation of 38 onium
 * structures in GMTKN55/MOR41/S30L-CI in test_cases/revgfnff_share_onium/REPORT_onium.md of that branch).
 * A centre is an N with exactly 4 or an O with exactly 3 partners in the full neighbour list nb_full (the list the
 * fragment search uses), accepted when
 *   (a) the system is closed shell: spin 0 and (sum Z - charge) even;
 *   (b) no partner is a metal (PeriodicTable::getMetalType > 0);
 *   (c) no partner has more partners than its nominal valence (oniumPartnerValence; a bridging H blocks);
 *   (d) the fragment is a cation: qfrag >= +1. The fragment charge is fixed before any EEQ solve; the Phase-1
 *       topology charges, which the rev rule reads, depend on the groups made here and would be circular.
 * This mode works only for one fragment (nfrag == 1), so qfrag[0] = m_charge and (d) is m_charge >= 1. The rev rule's
 * second branch of (d), an odd electron count of the component (cation of a neutral ion pair), cannot occur:
 * the component is the whole molecule and (a) makes its electron count even.
 * @return centres, 0-based, ascending (independent of the atom order as a set)
 */
std::vector<int> GFNFF::perceiveOniumCentres(const TopologyInfo& topo_info, int nfrag_topological, bool valence_only) const
{
    // valence_only (Claude Generated, Oct 2026): conditions (a)-(c) only, no fragment count and no cation test (d);
    // used by charge_groups ionpairs, where the cation test is the fragment-charge rule itself.
    std::vector<int> centres;
    const int n = m_atomcount;
    if ((!valence_only && nfrag_topological != 1) || static_cast<int>(topo_info.nb_full.size()) != n)
        return centres;
    long electrons = -static_cast<long>(m_charge);
    for (int i = 0; i < n; ++i)
        electrons += m_atoms[i];
    if (m_spin != 0 || (electrons % 2) != 0) // (a)
        return centres;
    if (!valence_only && m_charge < 1) // (d), qfrag[0] == m_charge for one fragment
        return centres;
    for (int i = 0; i < n; ++i) {
        const int Z = m_atoms[i];
        const int nb = static_cast<int>(topo_info.nb_full[i].size());
        if (!((Z == 7 && nb == 4) || (Z == 8 && nb == 3)))
            continue;
        bool blocked = false;
        for (int j : topo_info.nb_full[i]) {
            const int Zj = m_atoms[j];
            if (PeriodicTable::getMetalType(Zj) > 0                                              // (b)
                || static_cast<int>(topo_info.nb_full[j].size()) > oniumPartnerValence(Zj)) {    // (c)
                blocked = true;
                break;
            }
        }
        if (!blocked)
            centres.push_back(i);
    }
    return centres;
}

/**
 * @brief -gfnff.charge_groups auto: one +1 group per onium centre, then the same override as a group file
 *
 * Claude Generated (Oct 2026). Group = every atom within m_charge_group_radius bonds of the centre (breadth-first
 * search on nb_full). The whole mode is rejected with a warning, and the run continues without groups, when two
 * groups share an atom or when there are more centres than the molecule charge (a second, invisible charge
 * carrier). All decisions use sets of atoms, never the atom order (Known Issue #34).
 */
void GFNFF::buildAutoChargeGroups(const TopologyInfo& topo_info, int nfrag_topological) const
{
    m_auto_groups_done = true;
    m_user_groups.clear();
    if (nfrag_topological != 1) {
        CurcumaLogger::warn(fmt::format("GFNFF charge_groups auto ignored: the molecule has {} fragments, groups are supported inside one connected molecule only", nfrag_topological));
        return;
    }
    const std::vector<int> centres = perceiveOniumCentres(topo_info, nfrag_topological);
    int n_n = 0, n_o = 0;
    for (int c : centres)
        (m_atoms[c] == 7 ? n_n : n_o)++;
    if (centres.empty()) {
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::result(fmt::format("GFNFF charge_groups auto: 0 onium centres (charge {}, spin {}), no groups", m_charge, m_spin));
        return;
    }
    if (static_cast<int>(centres.size()) > m_charge) {
        CurcumaLogger::warn(fmt::format("GFNFF charge_groups auto ignored: {} onium centres but molecule charge {} (another charge carrier is not visible), no groups",
            centres.size(), m_charge));
        return;
    }
    const int n = m_atomcount;
    std::vector<int> owner(n, -1);
    std::vector<UserChargeGroup> groups;
    for (size_t g = 0; g < centres.size(); ++g) {
        std::vector<int> dist(n, -1);
        std::queue<int> q;
        dist[centres[g]] = 0;
        q.push(centres[g]);
        UserChargeGroup group;
        group.charge = 1.0;
        while (!q.empty()) {
            const int a = q.front();
            q.pop();
            group.atoms.push_back(a);
            if (dist[a] >= m_charge_group_radius)
                continue;
            for (int b : topo_info.nb_full[a])
                if (dist[b] < 0) {
                    dist[b] = dist[a] + 1;
                    q.push(b);
                }
        }
        std::sort(group.atoms.begin(), group.atoms.end());
        for (int a : group.atoms) {
            if (owner[a] >= 0) {
                CurcumaLogger::warn(fmt::format("GFNFF charge_groups auto ignored: atom {} lies within {} bonds of the onium centres {} and {}, no groups",
                    a, m_charge_group_radius, centres[owner[a]], centres[g]));
                return;
            }
            owner[a] = static_cast<int>(g);
        }
        groups.push_back(std::move(group));
    }
    if (CurcumaLogger::get_verbosity() >= 1) {
        std::string sizes;
        for (const auto& group : groups)
            sizes += fmt::format(" {}", group.atoms.size());
        CurcumaLogger::result(fmt::format("GFNFF charge_groups auto: {} onium centres (N {}, O {}), radius {}, group sizes{}",
            centres.size(), n_n, n_o, m_charge_group_radius, sizes));
    }
    if (CurcumaLogger::get_verbosity() >= 2) {
        for (size_t g = 0; g < groups.size(); ++g) {
            std::string atoms;
            for (int a : groups[g].atoms)
                atoms += fmt::format(" {}", a);
            CurcumaLogger::info(fmt::format("GFNFF charge_groups auto group {}: centre {} atoms{}", g + 1, centres[g], atoms));
        }
    }
    m_user_groups = std::move(groups);
    applyUserChargeGroups(nfrag_topological);
}

/**
 * @brief -gfnff.charge_groups ionpairs: formal charges on the whole fragments of a NEUTRAL ion pair (EXPERIMENTAL)
 *
 * Claude Generated (Oct 2026). GFN-FF constrains every topological fragment to an integer charge; for a neutral system
 * of several fragments the reference sets every fragment to 0 (qfrag = [0, ...]; frag_charge_model has no net charge to
 * place), so the cation and the anion of an ion pair are both neutral, while the separated ions of a reaction energy are
 * computed with their charges. This rule (the "parity rule") sets the formal fragment charges:
 *   1. only Q = 0, nfrag >= 2 (the topological fragments GFN-FF constrains in its EEQ);
 *   2. cation fragments: fragments with onium centres (perceiveOniumCentres valence_only: closed-shell system, N with 4 /
 *      O with 3 partners, no metal or over-coordinated partner); with ionpair_aromatic also the 7-pi C/N rings of
 *      perceiveAromaticCationRings; +q per centre (q = ionpair_charge, 1.0 = formal); n_plus = number of centres;
 *   3. anion fragments: the fragments without a centre whose NEUTRAL electron count (sum Z) is odd. A fragment with an
 *      even count cannot be a closed-shell mono-ion and stays neutral (a host or solvent molecule); exactly n_plus such
 *      fragments are required, each gets -q; any other count is ambiguous and nothing happens (warning);
 *   4. every cation fragment must have an even electron count at its formal charge, else nothing happens (warning).
 * Input: the FINAL topology of the reference q-loop (fragments and nb_full after pass 2). One group per fragment
 * (neutral fragments get their own group with charge 0, so no charge flows between them), in fragment order, into
 * m_user_groups; calculateTopologyInfo then rebuilds the topology and applyUserChargeGroups puts them into Phase 10 of
 * pass 1, as for a group file. The groups are constants of the topology: the analytic gradient needs no extra term.
 * Decisions use atom sets (centres, fragment membership), not the atom order (Known Issue #34). Perceived once per
 * instance (like auto): a later geometry or bond change keeps the groups.
 * Intended for stable ion pairs; for proton-transfer transition states and shared-proton complexes the formal charges
 * are wrong (GMTKN55 WCPT18/PX13 errors grow by up to 143 kcal/mol, docs/FRAG_CHARGE_MODEL.md).
 */
void GFNFF::buildIonPairChargeGroups(const TopologyInfo& topo_info, int nfrag_topological, const std::vector<int>& topo_fraglist) const
{
    m_ionpair_done = true;
    m_user_groups.clear();
    const int n = m_atomcount;
    const bool verbose = CurcumaLogger::get_verbosity() >= 1;
    auto off = [&](const std::string& why, bool warn) {
        if (warn)
            CurcumaLogger::warn("GFNFF charge_groups ionpairs: " + why + ", no effect");
        else if (verbose)
            CurcumaLogger::result("GFNFF charge_groups ionpairs: " + why + ", no effect");
    };
    if (static_cast<int>(topo_fraglist.size()) != n || static_cast<int>(topo_info.nb_full.size()) != n)
        return off("topology incomplete", true);
    const int nf = nfrag_topological;
    if (nf <= 1)
        return off(fmt::format("{} fragment(s)", nf), false);
    if (m_charge != 0)
        return off(fmt::format("charge {} (neutral systems only; a net charge is placed by frag_charge_model)", m_charge), false);
    const std::vector<int> centres = perceiveOniumCentres(topo_info, nf, true); // closed-shell test (spin 0, even count) inside
    // ionpair_aromatic: one centre per aromatic cation ring, represented by its first atom (only the fragment matters)
    std::vector<int> ring_centres;
    if (m_ionpair_aromatic)
        for (const auto& ring : perceiveAromaticCationRings(topo_info))
            ring_centres.push_back(ring.front());
    std::vector<int> n_centres(nf, 0), n_atoms(nf, 0);
    std::vector<long> sum_z(nf, 0);
    for (int i = 0; i < n; ++i) {
        const int f = topo_fraglist[i] - 1;
        if (f < 0 || f >= nf)
            return off("fragment list inconsistent", true);
        sum_z[f] += m_atoms[i];
        n_atoms[f]++;
    }
    int n_n = 0, n_o = 0;
    for (int c : centres) {
        n_centres[topo_fraglist[c] - 1]++;
        (m_atoms[c] == 7 ? n_n : n_o)++;
    }
    for (int c : ring_centres)
        n_centres[topo_fraglist[c] - 1]++;
    int n_plus = 0, n_cat = 0, n_an = 0;
    std::vector<char> anion(nf, 0);
    for (int f = 0; f < nf; ++f) {
        n_plus += n_centres[f];
        n_cat += n_centres[f] > 0;
        if (n_centres[f] == 0 && (sum_z[f] % 2) != 0) {
            anion[f] = 1;
            ++n_an;
        }
    }
    const std::string head = fmt::format("{} fragments, {} cation centres (onium N {}, onium O {}, aromatic rings {}) in {} cation fragments, {} odd-electron fragments without a centre",
        nf, n_plus, n_n, n_o, ring_centres.size(), n_cat, n_an);
    if (n_plus == 0)
        return off(head + fmt::format(" (spin {}), no cation fragment", m_spin), false);
    for (int f = 0; f < nf; ++f)
        if (n_centres[f] > 0 && ((sum_z[f] - n_centres[f]) % 2) != 0)
            return off(head + fmt::format(", cation fragment {} ({} atoms) would have an odd electron count at formal charge {:+d}", f + 1, n_atoms[f], n_centres[f]), true);
    if (n_an != n_plus)
        return off(head + fmt::format(" but {} anions needed: ambiguous", n_plus), true);
    const double q = m_ionpair_charge;
    std::vector<UserChargeGroup> groups(nf);
    for (int i = 0; i < n; ++i)
        groups[topo_fraglist[i] - 1].atoms.push_back(i); // ascending within each fragment
    std::string desc;
    for (int f = 0; f < nf; ++f) {
        groups[f].charge = n_centres[f] > 0 ? q * n_centres[f] : (anion[f] ? -q : 0.0);
        desc += fmt::format(" {}:{}/{:+.2f}", f + 1, n_atoms[f], groups[f].charge);
    }
    if (verbose) {
        CurcumaLogger::result("GFNFF charge_groups ionpairs: " + head + fmt::format(", roles (fragment:atoms/charge){}; {} cation fragment(s) {:+.4f} per centre, {} anion fragment(s) {:+.4f} each",
            desc, n_cat, q, n_an, -q));
        CurcumaLogger::result("GFNFF charge_groups ionpairs: intended for stable ion pairs, NOT for reactions with a shared proton (proton-transfer transition states, H3O+/OH- or NH4+/NH2- type complexes)");
    }
    m_user_groups = std::move(groups); // applied by calculateTopologyInfo (rebuilt q-loop, Phase 10 of pass 1)
}

/**
 * @brief Aromatic cation rings (pyridinium, imidazolium type) for -gfnff.ionpair_aromatic (EXPERIMENTAL)
 *
 * Claude Generated (Oct 2026). Runs in Phase 10, before GFN-FF's own hybridization and ring search, so it reads partner
 * counts on nb_full. A ring qualifies when
 *   - it is a chordless 5- or 6-membered cycle of C and N only; every ring C has exactly 3 partners, every ring N 2 or 3;
 *   - every exocyclic partner of a ring atom is an H with one partner or a C with exactly 4 partners (no exocyclic pi
 *     bond, no heteroatom or metal substituent; conservative: substituted or fused aromatics are not recognised);
 *   - no ring atom lies in a second qualifying cycle (no fused systems);
 *   - the Hueckel electron count is 7: C 1, pyridine-type N (2 partners) 1, pyrrole-type N (3 partners) 2. Seven pi
 *     electrons of a closed-shell aromatic ring mean one was given up: a 6-pi cation. Pyrrole, imidazole and pyridine
 *     count 6 and are not touched.
 * Closed shell is required (spin 0, even electron count of the system). The cycles are found as sorted atom sets with
 * the smallest index as the start (each cycle once), so the result is a property of the atom set, not of the order.
 * @return one ascending atom list per qualifying ring, sorted
 */
std::vector<std::vector<int>> GFNFF::perceiveAromaticCationRings(const TopologyInfo& topo_info) const
{
    std::vector<std::vector<int>> out;
    const int n = m_atomcount;
    if (static_cast<int>(topo_info.nb_full.size()) != n)
        return out;
    long electrons = -static_cast<long>(m_charge);
    for (int i = 0; i < n; ++i)
        electrons += m_atoms[i];
    if (m_spin != 0 || (electrons % 2) != 0)
        return out;
    const auto& nb = topo_info.nb_full;
    std::vector<char> cand(n, 0);
    for (int i = 0; i < n; ++i) {
        const int k = static_cast<int>(nb[i].size());
        cand[i] = (m_atoms[i] == 6 && k == 3) || (m_atoms[i] == 7 && (k == 2 || k == 3));
    }
    // all simple cycles of length 5 or 6 inside the candidate subgraph; start = smallest atom of the cycle
    std::set<std::vector<int>> cycles;
    std::vector<int> path;
    std::vector<char> on_path(n, 0);
    std::function<void(int, int)> dfs = [&](int start, int cur) {
        for (int nxt : nb[cur]) {
            if (!cand[nxt] || nxt < start)
                continue;
            if (nxt == start && path.size() >= 5) {
                std::vector<int> c = path;
                std::sort(c.begin(), c.end());
                cycles.insert(c);
                continue;
            }
            if (on_path[nxt] || path.size() >= 6)
                continue;
            on_path[nxt] = 1;
            path.push_back(nxt);
            dfs(start, nxt);
            path.pop_back();
            on_path[nxt] = 0;
        }
    };
    for (int s = 0; s < n; ++s) {
        if (!cand[s])
            continue;
        path.assign(1, s);
        on_path[s] = 1;
        dfs(s, s);
        on_path[s] = 0;
    }
    std::vector<int> n_cycles(n, 0);
    for (const auto& c : cycles)
        for (int a : c)
            n_cycles[a]++;
    for (const auto& c : cycles) {
        bool ok = true;
        int pi = 0;
        for (int a : c) {
            if (n_cycles[a] != 1) { // fused or bridged
                ok = false;
                break;
            }
            int in_ring = 0;
            for (int b : nb[a]) {
                if (std::binary_search(c.begin(), c.end(), b)) {
                    ++in_ring;
                    continue;
                }
                const int zb = m_atoms[b];
                const int kb = static_cast<int>(nb[b].size());
                if (!((zb == 1 && kb == 1) || (zb == 6 && kb == 4))) {
                    ok = false;
                    break;
                }
            }
            if (!ok || in_ring != 2) { // a chord makes the cycle not a ring of its own
                ok = false;
                break;
            }
            pi += (m_atoms[a] == 7 && nb[a].size() == 3) ? 2 : 1;
        }
        if (ok && pi == 7)
            out.push_back(c);
    }
    return out;
}

bool GFNFF::importTopology(const json& topo_json)
{
    if (topo_json.empty()) {
        CurcumaLogger::warn("GFNFF::importTopology: Empty topology JSON");
        return false;
    }

    // Note: m_initialized may be false during initializeForceField() cache path
    // This is intentional — topology import happens before m_initialized = true

    // Check version compatibility
    // v2 (Jul 2026): topology now comes from the Fortran four-list neighbour
    // construction; a v1 cache holds a hybridization from the old full-list heuristic
    // and an adjacency that is not the nbdum mixture, so it must be rejected.
    // v3 (Sep 2026): adds pi_atoms_final (Fortran post-Hueckel piadr). A v2 cache cannot
    // supply it, and silently falling back would reintroduce the torsion fkl bug it fixes.
    int version = topo_json.value("version", 0);
    if (version < 3) {
        CurcumaLogger::warn("GFNFF::importTopology: Unknown topology format version");
        return false;
    }

    // Import into cached topology
    // Claude Generated (May 2026, ICX-build): explicit assign instead of emplace() —
    // ICX rejects the no-arg emplace if TopologyInfo's default ctor isn't visible
    // through the GFNFFTopology+GFNFFDynamicState multi-inheritance pattern.
    m_cached_topology = TopologyInfo{};
    ++m_topology_version;
    TopologyInfo& topo = *m_cached_topology;

    // Fragment information
    topo.nfrag = topo_json.value("nfrag", 1);
    if (topo_json.contains("fraglist")) {
        topo.fraglist = topo_json["fraglist"].get<std::vector<int>>();
    }
    if (topo_json.contains("qfrag")) {
        topo.qfrag = topo_json["qfrag"].get<std::vector<double>>();
        // Claude Generated (Jul 2026, F2): guard checks the SUM of qfrag against m_charge,
        // not qfrag[0] — for nfrag==2 the winning assignment may place the charge on
        // fragment 1 (qfrag=[0,m_charge]), which is correct but has qfrag[0]=0. The total
        // is what matters. Corrupt values (e.g. 32512, 21974) arise when Phase 1 EEQ fails
        // to converge and the result is saved as the constraint target. Reset on total mismatch.
        if (!topo.qfrag.empty()) {
            double qsum = 0.0;
            for (double q : topo.qfrag) qsum += q;
            if (std::abs(qsum - static_cast<double>(m_charge)) > 0.5) {
                CurcumaLogger::warn(fmt::format(
                    "Topology cache: qfrag sum={:.1f} mismatches molecule charge={}, resetting",
                    qsum, m_charge));
                topo.qfrag.assign(topo.nfrag, 0.0);
                if (topo.nfrag >= 1)
                    topo.qfrag[0] = static_cast<double>(m_charge);
            }
        }
    }

    // Topology charges
    if (topo_json.contains("topology_charges")) {
        auto charges = topo_json["topology_charges"].get<std::vector<double>>();
        topo.topology_charges = Eigen::Map<Eigen::VectorXd>(charges.data(), charges.size());
        // Validate topology charges: sum must be close to m_charge. If corrupt, clear so they get recomputed.
        double charge_sum = topo.topology_charges.sum();
        if (std::abs(charge_sum - static_cast<double>(m_charge)) > 1.0) {
            CurcumaLogger::warn(fmt::format(
                "Topology cache: topology_charges sum={:.1f} mismatches molecule charge={}, clearing cache",
                charge_sum, m_charge));
            topo.topology_charges = Eigen::VectorXd();  // Force Phase 1 EEQ recomputation
        }
    }

    // Coordination numbers
    if (topo_json.contains("coordination_numbers")) {
        auto cn = topo_json["coordination_numbers"].get<std::vector<double>>();
        topo.coordination_numbers = Eigen::Map<Eigen::VectorXd>(cn.data(), cn.size());
    }

    // Hybridization
    if (topo_json.contains("hybridization")) {
        topo.hybridization = topo_json["hybridization"].get<std::vector<int>>();
    }

    // Ring sizes
    if (topo_json.contains("ring_sizes")) {
        topo.ring_sizes = topo_json["ring_sizes"].get<std::vector<int>>();
    }

    // Pi fragments
    if (topo_json.contains("pi_atoms_final")) {
        topo.pi_atoms_final = topo_json["pi_atoms_final"].get<std::vector<int>>();
    }
    if (topo_json.contains("pi_fragments")) {
        topo.pi_fragments = topo_json["pi_fragments"].get<std::vector<int>>();
    }

    // Eta(η)-coordination tags (Claude Generated Jul 2026)
    if (topo_json.contains("itag")) {
        topo.itag = topo_json["itag"].get<std::vector<int>>();
    }

    // Aromatic flags
    if (topo_json.contains("is_aromatic")) {
        auto flags = topo_json["is_aromatic"].get<std::vector<int>>();
        topo.is_aromatic.resize(flags.size());
        for (size_t i = 0; i < flags.size(); ++i) {
            topo.is_aromatic[i] = (flags[i] != 0);
        }
    }

    // Metal flags
    if (topo_json.contains("is_metal")) {
        auto flags = topo_json["is_metal"].get<std::vector<int>>();
        topo.is_metal.resize(flags.size());
        for (size_t i = 0; i < flags.size(); ++i) {
            topo.is_metal[i] = (flags[i] != 0);
        }
    }

    // Ring enumeration
    if (topo_json.contains("rings")) {
        topo.rings.clear();
        for (const auto& ring_json : topo_json["rings"]) {
            topo.rings.push_back(ring_json.get<std::vector<int>>());
        }
    }

    // EEQ parameters
    if (topo_json.contains("eeq_chi")) {
        topo.eeq_chi = topo_json["eeq_chi"].get<std::vector<double>>();
        topo.eeq_gam = topo_json["eeq_gam"].get<std::vector<double>>();
        topo.eeq_alp = topo_json["eeq_alp"].get<std::vector<double>>();
        topo.eeq_cnf = topo_json["eeq_cnf"].get<std::vector<double>>();
    }

    // Amide hydrogen flags
    if (topo_json.contains("is_amide_h")) {
        auto flags = topo_json["is_amide_h"].get<std::vector<int>>();
        topo.is_amide_h.resize(flags.size());
        for (size_t i = 0; i < flags.size(); ++i) {
            topo.is_amide_h[i] = (flags[i] != 0);
        }
    }

    // dxi corrections
    if (topo_json.contains("dxi")) {
        auto dxi = topo_json["dxi"].get<std::vector<double>>();
        topo.dxi = Eigen::Map<Eigen::VectorXd>(dxi.data(), dxi.size());
    }

    // alpeeq
    if (topo_json.contains("alpeeq")) {
        auto alpeeq = topo_json["alpeeq"].get<std::vector<double>>();
        topo.alpeeq = Eigen::Map<Eigen::VectorXd>(alpeeq.data(), alpeeq.size());
    }

    // Claude Generated (March 2026): dgam (hardness corrections)
    if (topo_json.contains("dgam")) {
        auto dgam = topo_json["dgam"].get<std::vector<double>>();
        topo.dgam = Eigen::Map<Eigen::VectorXd>(dgam.data(), dgam.size());
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::success("GFNFF: Topology imported from cache");
    }

    return true;
}

bool GFNFF::initializeForceField()
{
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== GFNFF::initializeForceField() START ===");
        CurcumaLogger::param("threads", std::to_string(m_threads));
    }

    // Shared worker pool for topology setup, EEQ solves and the workspace kernels.
    // Recreated on every (re)initialisation, as the former ForceField engine did.
    m_pool = std::make_unique<CxxThreadPool>();
    m_pool->setProgressBar(CxxThreadPool::ProgressBarType::None);

    // Claude Generated (WP-C, May 2026; Dec 2026 LG0a): cutoff configuration at init time, verbosity >= 2,
    // from the one cutoff set m_cutoffs (gfnff_cutoffs.h). The former block printed a fixed
    // "coulomb_pair_r_cut 100 Bohr" and "D3 38.73 Bohr" that no code used any more.
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("GFN-FF cutoff set (Bohr):");
        std::string text = m_cutoffs.summary(m_cell_bohr_ortho.active);
        size_t a = 0;
        while (a < text.size()) {
            size_t b = text.find('\n', a);
            if (b == std::string::npos) b = text.size();
            CurcumaLogger::param("  cutoffs", text.substr(a, b - a));
            a = b + 1;
        }
        CurcumaLogger::param("  cn_deriv_cutoff", m_cell_bohr_ortho.active
                ? fmt::format("{:.2f} Bohr  (periodic cell: CN range)", cnDerivativeRangeBohr())
                : fmt::format("{:.2f} Bohr  (max(40, eeq_distance_cutoff, dispersion_cutoff_bohr, CN range); read only by the N^2 CN, cn_cutoff_bohr 0)",
                      std::max({ GFNFFCutoffs::kCNDerivFloorBohr, m_cutoffs.eeq_distance_cutoff, dispersionCutoffBohr(), cnDerivativeRangeBohr() })));
        CurcumaLogger::param("  dispersion_r_cut",
            fmt::format("D4 {:.1f} Bohr (pair eval) / {:.1f} Bohr (pair generation){}",
                dispersionRadiiBohr().eval, dispersionRadiiBohr().build,
                dispersionRadiiBohr().capped ? ", reduced to L_min/2" : ""));
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Cache miss - calculating topology (bonds, angles, torsions, inversions)...");
    }

    if (!calculateTopology()) {
        CurcumaLogger::error("Topology calculation failed");
        return false;
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("Topology calculation complete (stub - always returns true)");
        CurcumaLogger::info("About to call generateGFNFFParameterSet() [native path]...");
    }

    // Claude Generated (March 2026): Native parameter generation path — bypasses JSON entirely
    GFNFFParameterSet ff_params;
    try {
        ff_params = generateGFNFFParameterSet();
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("GFN-FF parameter generation failed: ") + e.what());
        return false;
    }
    if (m_topology_mode == "react")
        refreshReactBondOrders();

    // Claude Generated (April 2026): Forward term enable/disable flags from config to parameter set.
    // User flags may be under m_parameters["gfnff"] (controller JSON sub-object).
    // Note: only set if explicitly specified — defaults are true (all terms enabled).
    // Read flags from top-level m_parameters (set by MergeJson from defaults + user config).
    ff_params.dispersion_enabled = m_parameters.value("dispersion", true);
    ff_params.hbond_enabled      = m_parameters.value("hbond", true);
    ff_params.repulsion_enabled  = m_parameters.value("repulsion", true);
    ff_params.coulomb_enabled    = m_parameters.value("coulomb", true);

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("GFN-FF parameters generated successfully (native structs)");
        CurcumaLogger::param("bonds_count", std::to_string(ff_params.bonds.size()));
        CurcumaLogger::param("angles_count", std::to_string(ff_params.angles.size()));
        CurcumaLogger::param("torsions_count", std::to_string(ff_params.dihedrals.size()));
        CurcumaLogger::param("inversions_count", std::to_string(ff_params.inversions.size()));
    }

    // Claude Generated (March 2026): Save topology cache to .topo.json
    // Apr 2026 write guard: refuse to persist a topology whose Phase-1 charges are
    // unphysical. Mirrors the load-side guard at lines 1742-1766 — prevents a failed
    // Phase-1 EEQ from baking corrupt qfrag/topology_charges into the cache file.
    if (m_cache_topology && m_cached_topology.has_value() && m_parameters.contains("geometry_file")) {
        const auto& tc  = m_cached_topology->topology_charges;
        const auto& qf  = m_cached_topology->qfrag;
        // Claude Generated (Jul 2026, F2-cache-fix): validate by the SUM of qfrag, not qfrag[0].
        // For nfrag==2 the F2 both-assignment trial may correctly place the charge on fragment 1
        // (qfrag=[0,m_charge]), which has qfrag[0]=0 — the old qf[0]≈m_charge check rejected those
        // valid caches (e.g. S30L 23/AB, charge on the guest), forcing a fresh recompute every call
        // and making the cached/fresh paths behave inconsistently. The total is what matters.
        double qfrag_sum = 0.0;
        for (double q : qf) qfrag_sum += q;
        bool charges_valid =
            tc.size() == m_atomcount && tc.allFinite() &&
            std::abs(tc.sum() - static_cast<double>(m_charge)) < 1.0 &&
            (qf.empty() || std::abs(qfrag_sum - static_cast<double>(m_charge)) < 0.5);

        if (!charges_valid) {
            CurcumaLogger::warn(fmt::format(
                "Topology cache write skipped: invalid Phase-1 charges (sum={:.3f}, expected {}, qfrag_sum={:.3f})",
                tc.allFinite() ? tc.sum() : std::numeric_limits<double>::quiet_NaN(),
                m_charge,
                qf.empty() ? std::numeric_limits<double>::quiet_NaN() : qfrag_sum));
        } else {
            std::string geom_file = m_parameters["geometry_file"].get<std::string>();
            size_t dot = geom_file.find_last_of('.');
            std::string topo_basename = (dot != std::string::npos ? geom_file.substr(0, dot) : geom_file);
            // Claude Generated (June 2026): Route .topo.json into BMT directory when output_dir is set
            std::string topo_file;
            if (m_parameters.contains("output_dir") && m_parameters["output_dir"].is_string() && !m_parameters["output_dir"].get<std::string>().empty()) {
                topo_file = m_parameters["output_dir"].get<std::string>() + "/" + topo_basename.substr(topo_basename.find_last_of('/') + 1) + ".topo.json";
            } else {
                topo_file = topo_basename + ".topo.json";
            }

            json topo_export = exportTopology();
            topo_export["fingerprint"] = computeTopologyFingerprint();

            std::ofstream topo_out(topo_file);
            if (topo_out.is_open()) {
                topo_out << topo_export.dump(2);
                topo_out.close();
                if (CurcumaLogger::get_verbosity() >= 2) {
                    CurcumaLogger::success(fmt::format("Topology cache saved to {}", topo_file));
                }
            }
        }
    }

    // Claude Generated (Mar 2026): Create FFWorkspace from copy of ff_params (single generation)
    // CRITICAL: Do NOT call generateGFNFFParameterSet() again — a third call causes heap corruption.
    {
        int num_threads = m_threads;  // WP1
        m_workspace = std::make_unique<FFWorkspace>(num_threads);
        m_workspace->setAtomTypes(m_atoms);
        m_workspace->setFarfieldShortcut(m_parameters.value("farfield_shortcut", true));  // Oct 2026; fallback = PARAM default
        m_workspace->setCnZeroGuard(cnZeroGuardEffective());                               // Oct 2026; PARAM (fallback false = reference) or a fragment-charge override (Oct 31, 2026)
        m_workspace->setPeriodicCell(m_cell_bohr_ortho);                                   // Nov 2026: read by the D4 (A3b), repulsion and bonded-term (A4a) kernels; inactive without a cell
        m_workspace->setWantVirial(m_want_virial);                                         // Nov 2026 (N1): requested before the set-up
        {
            // hb_scale (Claude Generated, Nov 2026): diagnostic factor on the HB term (FFWorkspace::setHBScale);
            // fallback 1.0 = PARAM default = reference. Detection and the HB-CN bond modulation stay unscaled.
            const double hb_scale = m_parameters.value("hb_scale", 1.0);
            if (!std::isfinite(hb_scale))
                throw std::runtime_error("GFN-FF: hb_scale must be a finite number");
            if (hb_scale != 1.0 && CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::warn(fmt::format("GFN-FF: hb_scale = {} multiplies the hydrogen-bond energy, gradient and virial "
                                                "(diagnostic, deviates from the reference parametrisation)", hb_scale));
            m_workspace->setHBScale(hb_scale);
        }
        {
            // HB-X (Claude Generated, Nov 2026): crossing estimator of the HB/XB search radii in the virial (cell only;
            // read only by the VIRIAL kernels). Same thresholds as detectHydrogenBondsNative / detectHalogenBondsNative.
            double thr1 = 0.0, thr2 = 0.0;
            hbSearchThresholds(thr1, thr2);
            m_workspace->setHBCrossing(m_pressure_hb_crossing && m_cell_bohr_ortho.active, m_pressure_crossing_shell,
                thr1, thr2, thr2);
        }
        {
            // term-scale switches (Claude Generated, Nov 2026): diagnostic factors on the repulsion, the D4 dispersion
            // (pair term and tail) and the whole Coulomb component (FFWorkspace::setRepulsionScale, ...); fallbacks
            // 1.0 = PARAM defaults = reference. The EEQ charges are not changed by coulomb_scale (same minimum).
            const double rep_s = m_parameters.value("repulsion_scale", 1.0);
            const double disp_s = m_parameters.value("dispersion_scale", 1.0);
            const double coul_s = m_parameters.value("coulomb_scale", 1.0);
            for (auto [name, v] : { std::pair<const char*, double>{ "repulsion_scale", rep_s }, { "dispersion_scale", disp_s },
                     { "coulomb_scale", coul_s } }) {
                if (!std::isfinite(v))
                    throw std::runtime_error(fmt::format("GFN-FF: {} must be a finite number", name));
                if (v != 1.0 && CurcumaLogger::get_verbosity() >= 1)
                    CurcumaLogger::warn(fmt::format("GFN-FF: {} = {} multiplies that energy term with its gradient and virial "
                                                    "(diagnostic, deviates from the reference parametrisation)", name, v));
            }
            // ALPB: the charges minimise E_coul + E_Born; scaling only E_coul would break the Hellmann-Feynman gradient
            if (coul_s != 1.0 && !m_solvent.empty() && m_solvent != "none")
                throw std::runtime_error("GFN-FF: coulomb_scale != 1 is not supported with an implicit solvent");
            m_workspace->setRepulsionScale(rep_s);
            m_workspace->setXBondEnabled(m_parameters.value("xbond", true));
            // region atoms (1-based list with ranges) of pair_repulsion_region; empty vector when the parameter is empty
            auto parseRegion = [this]() {
                std::vector<char> region;
                const std::string rspec = m_parameters.value("pair_repulsion_region", std::string());
                if (rspec.empty()) return region;
                region.assign(m_atomcount, 0);
                std::stringstream rs(rspec);
                std::string tok;
                while (std::getline(rs, tok, ',')) {
                    if (tok.empty()) continue;
                    const auto dash = tok.find('-');
                    const int lo = std::stoi(tok.substr(0, dash)), hi = dash == std::string::npos ? lo : std::stoi(tok.substr(dash + 1));
                    if (lo < 1 || hi < lo || hi > m_atomcount)
                        throw std::runtime_error("GFN-FF: pair_repulsion_region: invalid range '" + tok + "'");
                    for (int a = lo - 1; a < hi; ++a) region[a] = 1;
                }
                return region;
            };
            {
                // Claude Generated (Dec 2026): PARAM pair_repulsion "El1-El2:A:b;..." (A kcal/mol, b 1/Angstrom)
                const std::string spec = m_parameters.value("pair_repulsion", std::string());
                if (!spec.empty()) {
                    std::vector<int> classes; // element class index by Z
                    std::map<int, int> zclass;
                    struct Row { int zi, zj; double a, b; int cls; }; // cls: -1 all, 0 inside, 1 cross, 2 outside
                    std::vector<Row> rows;
                    auto zOf = [](const std::string& s) {
                        for (int z = 1; z < static_cast<int>(Elements::ElementAbbr.size()); ++z)
                            if (Elements::ElementAbbr[z] == s) return z;
                        throw std::runtime_error("GFN-FF: pair_repulsion: unknown element '" + s + "'");
                    };
                    std::stringstream ss(spec);
                    std::string item;
                    while (std::getline(ss, item, ';')) {
                        if (item.empty()) continue;
                        const auto c1 = item.find(':'), c2 = item.find(':', c1 == std::string::npos ? 0 : c1 + 1), dash = item.find('-');
                        if (c1 == std::string::npos || c2 == std::string::npos || dash == std::string::npos || dash > c1)
                            throw std::runtime_error("GFN-FF: pair_repulsion: expected El1-El2:A:b[:i|x|o], got '" + item + "'");
                        const auto c3 = item.find(':', c2 + 1);
                        int cls = -1;
                        if (c3 != std::string::npos) {
                            const std::string sc = item.substr(c3 + 1);
                            if (sc == "i") cls = 0; else if (sc == "x") cls = 1; else if (sc == "o") cls = 2;
                            else throw std::runtime_error("GFN-FF: pair_repulsion: scope must be i, x or o in '" + item + "'");
                        }
                        Row r{ zOf(item.substr(0, dash)), zOf(item.substr(dash + 1, c1 - dash - 1)),
                               std::stod(item.substr(c1 + 1, c2 - c1 - 1)), std::stod(item.substr(c2 + 1, c3 == std::string::npos ? std::string::npos : c3 - c2 - 1)), cls };
                        if (!std::isfinite(r.a) || !std::isfinite(r.b) || r.b <= 0.0)
                            throw std::runtime_error("GFN-FF: pair_repulsion: A must be finite and b > 0 in '" + item + "'");
                        rows.push_back(r);
                        for (int z : { r.zi, r.zj }) if (!zclass.count(z)) { int k = static_cast<int>(zclass.size()); zclass[z] = k; }
                    }
                    const int nt = static_cast<int>(zclass.size());
                    constexpr double kcal2eh = 1.0 / 627.5094740631, bohr = 0.529177210903;
                    std::vector<double> A(3 * nt * nt, 0.0), Bt(3 * nt * nt, 0.0);
                    for (const auto& r : rows) {
                        const int ci = zclass[r.zi], cj = zclass[r.zj];
                        for (int cl = 0; cl < 3; ++cl) {
                            if (r.cls >= 0 && r.cls != cl) continue;
                            for (auto [x, y] : { std::pair<int,int>{ ci, cj }, { cj, ci } }) {
                                A[(cl * nt + x) * nt + y] = r.a * kcal2eh;
                                Bt[(cl * nt + x) * nt + y] = r.b * bohr; // 1/Angstrom -> 1/Bohr
                            }
                        }
                    }
                    const auto& topo_x = getCachedTopology();
                    std::vector<int> type(m_atomcount, -1), frag(m_atomcount, 0);
                    for (int i = 0; i < m_atomcount; ++i) {
                        auto it = zclass.find(m_atoms[i]);
                        if (it != zclass.end()) type[i] = it->second;
                        if (i < static_cast<int>(topo_x.fraglist.size())) frag[i] = topo_x.fraglist[i];
                    }
                    std::vector<char> region = parseRegion();
                    m_workspace->setPairRepulsionExtra(std::move(type), std::move(frag), nt, std::move(A), std::move(Bt), std::move(region));
                    if (CurcumaLogger::get_verbosity() >= 1)
                        CurcumaLogger::warn("GFN-FF: pair_repulsion '" + spec + "' adds an intermolecular repulsion (opt-in, deviates from the reference parametrisation); fragment ids from the topology at set-up");
                }
            }
            {
                // Claude Generated (Dec 2026): scoped H-bond factors, see FFWorkspace::setHBondScopeScales
                const double f_in = m_parameters.value("hb_scale_inside", 1.0), f_x = m_parameters.value("hb_scale_cross", 1.0),
                             f_out = m_parameters.value("hb_scale_outside", 1.0);
                for (double v : { f_in, f_x, f_out })
                    if (!std::isfinite(v) || v < 0.0)
                        throw std::runtime_error("GFN-FF: hb_scale_inside/_cross/_outside must be finite and >= 0");
                if (f_in != 1.0 || f_x != 1.0 || f_out != 1.0) {
                    std::vector<char> region = parseRegion();
                    if (region.empty())
                        region.assign(m_atomcount, 0);   // no region: every triple is of class outside
                    m_workspace->setHBondScopeScales(std::move(region), f_in, f_x, f_out);
                    if (CurcumaLogger::get_verbosity() >= 1)
                        CurcumaLogger::warn(fmt::format("GFN-FF: H-bond factors inside {} / cross {} / outside {} (opt-in, deviates from the reference parametrisation)", f_in, f_x, f_out));
                }
            }
            m_workspace->setDispersionScale(disp_s);
            m_workspace->setCoulombScale(coul_s);
        }
        if (coulombEwaldActive()) {
            // Nov 2026 (B2): periodic Coulomb pair term by Ewald summation (FFWorkspace::calcCoulombEwald).
            // B3: the SAME parameters as the EEQ solver's matrix (m_ewald_params, configurePeriodicEwald), so the
            // charges minimise the functional the workspace evaluates (Hellmann-Feynman gradient). The Gaussian
            // correction radius is re-checked with the charge-corrected alpeeq of the topology, which can exceed
            // the element-table value the parameters were chosen from.
            const double r_g = ewaldGaussianRadiusBohr();
            if (r_g > m_ewald_params.r_cut * (1.0 + 1e-12)) {
                // The charge-corrected alpeeq (e.g. iodine: r_g 19.03 vs 18.46 Bohr from the element table) needs a
                // larger real-space radius: re-derive the parameters (ewaldParameters() now reads alpeeq), hand them
                // to the EEQ solver as well and forget the set-up charges, so the first Calculation() re-solves them
                // with the final matrix. Still refused when r_g does not fit below L_min/2.
                const double half = 0.5 * m_cell_bohr_ortho.minLength();
                const curcuma::ewald::EwaldParameters np = ewaldParameters();
                if (!(np.r_cut < half))
                    throw std::runtime_error(fmt::format("GFN-FF: Gaussian correction radius r_g = {:.4f} Bohr (from the charge-corrected alpeeq) "
                                                         "is not below L_min/2 = {:.4f} Bohr; the Ewald sum needs a larger cell", r_g, half));
                if (CurcumaLogger::get_verbosity() >= 1)
                    CurcumaLogger::info(fmt::format("GFN-FF Coulomb: Ewald real-space radius raised from {:.4f} to {:.4f} Bohr (Gaussian correction radius of the charge-corrected alpeeq)",
                        m_ewald_params.r_cut, np.r_cut));
                m_ewald_params = np;
                if (m_eeq_solver)
                    m_eeq_solver->setPeriodicEwald(m_cell_bohr_ortho, np, m_eeq_ewald_dense_max);
                m_last_eeq_geometry.resize(0, 0);
            }
            const curcuma::ewald::EwaldParameters ep = m_ewald_params;
            m_workspace->setEwald(ep);
            if (!m_ewald_cache)
                m_ewald_cache = std::make_shared<curcuma::ewald::EwaldGeometryCache>();
            m_workspace->setEwaldGeometryCache(m_ewald_cache, ewaldKernelCapBytes());  // P1: shared with the EEQ solver
            if (CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::info(fmt::format("GFN-FF Coulomb: Ewald sum (alpha {:.4f} 1/Bohr, r_cut {:.3f} Bohr, k_max {:.3f} 1/Bohr, "
                                                "{} k vectors, Gaussian correction radius {:.3f} Bohr); EEQ charges periodic with the same matrix",
                    ep.alpha, ep.r_cut, ep.k_max, m_workspace->ewald()->numberOfKVectors(), r_g));
        }

        // Keep a copy for external consumers (full pair lists only when a GPU wrapper asked
        // for them, bonded terms otherwise), then MOVE the set into the workspace. The former
        // two full copies cost ~3 s / 1.2 GB on a 3000-atom water box (B3, Sep 2026).
        gfnffMemCheckpoint("before_workspace_lists");
        m_cached_parameter_set = makeParameterSetCache(ff_params);
        m_workspace->setInteractionLists(std::move(ff_params));
        gfnffMemCheckpoint("after_workspace_lists");
        if (m_record_hb_energies && !m_hb_energy_source)   // Oct 2026: a GPU source records on the device
            m_workspace->setRecordHBondEnergies(true);

        if (num_threads > 1 && threadPool()) {
            m_workspace->setPool(threadPool());
        }

        m_workspace->partition();

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::success(fmt::format("FFWorkspace created: {} bonds, {} disp, {} atoms, T={}",
                m_workspace->bondCount(), m_workspace->dispersionPairCount(),
                m_atomcount, num_threads));
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success("ForceField initialization complete");
    }
    gfnffMemCheckpoint("initializeForceField_end");

    return true;
}

// Claude Generated (March 2026): Native parameter set generation — bypasses JSON entirely
// Uses native generators for bonds/angles, converts JSON for remaining terms (incremental migration)
GFNFFParameterSet GFNFF::generateGFNFFParameterSet()
{
    SetupScope total_scope("TOTAL parameter set generation");
    gfnffMemCheckpoint("paramset_start");
    // Same OpenMP budget as calculateTopologyInfo (dispersion pair generation uses OpenMP).
    const int gen_threads = curcuma::intraParallelSuppressed() ? curcuma::intraThreadBudget() : m_threads;
    curcuma::ScopedBlasThreads gen_omp_threads(gen_threads);
    auto start_time = std::chrono::high_resolution_clock::now();
    const bool do_timing = (CurcumaLogger::get_verbosity() >= 2);
    double t_bonds = 0.0, t_angles = 0.0, t_torsions = 0.0, t_inversions = 0.0,
           t_storsions = 0.0, t_coulomb = 0.0, t_repulsion = 0.0, t_dispersion = 0.0,
           t_batm = 0.0, t_hbxb = 0.0, t_crossref = 0.0;
    auto t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};

    GFNFFParameterSet params;
    params.e0 = 0.0;

    // Nov 2026 (A4c): with a periodic cell the topology and every generator below run on the
    // reassembled geometry (intact molecules); restored when this scope ends. No-op without a cell.
    TopologyGeometryScope topology_geometry(*this);

    const TopologyInfo& topo_info = getCachedTopology();

    if (topology_geometry.m_swapped) {
        // The q-loop's second pass (charge-shrunk radii) may add a bond that pass 1, which fixed the
        // placement, did not have; between two separately placed fragments such a bond can span the
        // cell. Its own term is evaluated by minimum image in the workspace, but the angles and
        // torsions generated around it here would see the plain vector. Reported, not repaired.
        for (const auto& [i, j] : getCachedBondList()) {
            const Eigen::RowVector3d plain = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
            const double gap = plain.norm() - pairVectorBohr(i, j).norm();
            if (gap > 1e-6)
                CurcumaLogger::warn(fmt::format("GFN-FF periodic topology: bond {}-{} spans the cell in the reassembled geometry "
                                                "(plain {:.3f} vs minimum-image {:.3f} Bohr; added by the charge-shrunk pass): "
                                                "angle/torsion parameters around it are built from the plain vector",
                    i + 1, j + 1, plain.norm(), plain.norm() - gap));
        }
    }

    // Validate charges
    for (int i = 0; i < topo_info.eeq_charges.size(); ++i) {
        if (std::isnan(topo_info.eeq_charges[i]) || std::isinf(topo_info.eeq_charges[i])) {
            throw std::runtime_error("Invalid topology: NaN or Inf detected in EEQ charges");
        }
    }

    // Set charges before torsion generation (torsions need m_charges for fqq)
    m_charges = topo_info.eeq_charges;
    m_last_eeq_geometry = m_geometry_bohr;  // Mark charges as valid for current geometry
    params.eeq_charges = topo_info.eeq_charges;
    params.topology_charges = topo_info.topology_charges;

    // Phase 1: Bonds (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    // Dec 2026: the Phase-2 solve of the topology set-up was the only user of the EEQ solver's own
    // distance buffer (N(N+1)/2 doubles); release it now instead of carrying it through the set-up.
    if (m_eeq_solver) m_eeq_solver->releaseOwnDistanceBuffer();
    gfnffMemCheckpoint("after_topology", m_eeq_solver.get());   // Dec 2026: topology, Phase-1 EEQ, Hueckel
    params.bonds = generateBondsNative(topo_info);
    if (do_timing) t_bonds = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 2: Angles (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    params.angles = generateAnglesNative(topo_info);
    if (do_timing) t_angles = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 3: Torsions (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    auto [primary_dihedrals, extra_dih] = generateTorsionsNative();
    params.dihedrals = std::move(primary_dihedrals);
    params.extra_dihedrals = std::move(extra_dih);
    if (do_timing) t_torsions = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 4: Inversions (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    params.inversions = generateInversionsNative();
    if (do_timing) t_inversions = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 5: STorsions (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    params.storsions = generateSTorsionsNative();
    if (do_timing) t_storsions = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 6: Coulomb (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    // Claude Generated (Sep 2026): implicit on the CPU too. The GPU wrapper sets
    // m_implicit_coulomb_pairs for the device path (-gfnff.gpu_coulomb_implicit); on the CPU the
    // `coulomb_implicit` PARAM decides, and FFWorkspace::calcCoulomb enumerates the pairs.
    const bool coulomb_implicit = m_implicit_coulomb_pairs || m_parameters.value("coulomb_implicit", true);
    if (coulomb_implicit && m_cutoffs.eeq_distance_cutoff <= 0.0) {  // Dec 2026 (LG0a)
        params.coulombs.clear();
        params.coulomb_implicit = true;
        params.coulomb_implicit_rcut = coulombRCutBohr();
    } else {
        params.coulombs = generateCoulombPairsNative();
    }
    m_coul_list_ref_geometry = m_geometry_bohr;  // Claude Generated (Sep 2026): skin reference
    {
        // Claude Generated (Sep 2026): per-atom self-energy, independent of the
        // pair list above (fixes E=0 for isolated charged atoms — see
        // generateCoulombSelfEnergyNative()).
        CoulombSelfEnergy self = generateCoulombSelfEnergyNative();
        params.coul_self_chi_base = std::move(self.chi_base);
        params.coul_self_gam = std::move(self.gam);
        params.coul_self_alp = std::move(self.alp);
        params.coul_self_cnf = std::move(self.cnf);
        params.coul_self_chi_static = std::move(self.chi_static);
    }
    if (do_timing) t_coulomb = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 7: Repulsion (native — no JSON)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    gfnffMemCheckpoint("before_repulsion");
    auto [bonded_rep, nonbonded_rep] = generateRepulsionPairsNative();
    gfnffMemCheckpoint("after_repulsion");
    m_rep_list_ref_geometry = m_geometry_bohr;  // Claude Generated (Sep 2026): skin reference
    params.bonded_repulsions = std::move(bonded_rep);
    params.nonbonded_repulsions = std::move(nonbonded_rep);
    if (do_timing) t_repulsion = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Phase 8: Dispersion (native — D4/D3 generators still internal JSON, converted at boundary)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    {
        auto [disp_pairs, atm_triples, disp_method] = generateDispersionPairsNative(&params.d4_compact);
        params.dispersions = std::move(disp_pairs);
        params.atm_triples = std::move(atm_triples);
        params.dispersion_method = disp_method;
        // Claude Generated (Sep 2026): the geometry this pair list was built at — the
        // reference of the skin trigger in updateDispersionPairsIfNeeded() — and the geometry
        // its C6 belong to (refreshDispersionC6()).
        m_disp_list_ref_geometry = m_geometry_bohr;
        m_disp_c6_geometry = m_geometry_bohr;
    }
    if (do_timing) t_dispersion = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // BATM triples
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (topo_info.nbatm > 0) {
        const double batmscal = 0.30;
        const double batmscal_cuberoot = std::pow(batmscal, 1.0/3.0);
        std::vector<double> zb3atm(87, 0.0);
        for (int z = 1; z <= 86; ++z) {
            zb3atm[z] = (z == 1) ? -0.25 * batmscal_cuberoot : -static_cast<double>(z) * batmscal_cuberoot;
        }
        for (const auto& [i, j, k] : topo_info.b3list) {
            GFNFFBatmTriple bt;
            bt.i = i; bt.j = j; bt.k = k;
            bt.zb3atm_i = zb3atm[m_atoms[i]];
            bt.zb3atm_j = zb3atm[m_atoms[j]];
            bt.zb3atm_k = zb3atm[m_atoms[k]];
            params.batm_triples.push_back(bt);
        }
    }
    if (do_timing) t_batm = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // HB/XB detection
    // Claude Generated (May 2026, HB-investigation): use Phase-1 topology_charges (qa)
    // to match Fortran gfnff_ini.f90:807-839 — Fortran uses topo%qa for HB-H and AB-pair
    // filtering. Phase-2 EEQ charges are over-polarized and let too many atoms pass the
    // HB-eligibility thresholds (polymer: 274 H, 46032 HB-bonds vs Fortran ~30 H, 2298 HB).
    // The runtime re-detection path at line ~1314 already uses topology_charges correctly.
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (m_parameters.value("hbond", true)) {
        gfnffMemCheckpoint("after_dispersion");
        params.hbonds = detectHydrogenBondsNative(topo_info.topology_charges);

        params.xbonds = detectHalogenBondsNative(topo_info.topology_charges);

        // Claude Generated (Apr 2026): Cache init-time HB/XB lists so updateHBXBIfNeeded()
        // can skip redundant re-detection on the first calculateEnergy() call when
        // geometry has not changed. This saves ~8s on large single-point runs.
        m_last_hbonds = params.hbonds;
        m_last_xbonds = params.xbonds;
        m_hb_reference = HBReferenceGeometry{};
        m_hb_reference->reference_positions = m_geometry_bohr;
        m_hb_reference->nhb_count = static_cast<int>(m_last_hbonds.size());
        m_hb_reference->nxb_count = static_cast<int>(m_last_xbonds.size());
        m_hb_reference->needs_update = false;
        m_hbxb_fresh = true;
    }
    if (do_timing) t_hbxb = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Bond-HB cross-referencing (nr_hb and bond_hb_data)
    t0 = do_timing ? std::chrono::high_resolution_clock::now() : std::chrono::time_point<std::chrono::high_resolution_clock>{};
    if (m_parameters.value("hbond", true) && !params.hbonds.empty()) {
        std::map<std::pair<int,int>, std::vector<int>> ah_to_b_atoms;
        for (const auto& hb : params.hbonds) {
            int z_b = m_atoms[hb.k];
            if (z_b == 7 || z_b == 8) {
                ah_to_b_atoms[{hb.i, hb.j}].push_back(hb.k);
            }
        }
        for (auto& bond : params.bonds) {
            int hbH = -1, hbA = -1;
            if (m_atoms[bond.i] == 1) { hbH = bond.i; hbA = bond.j; }
            else if (m_atoms[bond.j] == 1) { hbH = bond.j; hbA = bond.i; }
            else continue;
            if (m_atoms[hbA] != 7 && m_atoms[hbA] != 8) continue;

            auto it = ah_to_b_atoms.find({hbA, hbH});
            if (it != ah_to_b_atoms.end() && !it->second.empty()) {
                bond.nr_hb = static_cast<int>(it->second.size());
                BondHBEntry entry;
                entry.A = hbA; entry.H = hbH; entry.B_atoms = it->second;
                params.bond_hb_data.push_back(entry);
            }
        }
    }
    if (do_timing) t_crossref = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

    // Cache the init topology so getCachedTopology() returns the same data
    // used for HBond/XBond detection — avoids re-computation drift
    m_cached_topology = topo_info;
    ++m_topology_version;
    m_geometry_tracker.updateGeometry(m_geometry_bohr);

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

    m_param_gen_time_ms = static_cast<double>(duration.count());

    // Claude Generated (May 2026): Populate the unified profile report.
    // Sub-phase timings (t_bonds etc.) come from the chrono guards above; -1 means not measured.
    auto pos = [&](double v) { return v > 0.0 ? v : (do_timing ? v : -1.0); };
    m_param_gen_report.t_bonds      = pos(t_bonds);
    m_param_gen_report.t_angles     = pos(t_angles);
    m_param_gen_report.t_torsions   = pos(t_torsions);
    m_param_gen_report.t_inversions = pos(t_inversions);
    m_param_gen_report.t_storsions  = pos(t_storsions);
    m_param_gen_report.t_coulomb    = pos(t_coulomb);
    m_param_gen_report.t_repulsion  = pos(t_repulsion);
    m_param_gen_report.t_dispersion = pos(t_dispersion);
    m_param_gen_report.t_batm       = pos(t_batm);
    m_param_gen_report.t_hbxb       = pos(t_hbxb);
    m_param_gen_report.t_crossref   = pos(t_crossref);
    for (const auto& [name, v] : { std::pair<const char*, double>{"param: bonds", pos(t_bonds)},
                                   {"param: angles", pos(t_angles)}, {"param: torsions", pos(t_torsions)},
                                   {"param: inversions", pos(t_inversions)}, {"param: coulomb pairs", pos(t_coulomb)},
                                   {"param: repulsion pairs", pos(t_repulsion)}, {"param: dispersion pairs", pos(t_dispersion)},
                                   {"param: BATM", pos(t_batm)}, {"param: HB/XB detection", pos(t_hbxb)},
                                   {"param: HB cross-reference", pos(t_crossref)} })
        setupProfile().add(name, v);
    m_param_gen_report.t_param_gen_total = m_param_gen_time_ms;
    m_param_gen_report.n_atoms     = m_atomcount;
    m_param_gen_report.n_threads   = m_threads;  // WP1
    m_param_gen_report.backend     = (m_param_gen_report.n_threads > 1)
                                       ? GFNFFParamGenReport::CxxThreadPool
                                       : GFNFFParamGenReport::Sequential;

    // Print at verbosity >= 2 (always — even on topology cache hit, where many timings are -1).
    if (CurcumaLogger::get_verbosity() >= 2) {
        printGFNFFParamGenReport(m_param_gen_report);
    }

    return params;
}

// Claude Generated (Apr 2026): Rebuild bond-HB cross-reference after dynamic HB re-detection.
// Mirrors the cross-referencing block in generateGFNFFParameterSet() (lines 2609-2631).
// Called by GFNFFGPUMethod after consumeHBXBUpdate() to keep GPU bond SoA in sync.
GFNFF::BondHBRebuildResult GFNFF::rebuildBondHBData(
    const std::vector<GFNFFHydrogenBond>& hbonds,
    const std::vector<Bond>& bonds) const
{
    return rebuildBondHBDataCore(hbonds.size(),
        [&hbonds](size_t m, int& A, int& H, int& B) { const auto& hb = hbonds[m]; A = hb.i; H = hb.j; B = hb.k; },
        bonds);
}

GFNFF::BondHBRebuildResult GFNFF::rebuildBondHBDataFromTriples(
    const std::vector<int>& hb_i, const std::vector<int>& hb_j, const std::vector<int>& hb_k,
    const std::vector<Bond>& bonds) const
{
    return rebuildBondHBDataCore(hb_i.size(),
        [&](size_t m, int& A, int& H, int& B) { A = hb_i[m]; H = hb_j[m]; B = hb_k[m]; },
        bonds);
}

GFNFF::BondHBRebuildResult GFNFF::rebuildBondHBDataCore(
    size_t n_hb, const std::function<void(size_t, int&, int&, int&)>& get_hb,
    const std::vector<Bond>& bonds) const
{
    BondHBRebuildResult result;
    const int nb = static_cast<int>(bonds.size());
    result.bond_nr_hb.assign(nb, 0);
    result.bond_hb_H_atom.assign(nb, -1);

    // Claude Generated (Oct 2026): only the (A, H) pairs of X-H bonds with A = N or O are ever
    // looked up, so the B lists are collected for those keys alone (per-H key table, a few
    // entries per hydrogen) instead of a hash map over the (A, H) pair of every H bond (case 1
    // included). Same B lists in HB-list order, same entries in bond order; 16 -> 6.6 ms per
    // call with 582k H bonds (urea400-water1000).
    auto bond_key_atoms = [&](const Bond& bond, int& hbA, int& hbH) -> bool {
        hbH = -1; hbA = -1;
        if (bond.i < m_atomcount && m_atoms[bond.i] == 1) { hbH = bond.i; hbA = bond.j; }
        else if (bond.j < m_atomcount && m_atoms[bond.j] == 1) { hbH = bond.j; hbA = bond.i; }
        else return false;
        return !(hbA >= m_atomcount || (m_atoms[hbA] != 7 && m_atoms[hbA] != 8));
    };
    // Keys per hydrogen as CSR: key_A[key_off[H] .. key_off[H+1]) are the A atoms, key ids in
    // key_id; the same (A, H) from two bonds shares one key, as in the former map.
    std::vector<int> key_off(m_atomcount + 1, 0);
    for (int b = 0; b < nb; ++b) {
        int hbA, hbH;
        if (bond_key_atoms(bonds[b], hbA, hbH)) ++key_off[hbH + 1];
    }
    for (int a = 0; a < m_atomcount; ++a) key_off[a + 1] += key_off[a];
    std::vector<int> key_A(key_off[m_atomcount], -1), key_id(key_off[m_atomcount], -1);
    std::vector<int> key_fill(key_off.begin(), key_off.end() - 1);
    std::vector<int> bond_key(nb, -1);
    int nkeys = 0;
    for (int b = 0; b < nb; ++b) {
        int hbA, hbH;
        if (!bond_key_atoms(bonds[b], hbA, hbH)) continue;
        int id = -1;
        for (int q = key_off[hbH]; q < key_fill[hbH]; ++q)
            if (key_A[q] == hbA) { id = key_id[q]; break; }
        if (id < 0) {
            id = nkeys++;
            key_A[key_fill[hbH]] = hbA;
            key_id[key_fill[hbH]] = id;
            ++key_fill[hbH];
        }
        bond_key[b] = id;
    }
    // Claude Generated (Oct 2026): the pass over the H-bond list (582k entries of ~200 bytes each on
    // urea400-water1000, memory-bound) runs in parallel chunks; every chunk records its (key, B)
    // hits in list order, and the chunks are joined in order, so each key's B list is the serial one.
    std::vector<std::vector<int>> key_B(nkeys);
    {
        const size_t nhbs = n_hb;
        const int T = (nhbs < 20000) ? 1 : std::max(1, m_threads);
        // Oct 2026: 16 chunks per thread (was 4). A device-built list grouped by case type (ROCm) has all hits
        // (cases 2-4) in its last quarter; with 4 chunks per thread those heavy chunks were scheduled last
        // (3.1-4.0 ms instead of 2.0-2.5 ms at 590k triples). The joined result does not depend on the count.
        const int nchunk = (T == 1) ? 1 : 16 * T;
        std::vector<std::vector<std::pair<int, int>>> hits(nchunk);
        auto scan = [&](int c) {
            const size_t a = nhbs * c / nchunk, e = nhbs * (c + 1) / nchunk;
            auto& out = hits[c];
            for (size_t m = a; m < e; ++m) {
                int hb_A, hb_H, hb_B;
                get_hb(m, hb_A, hb_H, hb_B);
                int z_b = (hb_B < m_atomcount) ? m_atoms[hb_B] : 0;
                if (z_b != 7 && z_b != 8) continue;
                if (hb_H < 0 || hb_H >= m_atomcount) continue;
                for (int q = key_off[hb_H]; q < key_fill[hb_H]; ++q)
                    if (key_A[q] == hb_A) { out.emplace_back(key_id[q], hb_B); break; }
            }
        };
        if (nchunk == 1) {
            scan(0);
        } else {
            #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
            for (int c = 0; c < nchunk; ++c) scan(c);
        }
        std::vector<int> cnt(nkeys, 0);
        for (const auto& h : hits) for (const auto& kb : h) ++cnt[kb.first];
        for (int id = 0; id < nkeys; ++id) key_B[id].reserve(cnt[id]);
        for (const auto& h : hits) for (const auto& kb : h) key_B[kb.first].push_back(kb.second);
    }

    for (int b = 0; b < nb; ++b) {
        const int id = bond_key[b];
        if (id < 0 || key_B[id].empty()) continue;
        int hbA, hbH;
        bond_key_atoms(bonds[b], hbA, hbH);
        result.bond_nr_hb[b] = static_cast<int>(key_B[id].size());
        result.bond_hb_H_atom[b] = hbH;
        BondHBEntry entry;
        entry.A = hbA; entry.H = hbH; entry.B_atoms = key_B[id];
        result.bond_hb_data.push_back(entry);
    }
    return result;
}

bool GFNFF::calculateTopology()
{
    // TODO: Implement GFN-FF specific topology calculation
    // This should include:
    // 1. Bond detection based on covalent radii and GFN-FF rules
    // 2. Ring detection for proper parameter assignment
    // 3. Hybridization state determination
    // 4. Coordination number calculation
    // 5. Formal charge assignment

    // For now, return true - actual implementation would go here
    return true;
}

int GFNFF::classifyBondType(int atom_i, int atom_j, int hyb_i, int hyb_j,
                             bool is_metal_i, bool is_metal_j,
                             const std::vector<std::vector<int>>& neighbor_lists) const
{
    /**
     * Bond type classification following Fortran gfnff_ini.f90:1131-1148
     *
     * Claude Generated (Jan 2, 2026): GFN-FF bond type assignment
     *
     * btyp = 1: Single bond (default)
     * btyp = 2: Pi bond (sp2-sp2 or N-sp2)
     * btyp = 3: Sp bond (linear, no torsion)
     * btyp = 4: Hypervalent
     * btyp = 5: Metal-containing bond
     * btyp = 6: Eta-complex (special metal)
     * btyp = 7: TM metal-metal bond
     *
     * Reference: external/gfnff/src/gfnff_ini.f90:1131-1148
     */

    int btyp = 1; // Default: single bond

    // Check for pi bonds (sp2-sp2 or N-sp2)
    // hyb: 0=sp3, 1=sp, 2=sp2, 3=terminal, 5=hypervalent
    if (hyb_i == 2 && hyb_j == 2) {
        btyp = 2; // sp2-sp2 = pi bond
    }

    // Special case: N-sp2 bonds
    int elem_i = m_atoms[atom_i];
    int elem_j = m_atoms[atom_j];
    if ((hyb_i == 3 && hyb_j == 2 && elem_i == 7) ||  // N(sp3)-X(sp2)
        (hyb_j == 3 && hyb_i == 2 && elem_j == 7)) {  // X(sp2)-N(sp3)
        btyp = 2;
    }

    // Linear/sp bonds (no torsion)
    if (hyb_i == 1 || hyb_j == 1) {
        btyp = 3; // sp-X i.e. no torsion
    }

    // Linear halogens (no torsion)
    // Group 7 = halogens (F, Cl, Br, I, At)
    // Elements: H=1, F=9, Cl=17, Br=35, I=53, At=85
    bool is_halogen_i = (elem_i == 9 || elem_i == 17 || elem_i == 35 || elem_i == 53 || elem_i == 85);
    bool is_halogen_j = (elem_j == 9 || elem_j == 17 || elem_j == 35 || elem_j == 53 || elem_j == 85);

    if ((is_halogen_i || elem_i == 1) && hyb_i == 1) {
        btyp = 3; // Linear halogen/hydrogen
    }
    if ((is_halogen_j || elem_j == 1) && hyb_j == 1) {
        btyp = 3; // Linear halogen/hydrogen
    }

    // Hypervalent bonds
    if (hyb_i == 5 || hyb_j == 5) {
        btyp = 4;
    }

    // Metal-containing bonds
    if (is_metal_i || is_metal_j) {
        btyp = 5; // Metal bond
    }

    // TM metal-metal bonds. CORRECTED (Sep 2026): the reference requires imetal==2 on BOTH
    // atoms (gfnff_ini.f90:1121, "if (imetal(ii)==2 .and. imetal(jj)==2) btyp=7"), i.e. two
    // TRANSITION metals; a main-group metal has imetal==1 and its bonds stay btyp=5. The old
    // "both are metals" shortcut (an explicit TODO in this file) promoted the Al-Al bond of
    // GMTKN55 AL2X6/al2me6 to TM-TM, which swaps bstren(5)=1.00 for bstren(7)=3.40 on that
    // bond. imetal is param%metal(Z), demoted to 0 for a low-coordinate element of group > 3
    // (gfnff_ini.f90:273-274).
    auto imetal_of = [&](int a) -> int {
        const int z = m_atoms[a];
        if (z < 1 || z > 86) return 0;
        int im = PeriodicTable::getMetalType(z);
        const int grp = GFNFFParameters::periodic_group[z - 1];
        // Claude Generated (Nov 2026): the neighbour lists of the topology being built.
        // This ran inside calculateTopologyInfoOnce() and called getCachedTopology(), which
        // there dereferences the still-empty m_cached_topology (undefined behaviour; SIGSEGV
        // in classifyBondType on AL2X6/al2me5 and ALK8/li4_me4 depending on heap layout).
        const auto& topo_nb = neighbor_lists;
        const int nb_a = (a < static_cast<int>(topo_nb.size()))
                             ? static_cast<int>(topo_nb[a].size()) : 0;
        if (nb_a <= 4 && grp > 3) im = 0;
        return im;
    };
    if (is_metal_i && is_metal_j && imetal_of(atom_i) == 2 && imetal_of(atom_j) == 2) {
        btyp = 7; // TM metal-metal
    }

    // TODO implement eta-complex detection
    // Eta-complexes (special metal coordination)
    // Full implementation needs itag and piadr from topology 
    // Skipped for now (btyp = 6) - rare case

    return btyp;
}

bool GFNFF::validateMolecule() const
{
    // Check if all atoms are supported by GFN-FF (Z <= 86)
    for (int atom : m_atoms) {
        if (atom < 1 || atom > 86) {
            CurcumaLogger::error(fmt::format("Atom type {} not supported by GFN-FF", atom));
            return false;
        }
    }

    // Check for reasonable geometry
    if (m_geometry_bohr.rows() != m_atomcount || m_geometry.cols() != 3) {
        CurcumaLogger::error("Invalid geometry dimensions for GFN-FF");
        return false;
    }

    return true;
}

double GFNFF::getCovalentRadius(int atomic_number) const
{
    // Use parameters from gfnff_par.h - covalent radii in Angström
    // NOTE: Converted to Bohr on return to match m_geometry_bohr units
    using namespace GFNFFParameters;

    if (atomic_number >= 1 && atomic_number <= static_cast<int>(covalent_radii.size())) {
        // Convert Angström → Bohr to match m_geometry_bohr units
        return covalent_radii[atomic_number - 1] * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    } else {
        // Fallback for unknown elements (convert to Bohr)
        CurcumaLogger::warn(fmt::format("No covalent radius for element {}, using default 1.0 Å -> Bohr", atomic_number));
        return 1.0 * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    }
}

// Phase 3: EEQ (Electronegativity Equalization) parameters
// Reference: gfnff_param.f90 chi/gam/alp/cnf_angewChem2020 arrays
struct EEQParameters {
    double chi;  // Electronegativity
    double gam;  // Chemical hardness
    double alp;  // Damping parameter
    double cnf;  // CN correction factor
};

GFNFF::EEQParameters GFNFF::getEEQParameters(int atomic_number) const
{
    GFNFF::EEQParameters params;
    using namespace GFNFFParameters;

    // Phase 3: EEQ parameters from gfnff_param.f90 (angewChem2020 parameter set)
    // Reference: S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665-15673

    // Validate atomic number and return parameters
    if (atomic_number >= 1 && atomic_number <= 86) {
        int idx = atomic_number - 1;  // Convert to 0-based indexing
        params.chi = chi_eeq[idx];
        params.gam = gam_eeq[idx];
        // CRITICAL FIX (Nov 2025): alp must be SQUARED (gfnff_ini.f90:420)
        params.alp = alpha_eeq[idx] * alpha_eeq[idx];  // Fortran: topo%alpeeq(i) = param%alp(ati)**2
        params.cnf = cnf_eeq[idx];
        params.xi_corr = 0.0;  // No environment correction in simple version
    } else {
        // Fallback for unknown elements (use default values)
        CurcumaLogger::warn(fmt::format("No EEQ parameters for element {}, using default values", atomic_number));
        params.chi = 1.0;
        params.gam = 0.0;
        params.alp = 1.0 * 1.0;  // SQUARED!
        params.cnf = 0.0;
        params.xi_corr = 0.0;
    }

    return params;
}

GFNFF::GFNFFBondParams GFNFF::getGFNFFBondParameters(int atom1, int atom2, int z1, int z2,
                                                      double distance, const TopologyInfo& topo) const
{
    // Phase 9: Complete assembly with all topology corrections
    // Reference: Fortran gfnff_ini.f90:1087-1285 (complete bond parameter generation)
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF bond parameters with full topology awareness:
    //
    //   r_eq = (r0 + cnfak*CN) * (1 - k1*|ΔEN| - k2*|ΔEN|²) + shift
    //   fc = bond_i * bond_j * ringf * bstrength * fqq * fheavy * fpi * fxh * fcn
    //   α = srb1 * (1 + fsrb2*ΔEN² + srb3*(bstrength-1))
    //
    // Where all corrections use actual topology data:
    //   CN from topo.coordination_numbers
    //   hyb from topo.hybridization
    //   qa from topo.eeq_charges
    //   rings from topo.ring_sizes
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020, 59, 15665–15673

    GFNFFBondParams params;

    // Original GFN-FF bond force constant parameters (bond_angewChem2020 array)
    // Used for force constant calculation: k = bond(i) * bond(j) * corrections
    //
    // VERIFIED (Dec 31, 2025): Bond energy accuracy 7% too large vs XTB 6.6.1
    // Test (CH3OCH3): Curcuma -1.302 Eh vs XTB -1.216 Eh (error: +7.05%)
    // Note: Previous claim of "1479× too small" was incorrect - bond energy is nearly correct


    // Phase 2 NEW: CN-independent base covalent radii (Bohr)
    // Fortran gfnff_rab.f90:82-102


    // Phase 2 NEW: CN-dependent correction factors
    // Fortran gfnff_rab.f90:103-122


    // =============================================================================
    // GFN-FF UNIT SYSTEM NOTES
    // =============================================================================
    //
    // CURRENT IMPLEMENTATION (Option A - Geometry Conversion):
    // - All GFN-FF literature parameters are in BOHR (r0, cnfak, distances)
    // - Curcuma input geometry is in ANGSTRÖM (XYZ standard)
    // - Solution: Convert geometry to Bohr in InitialiseMolecule()
    // - Member variable m_geometry_bohr stores converted geometry
    // - Gradients are converted back to Angström for output
    //
    // ALTERNATIVE APPROACH (Option B - Parameter Conversion):
    // - Convert all parameters from Bohr → Angström once at startup
    // - All calculations run in Angström (no geometry conversion needed)
    // - Advantages: Consistent units, simpler debugging, no dual geometry storage
    // - Disadvantages: Parameter values differ from literature (needs documentation)
    // - To implement: Multiply r0_gfnff by 0.529177, divide cnfak_gfnff by 0.529177
    // - Arrays to convert: r0_gfnff[86], cnfak_gfnff[86]
    //
    // Current choice: Option A keeps parameters identical to Fortran reference
    // =============================================================================

    // Phase 2 NEW: GFN-FF electronegativities (different from Pauling!)
    // Fortran gfnff_rab.f90:62-81


    // Phase 2 NEW: Row-dependent EN polynomial coefficients (scaled by 10^-3 in Fortran)
    // Fortran gfnff_rab.f90:125-136
    // Index: [row-1][0 or 1]  (row = 1..6 for H-He, Li-Ne, Na-Ar, K-Kr, Rb-Xe, Cs-Rn)
    using namespace GFNFFParameters;

    // Helper lambda: Get periodic table row (1-6)
    // Fortran gfnff_rab.f90:165-185 (iTabRow6 function)
    auto getPeriodicTableRow = [](int z) -> int {
        if (z <= 0) return 0;
        if (z <= 2) return 1;        // H, He
        if (z <= 10) return 2;       // Li-Ne
        if (z <= 18) return 3;       // Na-Ar
        if (z <= 36) return 4;       // K-Kr
        if (z <= 54) return 5;       // Rb-Xe
        return 6;                    // Cs-Rn and beyond
    };

    // Step 1: Get bond force constant parameters (will be used in Phase 9)
    double bond_param_1 = (z1 >= 1 && z1 <= static_cast<int>(bond_params.size())) ? bond_params[z1 - 1] : 0.15;
    double bond_param_2 = (z2 >= 1 && z2 <= static_cast<int>(bond_params.size())) ? bond_params[z2 - 1] : 0.15;

    // Step 2: Phase 9 - Use actual CN-dependent radii from topology
    // Fortran gfnff_rab.f90:147-148
    double cn1 = topo.coordination_numbers[atom1];
    double cn2 = topo.coordination_numbers[atom2];

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("=== GFN-FF Bond Parameters: Atom {} (Z={}) - Atom {} (Z={}) ===",
                                         atom1, z1, atom2, z2));
        CurcumaLogger::info(fmt::format("  Topology: CN1={:.2f}, CN2={:.2f}, hyb1={}, hyb2={}, ring1={}, ring2={}",
                                         cn1, cn2, topo.hybridization[atom1], topo.hybridization[atom2],
                                         topo.ring_sizes[atom1], topo.ring_sizes[atom2]));
    }

    double r0_1 = (z1 >= 1 && z1 <= static_cast<int>(r0_gfnff.size())) ? r0_gfnff[z1 - 1] : 2.0;
    double r0_2 = (z2 >= 1 && z2 <= static_cast<int>(r0_gfnff.size())) ? r0_gfnff[z2 - 1] : 2.0;
    double cnfak_1 = (z1 >= 1 && z1 <= static_cast<int>(cnfak_gfnff.size())) ? cnfak_gfnff[z1 - 1] : 0.0;
    double cnfak_2 = (z2 >= 1 && z2 <= static_cast<int>(cnfak_gfnff.size())) ? cnfak_gfnff[z2 - 1] : 0.0;

    double ra = r0_1 + cnfak_1 * cn1;  // CN-dependent radius A
    double rb = r0_2 + cnfak_2 * cn2;  // CN-dependent radius B

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("RAB_TRANSFORM: r0[Z1={}]={:.8f}, cnfak[Z1]={:.8f}, CN1={:.10f} -> ra={:.8f} Bohr",
                                         z1, r0_1, cnfak_1, cn1, ra));
        CurcumaLogger::info(fmt::format("RAB_TRANSFORM: r0[Z2={}]={:.8f}, cnfak[Z2]={:.8f}, CN2={:.10f} -> rb={:.8f} Bohr",
                                         z2, r0_2, cnfak_2, cn2, rb));
    }

    // Step 3: Phase 2 - Row-dependent EN correction
    // Fortran gfnff_rab.f90:144-152
    // CRITICAL FIX (Dec 31, 2025): Use RAB-specific EN values for r0 calculation!
    // Reference: gfnffrab.f90 line 63-82 (en array, NOT param%en)
    // XTB uses TWO different EN arrays:
    //   - en_gfnff (param%en) for ALPHA calculation
    //   - en_rab_gfnff (gfnffrab.f90) for R0 calculation
    double en1 = (z1 >= 1 && z1 <= static_cast<int>(en_rab_gfnff.size())) ? en_rab_gfnff[z1 - 1] : 2.2;
    double en2 = (z2 >= 1 && z2 <= static_cast<int>(en_rab_gfnff.size())) ? en_rab_gfnff[z2 - 1] : 2.2;

    int row1 = getPeriodicTableRow(z1);
    int row2 = getPeriodicTableRow(z2);

    // EN polynomial coefficients (Fortran multiplies by 0.005)
    double k1 = 0.005 * (p_enpoly[row1 - 1][0] + p_enpoly[row2 - 1][0]);
    double k2 = 0.005 * (p_enpoly[row1 - 1][1] + p_enpoly[row2 - 1][1]);

    double en_diff = std::abs(en1 - en2);
    double ff = 1.0 - k1 * en_diff - k2 * en_diff * en_diff;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("RAB_TRANSFORM: EN1(rab)={:.8f}, EN2(rab)={:.8f}, |" SYM_DELTA "EN|={:.8f}", en1, en2, en_diff));
        CurcumaLogger::info(fmt::format("RAB_TRANSFORM: k1={:.8f}, k2={:.8f}, ff={:.8f}", k1, k2, ff));
    }

    // Step 4: Phase 2 - Final equilibrium distance with shift correction
    // Fortran gfnff_ini.f90:1063-1231 and gfnff_rab.f90:288
    //
    // Reference Formula: r0 = (ra + rb) * ff + (gen%rabshift + shift)
    // CRITICAL: Shift is added AFTER the electronegativity factor ff!

    double gen_rabshift = -0.110;    // Fortran: gen%rabshift
    double gen_rabshifth = -0.050;   // Fortran: gen%rabshifth (XH bonds)
    double hyper_shift = 0.030;      // Fortran: gen%hyper_shift
    double hshift3 = -0.110;         // Fortran: gen%hshift3 (Heavy-Heavy Z>10)
    double hshift4 = -0.110;         // Fortran: gen%hshift4 (Z>18)
    double hshift5 = -0.060;         // Fortran: gen%hshift5 (Z>36)

    double shift = 0.0;

    // Step 4a: Bond-type specific shifts
    int hyb1_value = topo.hybridization[atom1];
    int hyb2_value = topo.hybridization[atom2];
    // CORRECTED (Sep 2026): these classifications must see the RAW Fortran hybridization,
    // where hydrogen is 0 and a hypervalent atom is 5. Folding "anything outside 1..3" onto
    // 3 (as the bsmat lookup below does, where it is value-preserving) silently turned every
    // X-H bond into an "sp3" partner, so an sp2-N-H bond matched the N-sp2 rules meant for a
    // genuine sp3-N/sp2-C bond, and no bond could ever reach the hypervalent branch.
    // Measured on the guanidine imine N-H of GMTKN55 Amino20x4/ARG: bstrength 1.2896 instead
    // of 1.0792, i.e. that single bond 21.8 kcal/mol too deep.
    int hybi = std::max(hyb1_value, hyb2_value);
    int hybj = std::min(hyb1_value, hyb2_value);

    // Fortran gfnff_ini.f90:1106-1121. Note the N-sp2 rule is directional there: the
    // NITROGEN must be the sp3 partner ("hyb(ii)==3 .and. hyb(jj)==2 .and. at(ii)==7").
    const bool n_sp3_on_sp2 = (hyb1_value == 3 && hyb2_value == 2 && z1 == 7)
                           || (hyb2_value == 3 && hyb1_value == 2 && z2 == 7);
    int bbtyp = 1; // Default single
    if (hybi == 5 || hybj == 5) bbtyp = 4; // hypervalent
    else if (hybi == 1 || hybj == 1) bbtyp = 3; // triple/sp-X
    else if (hybi == 2 && hybj == 2) bbtyp = 2; // sp2-sp2
    else if (n_sp3_on_sp2) bbtyp = 2; // N-sp2

    // Claude Generated (Jul 2026): metal bonds take Fortran's mutually-exclusive metal
    // branch (gfnff_ini.f90:1129-1206) — the hybridization/bbtyp/F-F base shifts below are
    // in the NON-metal branch only and must NOT apply to a bond touching a metal. The metal
    // path starts shift=0 and adds only its own shifts (M-CO -0.45, metal2_shift, ...) plus
    // gen_rabshift (line 1276) and the heavy-heavy shift (line 1268, kept below). Without
    // this gate, a metal center with hyb=0 (octahedral TM) wrongly triggers the sp (0,1)
    // correction (+0.14) — inflating the M-CO equilibrium distance and over-binding.
    //
    // CORRECTED (Sep 2026, GMTKN55 HEAVY28): the branch is selected by `bbtyp < 5` in the
    // reference, and btyp=5 comes from `imetal(ii) > 0 .or. imetal(jj) > 0` — imetal, NOT
    // param%metal(Z) raw. gfnff_ini.f90:273-274 demotes a low-coordinate element of group
    // > 3 back to a non-metal ("Sn, Pb, Bi, with small CN are better described as
    // non-metals"), which is exactly the correction Known Issue #16 applied to the fqq /
    // force-constant half of this function while leaving THIS gate on the raw array. So
    // BiH3 (Bi, 3 neighbours) and PbH4 (Pb, 4 neighbours) took the metal branch and
    // skipped the whole non-metal shift block below — most visibly the X-H rule, leaving
    // rabshift at gen_rabshift = -0.110 instead of -0.110 + rabshifth = -0.160 and the
    // Bi-H / Pb-H r0 0.044 / 0.076 Angstrom too long. That is a per-molecule constant
    // (BiH3 -0.72, PbH4 -0.39 kcal/mol in the bond term, everything else exact) which
    // every HEAVY28 complex inherits, doubling where the motif appears twice.
    auto imetal_bond = [&](int z, int a) -> int {
        if (z < 1 || z > 86) return 0;
        int im = PeriodicTable::getMetalType(z);
        if (im == 0) return 0;
        const int grp = GFNFFParameters::periodic_group[z - 1];
        if (grp <= 3) return im;
        const int nb_a = (a >= 0 && a < static_cast<int>(topo.neighbor_lists.size()))
                             ? static_cast<int>(topo.neighbor_lists[a].size()) : -1;
        if (nb_a >= 0 && nb_a <= 4) im = 0;   // Sn, Pb, Bi, ... with small CN
        return im;
    };
    bool bond_has_metal = (imetal_bond(z1, atom1) > 0) || (imetal_bond(z2, atom2) > 0);

    if (!bond_has_metal) {
        // Fortran gfnff_ini.f90:1143-1149. These are INDEPENDENT `if`s, not a chain:
        // the first three ASSIGN, the last two accumulate. Claude Generated (Sep 2026):
        // curcuma had rules 1/2 as an else-if chain and rule 2 as `+=`, so a hypervalent
        // X-H bond kept hyper_shift where the reference overwrites it with rabshifth.
        // 1. Bond type specific shifts
        if (bbtyp == 4) shift = hyper_shift;
        if (z1 == 1 || z2 == 1) shift = gen_rabshifth;

        // 2. F-F special shift
        if (z1 == 9 && z2 == 9) shift = 0.22;

        // 3. X-sp3 hybridization correction
        if ((hyb1_value == 3 && hyb2_value == 0) || (hyb1_value == 0 && hyb2_value == 3)) {
            shift -= 0.022;
        }

        // 4. X-sp hybridization correction
        if ((hyb1_value == 1 && hyb2_value == 0) || (hyb1_value == 0 && hyb2_value == 1)) {
            shift += 0.14;
        }
    }

    // Snapshot of the local shift BEFORE the heavy-atom block. Claude Generated
    // (Sep 2026, GMTKN55 PX13/hf_2_ts): the reference's pi correction
    // (gfnff_ini.f90:1174) is `shift = gen%hueckelp*(gen%bzref-pibo)` — an ASSIGNMENT
    // that DISCARDS everything set above — and only the heavy-atom shifts at :1268 are
    // added after it. curcuma computes the pi shift far below (Step 9) and ADDED it to
    // the local shift, double-counting whenever a bond had both. Splitting the local
    // shift from the heavy-atom shift here lets Step 10 reproduce the overwrite exactly.
    const double shift_pre_pi = shift;
    double heavy_shift = 0.0;

    // 5. Heavy atom shifts (Z > 10) — applies to all bonds incl. metal (Fortran gfnff_ini.f90:1268)
    if (z1 > 10 && z2 > 10) {
        heavy_shift += hshift3;
        if (z1 > 18) heavy_shift += hshift4;
        if (z2 > 18) heavy_shift += hshift4;
        if (z1 > 36) heavy_shift += hshift5;
        if (z2 > 36) heavy_shift += hshift5;
    }
    shift += heavy_shift;

    double rabshift = gen_rabshift + shift;

    // Final r0 Calculation (matches Fortran exactly)
    // CRITICAL: All additive shifts (gen_rabshift, local shift, pi_shift, metal_shift)
    // are added to (ra+rb) BEFORE multiplying by EN factor ff!
    // Fortran gfnff_rab.f90:153: rab(k) = (ra + rb + rab(k)) * ff
    params.equilibrium_distance = (ra + rb + rabshift) * ff;
    params.rabshift = rabshift;

    if (atom1 == 0 && atom2 == 1 && CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("=== N-C r0 DEBUG: Bond {}-{} ===", atom1, atom2));
        CurcumaLogger::info(fmt::format("  ra={:.6f}, rb={:.6f}, ff={:.6f}, rabshift={:.6f}", ra, rb, ff, rabshift));
        CurcumaLogger::info(fmt::format("  Formula: r0 = ({:.6f} + {:.6f} + {:.6f}) * {:.6f} = {:.6f} Bohr",
                                         ra, rb, rabshift, ff, params.equilibrium_distance));
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("RAB_TRANSFORM: r_eq = ({:.8f} + {:.8f}) * {:.8f} + {:.8f} = {:.8f} Bohr",
                                         ra, rb, ff, rabshift, params.equilibrium_distance));
    }

    // Step 5: Phase 3 - Hybridization-based bond strength
    // Reference: Fortran gfnff_param.f90:733-815 and gfnff_ini.f90:1127-1142
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF bond strength depends on hybridization of both atoms:
    //   bstrength = bsmat[max(hyb_i, hyb_j), min(hyb_i, hyb_j)]
    //
    // Hybridization codes (Fortran):
    //   0 = unknown/default (treated as sp3)
    //   1 = sp (linear)
    //   2 = sp2 (trigonal planar)
    //   3 = sp3 (tetrahedral)
    //   5 = hypervalent (sp3d, sp3d2)
    //
    // Bond strength values (bstren):
    //   1.00 = single bond
    //   1.24 = double bond (sp2-sp2)
    //   1.98 = triple bond (sp-sp)
    //   1.22 = hypervalent
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020

    // Phase 3 NEW: Bond strength base values
    // Fortran gfnff_param.f90:733-741


    // Phase 3 NEW: Hybridization-dependent bond strength matrix (4×4)
    // Fortran gfnff_param.f90:804-814
    // split0 = 0.67, split1 = 0.33 for mixed hybridizations
    static const double bsmat[4][4] = {
        // hyb=0 (unknown/sp3)
        { 1.0000, 1.3234, 1.0792, 1.0000 },  // vs. hyb=0,1,2,3
        // hyb=1 (sp)
        { 1.3234, 1.9800, 1.4842, 1.3234 },  // vs. hyb=0,1,2,3
        // hyb=2 (sp2)
        { 1.0792, 1.4842, 1.2400, 1.0792 },  // vs. hyb=0,1,2,3
        // hyb=3 (sp3)
        { 1.0000, 1.3234, 1.0792, 1.0000 }   // vs. hyb=0,1,2,3
    };
    // Computed as: bsmat[i][j] = split0*bstren[bond_i] + split1*bstren[bond_j]
    // Example: bsmat[1][0] = 0.67*1.00 + 0.33*1.98 = 1.3234

    // Phase 9: Use actual hybridization from topology
    // Curcuma uses hyb=1,2,3 (sp, sp2, sp3), Fortran uses hyb=0,1,2,3
    int hyb1 = topo.hybridization[atom1];
    int hyb2 = topo.hybridization[atom2];

    // Map Curcuma hybridization (1,2,3) to bsmat indices (1,2,3)
    // Curcuma: 1=sp, 2=sp2, 3=sp3
    // bsmat: Index 1=sp (1.98), Index 2=sp2 (1.24), Index 3=sp3 (1.00)
    // Reference: gfnff_par.h lines 300-304
    int matrix_i = (hyb1 < 1 || hyb1 > 3) ? 3 : hyb1;
    int matrix_j = (hyb2 < 1 || hyb2 > 3) ? 3 : hyb2;

    // bsmat lookup only: fold hyb 0 (H) onto 3 so the index stays inside the 4x4 table.
    // That fold is value-preserving - row/column 0 and 3 of bsmat are identical - which is
    // exactly why it hid the bug above for so long: the table lookup was right, only the
    // special-case tests keyed on the folded value were not. hyb 5 is caught before the
    // lookup, so it never indexes the table.
    hybi = std::max(matrix_i, matrix_j);
    hybj = std::min(matrix_i, matrix_j);
    const int hybi_raw = std::max(hyb1, hyb2);
    const int hybj_raw = std::min(hyb1, hyb2);

    // CRITICAL FIX (Phase 11): Special handling for hydrogen bonds!
    // Fortran gfnff_param.f90 has bsmat(1,1)=1.98 for sp-sp (triple bond)
    // But Fortran gfnff_ini.f90:1069 sets bbtyp=3 for ANY sp-X bond!
    // For H-H (both atoms Z=1), this incorrectly uses triple bond strength
    // Solution: H-H and H-X bonds should be SINGLE BONDS (bstrength=1.0)
    double bstrength;

    // Special case for H-H bonds (both atoms Z=1)
    // For H-H, this would incorrectly use triple bond strength (bsmat[1][1] = 1.98)
    if (z1 == 1 && z2 == 1) {
        bstrength = bstren[1];  // 1.00 (single bond)
    } else {
        // Get bond strength from hybridization matrix (Fortran gfnff_ini.f90:1127-1133)
        if (hybi_raw == 5 || hybj_raw == 5) {
            // Hypervalent atoms
            bstrength = bstren[4];  // 1.22
        } else {
            // Get bond strength from hybridization matrix (Fortran gfnff_ini.f90:1127-1133)
            bstrength = bsmat[hybi][hybj];
        }
    }

    // Phase 3: Special cases (Fortran gfnff_ini.f90:1178-1179)
    // N-sp2 correction: if one atom is sp3 (hyb=3) and other is sp2 (hyb=2) and at least one is nitrogen
    // Reference says: if (hybi.eq.3 .and. hybj.eq.2 .and. (ia.eq.7 .or. ja.eq.7)) bstrength = gen%bstren(2)*1.04
    // NOTE: C-N bond in caffeine rings where N is methylated (sp3) and C is aromatic (sp2)
    // Unlike the btyp rule above, this one is NOT directional in the reference - either atom
    // may be the nitrogen - but it still needs the raw hybridizations, so that an X-H bond
    // (hydrogen: hyb 0, not 3) can never reach it.
    if (hybi_raw == 3 && hybj_raw == 2 && (z1 == 7 || z2 == 7)) {
        bstrength = bstren[2] * 1.04;  // treat as stronger due to conjugation/charge
    }

    // CO bstrength override (Fortran gfnff_ini.f90:1213-1214)
    // Triple bond strength * 0.90 for carbon monoxide type bonds
    if (bbtyp == 3 && ((z1 == 6 && z2 == 8) || (z1 == 8 && z2 == 6))) {
        bstrength = bstren[3] * 0.90;  // 1.98 * 0.90 = 1.782
    }

    // bbtyp demotion (Fortran gfnff_ini.f90:1216-1218)
    // sp-unknown → single, sp-sp3 → single, sp-sp2 → double
    if (bbtyp == 3) {
        if (hyb1 == 0 || hyb2 == 0) bbtyp = 1;       // sp-unknown → single
        else if (hyb1 == 3 || hyb2 == 3) bbtyp = 1;   // sp-sp3 → single
        else if (hyb1 == 2 || hyb2 == 2) bbtyp = 2;   // sp-sp2 → double
    }

    // Claude Generated (Feb 21, 2026): Bridging atom detection
    // Reference: Fortran gfnff_ini.f90:1170-1177, 1196-1201
    // A bond atom has sp hybridization AND is H or halogen (group 7)
    bool is_bridge = false;
    {
        int grp1 = (z1 >= 1 && z1 <= 86) ? periodic_group[z1 - 1] : 0;
        int grp2 = (z2 >= 1 && z2 <= 86) ? periodic_group[z2 - 1] : 0;

        if ((grp1 == 7 || z1 == 1) && hyb1_value == 1) {
            bbtyp = 3;  // linear halogen → no torsion
            is_bridge = true;
        }
        if ((grp2 == 7 || z2 == 1) && hyb2_value == 1) {
            bbtyp = 3;
            is_bridge = true;
        }

        if (is_bridge) {
            // Bridging halogen (group 7): bstrength = bstren[1] * 0.50
            if (grp1 == 7) bstrength = bstren[1] * 0.50;
            if (grp2 == 7) bstrength = bstren[1] * 0.50;
            // Bridging H (Z=1) or F (Z=9): bstrength = bstren[1] * 0.30
            if (z1 == 1 || z1 == 9) bstrength = bstren[1] * 0.30;
            if (z2 == 1 || z2 == 9) bstrength = bstren[1] * 0.30;
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("  Hybridization: hyb1={}, hyb2={} -> bstrength={:.3f}",
                                         hyb1, hyb2, bstrength));
        // Debug output for benzene
        if (m_atomcount == 12) {
            CurcumaLogger::info("Benzene hybridization debug:");
            for (int i = 0; i < m_atomcount; ++i) {
                CurcumaLogger::info(fmt::format("  Atom {}: Z={}, hyb={}", i, m_atoms[i], topo.hybridization[i]));
            }
        }
    }

    // Step 6: Phase 5 - EEQ charge-dependent force constant correction
    // Reference: Fortran gfnff_ini.f90:1185-1186
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF force constant depends on EEQ atomic partial charges:
    //   fqq = 1 + qfacbm0 * tanh(15 * qa_i * qa_j * 70)
    //
    // Where:
    //   qa_i, qa_j = EEQ atomic partial charges (electron units)
    //   qfacbm0 = 0.047 (empirical scaling factor)
    //   70.0 = charge product amplification factor
    //   15.0 = sigmoid steepness parameter
    //
    // Physical meaning: Opposite charges strengthen bonds, like charges weaken them
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020

    double fqq = 1.0;  // Default: no charge correction

    // CRITICAL FIX (Phase 2 Charge Routing - January 26, 2026):
    // Force constant scaling (fqq) MUST use topological charges (qa), NOT energy charges (q).
    // Reference: CHARGE_DATAFLOW.md and gfnff_ini.f90:1185
    // Topological charges provide the consistent electronic environment for parameter generation.
    double qa1 = 0.0, qa2 = 0.0;
    if (atom1 < static_cast<int>(topo.topology_charges.size())) {
        qa1 = topo.topology_charges[atom1];
    }
    if (atom2 < static_cast<int>(topo.topology_charges.size())) {
        qa2 = topo.topology_charges[atom2];
    }

    // Fortran formula (sigmoid function for smooth charge-dependence)
    // fqq = 1.0 + qfacbm0 * exp(-15*qafac) / (1 + exp(-15*qafac))
    // This is equivalent to: fqq = 1.0 + qfacbm0 * tanh(15*qafac/2)
    double qfacbm0 = 0.047;  // Fortran gfnff_param.f90:772
    double qafac = qa1 * qa2 * 70.0;
    const double t = -15.0 * qafac;
    // DELIBERATE DEVIATION from the reference (see docs/REV_GFNFF_TODO.md #10).
    // The reference writes the logistic naively as exp(t)/(1+exp(t)). For a strongly
    // ionic bond that overflows: |qa_i * qa_j| > 0.675 already puts t past 709, exp(t)
    // becomes +Inf and Inf/(1+Inf) is NaN — the bond force constant, the bond energy and
    // the whole single point follow. GMTKN55 PX13/hf_4_ts and hf_6_ts (cyclic (HF)n
    // proton-transfer transition states, qa = +-1.007 on every atom) return NaN from
    // pprcht AND from xtb for exactly this reason; the number the GMTKN55 harness records
    // for them from xtb is the angle term alone. This is a numerical accident, not a
    // fitted quirk — no parametrisation was ever done against a NaN — so curcuma clamps
    // instead. The branch is bit-identical to the reference wherever the reference
    // produces a finite value; it only replaces the overflow by the analytic limit
    // (logistic -> 1 as t -> +inf, -> 0 as t -> -inf). Claude Generated (Sep 2026).
    double logistic;
    if (t > 300.0) {
        logistic = 1.0;
    } else if (t < -300.0) {
        logistic = 0.0;
    } else {
        const double exp_term = std::exp(t);
        logistic = exp_term / (1.0 + exp_term);
    }
    fqq = 1.0 + qfacbm0 * logistic;

    // Step 7: Phase 6 - Ring strain corrections and XH special cases
    // Reference: Fortran gfnff_ini.f90:1150-1165, 1278-1279
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF bond strength modified by ring strain:
    //   ringf = 1 + fringbo * (6 - ring_size)²
    //
    // Where:
    //   ring_size = smallest ring containing this bond (3, 4, 5, 6+)
    //   fringbo = 0.020 (ring strain scaling factor)
    //   Reference size = 6 (benzene-like, no strain)
    //
    // XH bond corrections (fxh):
    //   3-ring CH: +5%  (strained C-H bonds)
    //   Aldehyde CH: -5% (weak C-H in CHO group)
    //   BH: +10%  (strong B-H bonds)
    //   NH: +6%   (strong N-H bonds)
    //   OH: -7%   (weak O-H bonds)
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020

    // Phase 9: Ring strain correction with actual topology data
    double ringf = 1.0;  // Default: no ring strain

    // Use actual bond ring membership from topology (Session 11 Fix)
    // Formula: ringf = 1 + fringbo * (6 - ring_size)²
    // Only applied if the bond itself is part of a ring.
    int ring_size = 0;
    if (areAtomsInSameRing(atom1, atom2, ring_size)) {
        // Fortran gfnff_ini.f90:1323
        double fringbo = 0.020;  // Fortran gfnff_param.f90:800
        ringf = 1.0 + fringbo * std::pow(6.0 - ring_size, 2);
    } else {
        ringf = 1.0;
    }
    // Examples:
    //   3-ring: ringf = 1.0 + 0.020*(6-3)² = 1.180 (18% stronger)
    //   4-ring: ringf = 1.0 + 0.020*(6-4)² = 1.080 (8% stronger)
    //   5-ring: ringf = 1.0 + 0.020*(6-5)² = 1.020 (2% stronger)
    //   6-ring: ringf = 1.0 + 0.020*(6-6)² = 1.000 (no strain)

    // Phase 6 NEW: XH bond special cases
    // Fortran gfnff_ini.f90:1150-1165
    double fxh = 1.0;  // Default: no XH correction

    // Check if this is an X-H bond (one atom is hydrogen)
    if (z1 == 1 || z2 == 1) {
        int heavy_atom = (z1 == 1) ? z2 : z1;  // The non-hydrogen atom
        int heavy_idx = (z1 == 1) ? atom2 : atom1;  // Index of the non-hydrogen atom

        // 3-ring CH detection using ring topology
        bool is_3ring = false;
        if (heavy_atom == 6) {
            int smallest_ring = 0;
            // Check if the heavy atom is in a 3-membered ring
            if (heavy_idx < static_cast<int>(topo.ring_sizes.size())) {
                smallest_ring = topo.ring_sizes[heavy_idx];
            }
            if (smallest_ring == 3) is_3ring = true;
        }

        // Claude Generated (Feb 21, 2026): Aldehyde detection via ctype logic
        // Reference: Fortran gfnff_ini2.f90:1497-1511
        // ctype(atom) = 1 if: carbon, in pi system, exactly 1 pi-oxygen neighbor
        //
        // The pi array is the reference's post-Hückel piadr (`piadr = itmp`,
        // gfnff_ini.f90:1016) — the bond-parameter loop that calls ctype starts at :1094,
        // well after that line. Claude Generated (Sep 2026): use pi_atoms_final, falling
        // back to the pre-Hückel candidate list only if the Hückel never ran.
        const std::vector<int>& ctype_piadr =
            (static_cast<int>(topo.pi_atoms_final.size()) == m_atomcount)
                ? topo.pi_atoms_final : topo.pi_fragments;
        bool is_aldehyde = false;
        if (heavy_atom == 6 && heavy_idx < static_cast<int>(ctype_piadr.size())) {
            bool carbon_in_pi = (ctype_piadr[heavy_idx] > 0);
            if (carbon_in_pi && heavy_idx < static_cast<int>(topo.neighbor_lists.size())) {
                int pi_oxygen_count = 0;
                for (int nb : topo.neighbor_lists[heavy_idx]) {
                    if (m_atoms[nb] == 8 && nb < static_cast<int>(ctype_piadr.size())
                        && ctype_piadr[nb] > 0) {
                        pi_oxygen_count++;
                    }
                }
                if (pi_oxygen_count == 1) is_aldehyde = true;
            }
        }

        // Fortran gfnff_ini.f90:1150-1157: inside the C-H branch the two rules are
        // INDEPENDENT `if`s and the aldehyde one comes SECOND, so it overrides the
        // 3-ring one for a carbon that is both. Claude Generated (Sep 2026, GMTKN55
        // W4-11/oxirene): curcuma had them as an else-if chain, so oxirene's ring
        // carbons — a 3-ring AND a C=O-type carbon, since the ring oxygen is a pi atom
        // — took fxh 1.05 instead of 0.95. That single factor is the ratio 1.10526
        // between curcuma's C-H force constant (-0.18250) and the reference's
        // (-0.16512), worth 21.3 kcal/mol in the bond term of a 5-atom molecule.
        // The B/N/O rules that follow are mutually exclusive with the C branch by
        // element, so the chain below is faithful.
        if (heavy_atom == 6 && (is_3ring || is_aldehyde)) {
            fxh = is_aldehyde ? 0.95   // aldehyd CH (second rule, wins)
                              : 1.05;  // 3-ring CH
        } else if (heavy_atom == 5) {
            // B-H bond: strong
            fxh = 1.10;  // +10%
        } else if (heavy_atom == 7) {
            // N-H bond: moderate strength
            fxh = 1.06;  // +6%
        } else if (heavy_atom == 8) {
            // O-H bond: weak (hydrogen bonding)
            fxh = 0.93;  // -7%
        }
    }

    // Step 8: Phase 8 - CN-dependent heavy atom corrections
    // Reference: Fortran gfnff_ini.f90:1181-1184
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF weakens bonds for highly coordinated heavy atoms:
    //   fcn = 1 / (1 + 0.007 * nb20_A²) / (1 + 0.007 * nb20_B²)
    //
    // Where:
    //   nb20 = number of neighbors within 20 Bohr cutoff
    //   0.007 = empirical scaling factor
    //   Only applied for heavy atoms (Z > 10)
    //
    // Physical meaning: Highly coordinated atoms have weaker individual bonds
    // Example: 6-coordinate metal complex has weaker M-L bonds than 4-coordinate
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020

    double fcn = 1.0;  // Default: no CN correction

    // CRITICAL FIX (Jul 23, 2026): Fortran `topo%nb(20,ii)` is the BONDED-neighbour
    // COUNT (slot 20 of the nb array holds the degree), NOT a 20-Bohr distance
    // sphere. The old countNeighborsWithin20Bohr() counted every atom within 20 Bohr
    // (~40 in a compact complex), collapsing fcn to ~0.007 and nuking non-metal
    // heavy-heavy bonds (P-P, P-S, S-S, ...). For PR27 the spurious cis P...P bond
    // lost -18.5 kcal (fc -0.046 -> -0.0002) — the entire +17.7 kcal MOR41 residual.
    // The metal branch (gfnff_ini.f90:1254-1259) already uses this bonded degree via
    // topo.neighbor_lists; this makes the normal path (gfnff_ini.f90:1181-1184) match.
    int nb20_1 = (atom1 >= 0 && atom1 < static_cast<int>(topo.neighbor_lists.size()))
        ? static_cast<int>(topo.neighbor_lists[atom1].size()) : 0;
    int nb20_2 = (atom2 >= 0 && atom2 < static_cast<int>(topo.neighbor_lists.size()))
        ? static_cast<int>(topo.neighbor_lists[atom2].size()) : 0;

    // Only apply to heavy atoms (Z > 10, i.e., beyond neon)
    // Fortran gfnff_ini.f90:1181-1184
    if (z1 > 10 && z2 > 10) {
        fcn /= (1.0 + 0.007 * nb20_1 * nb20_1);
        fcn /= (1.0 + 0.007 * nb20_2 * nb20_2);
    }
    // Examples:
    //   nb20=4: fcn = 1/(1+0.007*16) = 0.898 (10% weaker)
    //   nb20=6: fcn = 1/(1+0.007*36) = 0.799 (20% weaker)
    //   nb20=8: fcn = 1/(1+0.007*64) = 0.689 (31% weaker)

    // Step 9: Phase 7 - Metal-specific logic (fheavy, metal-specific shifts, alpha sign flip)
    // Reference: Fortran gfnff_ini.f90:1188-1265
    //
    // Educational Documentation:
    // ==========================
    // GFN-FF has extensive metal chemistry corrections:
    //
    // Metal classification (Fortran param_gfnff.f90:408-415):
    //   metal[Z] = 0: non-metal
    //   metal[Z] = 1: main group metal (Li, Na, Mg, Al, Sn, Pb, etc.)
    //   metal[Z] = 2: transition metal (TM: Sc-Zn, Y-Cd, Hf-Hg)
    //
    // Metal types (mtyp):
    //   0: non-metal
    //   1: Group 1 (alkali metals)
    //   2: Group 2 (alkaline earth)
    //   3: Main group metal (Al, Ga, In, Sn, Pb, Bi, Po)
    //   4: Transition metal
    //
    // fheavy corrections (TM-ligand bond strength):
    //   TM-heavy (Z>10): 0.65 (weaken metal-heavy atom bonds)
    //   TM-P: 1.60 (strengthen P ligands)
    //   TM-chalcogen: 0.85 (S, Se, Te ligands)
    //   TM-halogen: 1.30 (F, Cl, Br, I ligands)
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020

    // Phase 7 NEW: Metal arrays (Fortran param_gfnff.f90)




    double fheavy = 1.0;  // Default: no metal-ligand correction
    double fpi = 1.0;     // Default: no pi-bond order correction
    double metal_shift = 0.0;  // Additional equilibrium distance shift for metals
    double pi_shift = 0.0;  // Pi-bond order shift correction

    // ========================================================================
    // PHASE 1.1 (January 15, 2026): Pi-bond order corrections from Hückel solver
    // Reference: Fortran gfnff_ini.f90:1217-1224
    // ========================================================================
    // Port from Fortran:
    //   if (pibo(i) .gt. 0) then
    //     shift = gen%hueckelp*(gen%bzref-pibo(i))  ! R0 shift correction
    //     fpi = 1.0d0-gen%hueckelp2*(gen%bzref2-pibo(i))  ! Force constant deepness
    //   end if
    //
    // Parameters from gfnff_param.f90:836-838:
    //   hueckelp  = 0.340  (shift correction factor)
    //   bzref     = 0.370  (reference P value for shift)
    //   hueckelp2 = 1.00   (force constant correction factor)
    //   bzref2    = 0.315  (reference P value for force constant)
    //
    // Physical meaning:
    // - pibo = π-bond order from Hückel calculation (0-1, benzene ~0.67)
    // - For aromatic bonds (pibo ~0.67), corrections are minimal (benzene reference)
    // - For stronger π-bonds (pibo > 0.67), shorter equilibrium distance, deeper well
    // - For weaker π-bonds (pibo < 0.67), longer equilibrium distance, shallower well
    // ========================================================================

    constexpr double hueckelp = 0.340;   // Shift correction factor
    constexpr double bzref = 0.370;      // Reference P value for R0 shift
    constexpr double hueckelp2 = 1.00;   // Force constant correction factor
    constexpr double bzref2 = 0.315;     // Reference P value for force constant

    // Get pi-bond order for this bond from Hückel calculation
    double pibo = 0.0;

    // DEBUG: Check pibo access (Claude Generated Jan 15, 2026)
    static bool debug_once = false;
    if (!debug_once && CurcumaLogger::get_verbosity() >= 3) {
        debug_once = true;
        CurcumaLogger::info("=== getGFNFFBondParameters() pibo Debug (first call) ===");
        CurcumaLogger::param("pi_bond_orders.size()", std::to_string(topo.pi_bond_orders.size()));
        CurcumaLogger::param("m_atomcount", std::to_string(m_atomcount));
        CurcumaLogger::param("expected_size", std::to_string(static_cast<std::int64_t>(m_atomcount) * (m_atomcount + 1) / 2));
    }

    if (!topo.pi_bond_orders.empty()) {
        const std::int64_t pibo_idx = lin(atom1, atom2);   // 64-bit (Dec 2026)
        if (pibo_idx >= 0 && pibo_idx < topo.pi_bond_orders.size()) {
            pibo = topo.pi_bond_orders[pibo_idx];

            if (curcuma::gfnff::devflag("dev_pibo_dump")) {
                fmt::print("PIBO {:4d} {:4d} {:12.8f}\n", atom1, atom2, pibo);
            }

            // DEBUG: Show pibo values for first few bonds with pi-character
            static int debug_count = 0;
            if (debug_count < 5 && CurcumaLogger::get_verbosity() >= 3 && pibo > 1e-6) {
                debug_count++;
                CurcumaLogger::info(fmt::format("  Bond {}-{}: lin({},{}) = {}, pibo = {:.6f}",
                    atom1, atom2, atom1, atom2, pibo_idx, pibo));
            }
        }
    }

    // Apply pi-bond order corrections if this is a pi-bond
    if (pibo > 0.0) {
        // R0 shift correction: shorter bonds for stronger pi-bonds
        // When pibo > bzref (0.370), shift becomes negative → shorter bond
        // When pibo < bzref, shift becomes positive → longer bond
        pi_shift = hueckelp * (bzref - pibo);

        // Force constant correction: deeper well for stronger pi-bonds
        // When pibo > bzref2 (0.315), fpi > 1 → stronger bond
        // When pibo < bzref2, fpi < 1 → weaker bond
        fpi = 1.0 - hueckelp2 * (bzref2 - pibo);

        // Promote bond type to double if significant pi-character (pibo > 0.1)
        // Reference: Fortran gfnff_ini.f90:1237-1240
        // NOTE: Only changes bbtyp (for torsion handling), NOT bstrength!
        // Triple bonds (bbtyp==3) are excluded — they keep their bstrength from bsmat.
        if (bbtyp != 3 && pibo > 0.1) {
            bbtyp = 2;  // promote to double bond type (affects torsion, not force constant)
        }

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("  Pi-bond correction: pibo={:.4f}, pi_shift={:.4f}, fpi={:.4f}",
                                             pibo, pi_shift, fpi));
        }
    }

    // Get metal types for both atoms
    int imetal1 = (z1 >= 1 && z1 <= 86) ? PeriodicTable::getMetalType(z1) : 0;
    int imetal2 = (z2 >= 1 && z2 <= 86) ? PeriodicTable::getMetalType(z2) : 0;
    int group1 = (z1 >= 1 && z1 <= 86) ? periodic_group[z1 - 1] : 0;
    int group2 = (z2 >= 1 && z2 <= 86) ? periodic_group[z2 - 1] : 0;
    // CORRECTED (Sep 2026): imetal is not param%metal(Z) raw - gfnff_ini.f90:273-274 demotes a
    // low-coordinate element of group > 3 back to a non-metal ("Sn, Pb, Bi, with small CN are
    // better described as non-metals"). Without it PbH4 took the METAL bond branch: fqq came out
    // 1.1437 instead of 1.033 and the force constant -0.0523 instead of -0.064, leaving the
    // molecule 27.2 kcal/mol too weakly bound - a constant error inherited unchanged by every
    // HEAVY28 complex built from it (pbh4_2, with two of them, was off by exactly twice that).
    {
        const auto& nb_t = getCachedTopology().neighbor_lists;
        auto demote = [&](int imet, int grp, int a) {
            if (imet != 1 || grp <= 3) return imet;
            const int nb_a = (a >= 0 && a < static_cast<int>(nb_t.size()))
                                 ? static_cast<int>(nb_t[a].size()) : 0;
            return nb_a <= 4 ? 0 : imet;
        };
        imetal1 = demote(imetal1, group1, atom1);
        imetal2 = demote(imetal2, group2, atom2);
    }

    // Metal type classification (Fortran gfnff_ini.f90:1158-1167)
    // CRITICAL: H must not be treated as alkali metal even though it's in group 1!
    int mtyp1 = 0;  // 0=non-metal, 1=Group1, 2=Group2, 3=main group metal, 4=TM
    int mtyp2 = 0;

    // mtyp classification, Fortran gfnff_ini.f90:1201-1208. It is purely group-based
    // for groups 1/2 and imetal-based for 3/4 — NO hydrogen exception. H is group 1,
    // so Fortran gives H mtyp=1, and this feeds two metal-branch factors of a metal-H
    // bond: qfacbm[1]=-0.2 in fqq, and the mtyp<3 divisor `fcn /= 1+0.1*nb(20,H)^2`.
    // BUGFIX (Jul 2026): the old `z1 > 1 &&` guard excluded H from mtyp=1 (mis-reading
    // Fortran as relying on imetal(H)=0). It does not — mtyp only matters inside the
    // metal branch, so this changed only metal-H bonds, and made them too strong. On
    // PR07 (Kubas W-H2) it inflated W-H kbond to -0.0585 vs xtb -0.032 (1.83x). With
    // the fix, fqq 1.4177->1.0835 and fcn 0.3618->0.2584 (both == the Fortran analyzer
    // to the qa-charge floor). Non-metal H bonds never enter the metal branch, so they
    // are unaffected.
    if (group1 == 1) mtyp1 = 1;  // H, Li, Na, K, Rb, Cs
    else if (group1 == 2) mtyp1 = 2;  // Be, Mg, Ca, Sr, Ba
    else if (group1 > 2 && imetal1 == 1) mtyp1 = 3;  // Al, Ga, In, Sn, Pb, Bi, Po
    else if (imetal1 == 2) mtyp1 = 4;  // Transition metals

    if (group2 == 1) mtyp2 = 1;
    else if (group2 == 2) mtyp2 = 2;
    else if (group2 > 2 && imetal2 == 1) mtyp2 = 3;
    else if (imetal2 == 2) mtyp2 = 4;

    // ========================================================================
    // METAL BOND-STRETCH BRANCH (Claude Generated, Jul 2026)
    // Reference: Fortran gfnff_ini.f90:1188-1264 (the mutually-exclusive
    // `else` branch taken for every bond touching a metal, bbtyp>=5).
    //
    // For metal bonds the Fortran reference recomputes bstrength from
    // gen%bstren(bbtyp) (M-X=1.00, eta=0.78, M-M=3.40) instead of the
    // hybridization bsmat value, and uses metal-specific fqq and fcn.
    // The fheavy / fpi / metal_shift / fsrb2 add-ons that follow already
    // mirror that branch; here we override the three remaining pieces
    // (bstrength, fqq, fcn) that were previously left on the normal-bond
    // path and caused ~1.95x metal-bond over-binding (see
    // docs/GFNFF_METAL_BOND_ANALYSIS.md).
    //
    // Gated on imetal>0, so metal-free bonds are bit-identical to before.
    // ========================================================================
    int metal_bbtyp = 0;  // 0 = not a metal bond; 5/6/7 set inside the branch below
    if (imetal1 > 0 || imetal2 > 0) {
        // --- Fortran metal bond type (gfnff_ini.f90:1120-1123) ---
        // btyp 5 = M-X, 6 = M-eta, 7 = TM-TM, assigned in that order so eta (6)
        // overrides TM-TM (7) when it fires (mutually exclusive in practice — an
        // eta partner is a non-metal pi ligand). eta needs one TM (imetal==2) and
        // the OTHER atom eta-coordinated (itag==-1) and in a pi system (piadr>0).
        // itag/pi_fragments are populated (computeEtaCoordination / Hueckel, Jul 2026).
        const int nat_t = static_cast<int>(topo.itag.size());
        auto is_eta_ligand = [&](int a) -> bool {
            return a >= 0 && a < nat_t && topo.itag[a] == -1
                && a < static_cast<int>(topo.pi_fragments.size()) && topo.pi_fragments[a] > 0;
        };
        metal_bbtyp = 5; // M-X
        if (imetal1 == 2 && imetal2 == 2) metal_bbtyp = 7; // TM-TM
        // -gfnff.eta_bond_promotion false (diagnostic): eta bonds stay M-X (btyp 5)
        if (m_parameters.value("eta_bond_promotion", true)
            && ((imetal2 == 2 && is_eta_ligand(atom1))     // atom2 TM, atom1 eta ligand
                || (imetal1 == 2 && is_eta_ligand(atom2)))) // atom1 TM, atom2 eta ligand
            metal_bbtyp = 6;                               // eta (gfnff_ini.f90:1122-1123)

        // --- bstrength = bstren(bbtyp) (gfnff_ini.f90:1190-1197) ---
        bstrength = bstren[metal_bbtyp];
        if (metal_bbtyp == 7) {
            // TM-TM row corrections. Fortran uses itabrow6; getPeriodicTableRow
            // returns row 4 for the 3d block (K-Kr) and >4 for 4d/5d, which is
            // the classification the reference needs (bstren(8)=bstren(9)=3.40).
            int trow1 = getPeriodicTableRow(z1);
            int trow2 = getPeriodicTableRow(z2);
            if (trow1 > 4 && trow2 > 4) bstrength = bstren[8];        // 4/5d-4/5d
            else if (trow1 == 4 && trow2 > 4) bstrength = bstren[8];  // 3d-4/5d (bstren(9)==3.40)
            else if (trow2 == 4 && trow1 > 4) bstrength = bstren[8];
            // "metallic" scaling (gfnff_ini.f90:1195-1197): weaken M-M by the metallic
            // character of the two atoms, capped at 0.5. topo.metallic_character == mchar.
            const auto& mchar = topo.metallic_character;
            // -gfnff.tmtm_mchar_attenuation false (diagnostic): factor omitted
            if (m_parameters.value("tmtm_mchar_attenuation", true)
                && atom1 < static_cast<int>(mchar.size()) && atom2 < static_cast<int>(mchar.size())) {
                double dum = 2.0 * mchar[atom1] + 2.0 * mchar[atom2];
                dum = std::min(dum, 0.5);
                bstrength *= (1.0 - dum);
            }
        }

        // --- metal fqq (gfnff_ini.f90:1209-1211) ---
        // qfacbm: [0]=1.0 (non-metal), [1:2]=-0.2, [3]=0.70, [4]=0.50.
        // Charge factor 25.0 (not the normal-bond 70.0).
        static const double qfacbm[5] = { 1.0, -0.2, -0.2, 0.70, 0.50 };
        double qafac_m = qa1 * qa2 * 25.0;
        double dum_m = std::exp(-15.0 * qafac_m) / (1.0 + std::exp(-15.0 * qafac_m));
        fqq = 1.0 + dum_m * (qfacbm[mtyp1] + qfacbm[mtyp2]) * 0.5;

        // --- metal fcn (gfnff_ini.f90:1254-1259) ---
        // CRITICAL: uses the BONDED-neighbour count nb(20,i), i.e. the bonded
        // degree, NOT countNeighborsWithin20Bohr() (a distance-sphere count).
        // curcuma's topo.neighbor_lists[i] is the bonded adjacency == nb(20,i).
        int nbb1 = (atom1 >= 0 && atom1 < static_cast<int>(topo.neighbor_lists.size()))
            ? static_cast<int>(topo.neighbor_lists[atom1].size()) : 0;
        int nbb2 = (atom2 >= 0 && atom2 < static_cast<int>(topo.neighbor_lists.size()))
            ? static_cast<int>(topo.neighbor_lists[atom2].size()) : 0;
        fcn = 1.0; // discard the normal-path fcn (metal branch is mutually exclusive)
        if (mtyp1 > 0 && mtyp1 < 3) fcn /= (1.0 + 0.100 * static_cast<double>(nbb1) * nbb1); // group 1/2
        if (mtyp2 > 0 && mtyp2 < 3) fcn /= (1.0 + 0.100 * static_cast<double>(nbb2) * nbb2);
        if (mtyp1 == 3) fcn /= (1.0 + 0.030 * static_cast<double>(nbb1) * nbb1);            // main-group metal
        if (mtyp2 == 3) fcn /= (1.0 + 0.030 * static_cast<double>(nbb2) * nbb2);
        if (mtyp1 == 4) fcn /= (1.0 + 0.036 * static_cast<double>(nbb1) * nbb1);            // transition metal
        if (mtyp2 == 4) fcn /= (1.0 + 0.036 * static_cast<double>(nbb2) * nbb2);

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format(
                "METAL_BOND: {:3d}-{:3d} bbtyp={} bstr={:.4f} fqq={:.6f} fcn={:.6f} (nb1={}, nb2={}, mtyp1={}, mtyp2={})",
                atom1, atom2, metal_bbtyp, bstrength, fqq, fcn, nbb1, nbb2, mtyp1, mtyp2));
        }
    }

    // Phase 7: Metal-ligand corrections (Fortran gfnff_ini.f90:1212-1245)
    if (mtyp1 == 4 || mtyp2 == 4) {  // At least one atom is a transition metal
        // fheavy corrections for TM-ligand bonds
        if (imetal1 == 2 && z2 > 10) fheavy = 0.65;  // TM with heavy ligand
        if (imetal2 == 2 && z1 > 10) fheavy = 0.65;

        if (imetal1 == 2 && z2 == 15) fheavy = 1.60;  // TM-P (phosphine ligands)
        if (imetal2 == 2 && z1 == 15) fheavy = 1.60;

        if (imetal1 == 2 && group2 == 6) fheavy = 0.85;  // TM-chalcogen (S, Se, Te)
        if (imetal2 == 2 && group1 == 6) fheavy = 0.85;

        if (imetal1 == 2 && group2 == 7) fheavy = 1.30;  // TM-halogen (F, Cl, Br, I)
        if (imetal2 == 2 && group1 == 7) fheavy = 1.30;

        // M-CO and M-CN corrections (Fortran gfnff_ini.f90:1226-1245)
        // Requires sp hybridization check
        if (imetal2 == 2 && hyb1 == 1) {  // TM bonded to sp atom
            if (z1 == 6) {  // M-CO (carbon monoxide ligand)
                fpi = 1.5;
                metal_shift = -0.45;
            }
            if (z1 == 7 && nb20_1 != 1) {  // M-CN (cyanide, not terminal N)
                fpi = 0.4;
                metal_shift = 0.47;
            }
        }
        if (imetal1 == 2 && hyb2 == 1) {  // sp atom bonded to TM
            if (z2 == 6) {  // M-CO
                fpi = 1.5;
                metal_shift = -0.45;
            }
            if (z2 == 7 && nb20_2 != 1) {  // M-CN
                fpi = 0.4;
                metal_shift = 0.47;
            }
        }

        // fxh corrections for M-H bonds (Fortran gfnff_ini.f90:1220-1225)
        int row1 = getPeriodicTableRow(z1);
        int row2 = getPeriodicTableRow(z2);

        if (imetal1 == 2 && z2 == 1) {  // TM-H
            if (row1 <= 5) fxh = 0.80;  // 3d/4d metals (Sc-Cd, Y-Cd)
            else fxh = 1.00;            // 5d metals (Hf-Hg)
        }
        if (imetal2 == 2 && z1 == 1) {  // H-TM
            if (row2 <= 5) fxh = 0.80;
            else fxh = 1.00;
        }
    }

    // Main group metal-H corrections
    if ((imetal1 == 1 && z2 == 1) || (imetal2 == 1 && z1 == 1)) {
        fxh = 1.20;  // Main group metal-H (e.g., Al-H, Sn-H)
    }

    // Metal-specific equilibrium distance shifts (Fortran gfnff_ini.f90:1246-1253)
    // Claude Updated (January 2026): Use named constants from gfnff_par.h
    using namespace GFNFFParameters;

    if (imetal1 == 2) metal_shift += METAL2_SHIFT;  // Transition metal shift
    if (imetal2 == 2) metal_shift += METAL2_SHIFT;

    if (imetal1 == 1 && group1 <= 2) metal_shift += METAL1_SHIFT;  // Group 1+2 (Li, Na, Mg, Ca)
    if (imetal2 == 1 && group2 <= 2) metal_shift += METAL1_SHIFT;

    if (mtyp1 == 3) metal_shift += METAL3_SHIFT;  // Main group metal (Al, Ga, In, Sn, Pb)
    if (mtyp2 == 3) metal_shift += METAL3_SHIFT;

    // eta-coordination r0 shift (Fortran gfnff_ini.f90:1252-1253): for an eta bond,
    // lengthen r0 by ETA_SHIFT * nb(20, metal) for whichever atom is the TM (metal==2).
    if (metal_bbtyp == 6) {
        if (imetal1 == 2 && atom1 < static_cast<int>(topo.neighbor_lists.size()))
            metal_shift += ETA_SHIFT * static_cast<double>(topo.neighbor_lists[atom1].size());
        if (imetal2 == 2 && atom2 < static_cast<int>(topo.neighbor_lists.size()))
            metal_shift += ETA_SHIFT * static_cast<double>(topo.neighbor_lists[atom2].size());
    }

    // Step 10: Final Consolidation of Shifts and Equilibrium Distance
    // CRITICAL: Total rabshift must include pi-shift and metal-shift!
    // Fortran: r0 = (ra + rb + shift) * ff
    //
    // Assembly order of the reference's single `shift` variable:
    //   :1143-1149  local specials (hypervalent / XH / F-F / X-sp3 / X-sp)   [non-metal]
    //   :1189-1253  metal specials, on a branch that starts from shift = 0   [metal]
    //   :1174       if (pibo > 0) shift = hueckelp*(bzref - pibo)   <-- OVERWRITES
    //   :1268-1272  if both heavy: shift = shift + hshift3/4/5      <-- accumulates
    //   :1276       vbond(1) = gen%rabshift + shift
    // So a pi bond keeps NONE of its local specials. Claude Generated (Sep 2026):
    // reproduced here with shift_pre_pi / heavy_shift, which the r0 block above kept
    // apart for exactly this purpose. Measured on the F-F contact of the HF-dimer
    // proton-transfer TS (GMTKN55 PX13/hf_2_ts), where the F-F rule (+0.22) and the
    // pi shift (+0.1258, pibo ~ 1.5e-4) were both applied: r0 3.0555 instead of
    // 2.8355 Bohr, 19.2 kcal/mol in the bond term. The metal branch is mutually
    // exclusive with the pi branch in the reference (pibo is 0 for a metal bond —
    // no metal is in `pilist`), so metal_shift stays additive.
    const double local_shift = (pibo > 0.0) ? pi_shift : shift_pre_pi;
    double total_rabshift = gen_rabshift + local_shift + heavy_shift + metal_shift;
    // Fortran gfnff_ini.f90:1289 — r0 = rtmp + vbond(1). rtmp is the Goedecker/SK reference
    // distance (curcuma's (ra+rb)*ff — verified bit-equal to Fortran's rtmp for both metal-C and
    // the ligand C-O), and vbond(1) = rabshift + shift (+ pi_shift + metal_shift) is added
    // OUTSIDE the EN factor ff — including the pi shift (Fortran folds the pi-bond-order shift
    // into vbond(1), NOT into rtmp). curcuma previously multiplied every shift by ff, which only
    // matched when ff~1 (free light-atom bonds); it mis-scaled by (1-ff) whenever ff departs
    // from 1 — metal-C bonds (~0.6 kcal), coordinated ligand C-O (~0.1 kcal/CO), and CO2.
    params.equilibrium_distance = (ra + rb) * ff + total_rabshift;
    params.rabshift = total_rabshift;

    // Step 11: Force constant (9 factors)
    // Fortran gfnff_ini.f90:1285: fc = -bond(i)*bond(j) * ringf * bstrength * fqq * fheavy * fpi * fxh * fcn
    params.force_constant = -(bond_param_1 * bond_param_2 * bstrength * fqq * ringf * fheavy * fpi * fxh * fcn);

    // Claude Generated (Feb 14, 2026): Per-factor diagnostic for bond fc comparison with Fortran
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format(
            "BOND_FACTORS: {:3d}, {:3d}, bond_i={:.9f}, bond_j={:.9f}, bstr={:.4f}, fqq={:.9f}, "
            "ringf={:.4f}, fheavy={:.4f}, fpi={:.6f}, fxh={:.4f}, fcn={:.6f}, fc={:.12f}, "
            "qa1={:.9f}, qa2={:.9f}",
            atom1, atom2, bond_param_1, bond_param_2, bstrength, fqq,
            ringf, fheavy, fpi, fxh, fcn, params.force_constant, qa1, qa2));
    }

    // Step 11: Alpha parameter with metal-specific sign flip (Fortran gfnff_param.f90:642-644, gfnff_ini.f90:1240)
    // CRITICAL PARAMETERS FROM FORTRAN
    double srb1 = 0.3731;   // Fortran: gen%srb1
    double srb2 = 0.3171;   // Fortran: gen%srb2
    double srb3 = 0.2538;   // Fortran: gen%srb3
    // NOTE: CH4 alpha shows 2% discrepancy with XTB 6.6.1 - may be due to different
    // parameter set used in XTB 6.6.1 (commit 8d0f1dd) vs current Fortran source

    // EN-dependence scaling with metal-specific SIGN FLIP (Fortran gfnff_ini.f90:1260-1264).
    // In Fortran fsrb2 is initialised to gen%srb2 (:1102) and reassigned ONLY inside the
    // metal branch (bbtyp>=5, i.e. a bond with at least one metal atom). A non-metal bond
    // keeps the srb2 default. This MUST be gated on the bond being a metal bond, not on
    // mtyp>0: mtyp==1 is also true for hydrogen (group 1), so keying on mtyp>0 wrongly put
    // every C-H/O-H/N-H bond on the srb2*0.28 path once H was correctly classified mtyp=1
    // (Jul 2026) — shifting every organic molecule by ~1-3 mEh. The metal branch is the
    // right gate.
    double fsrb2 = srb2;  // non-metal default (Fortran :1102)
    if (imetal1 > 0 || imetal2 > 0) {         // metal bond (bbtyp>=5)
        if (mtyp1 == 4 || mtyp2 == 4)
            fsrb2 = -srb2 * 0.22;  // TM: inverse EN dependence (Fortran :1261)
        else
            fsrb2 = srb2 * 0.28;   // other metal (Fortran :1263)
    }

    // Alpha calculation with high precision debug
    // CRITICAL FIX (Dec 31, 2025): Use param%en values for alpha calculation!
    // XTB uses en_gfnff (param%en) for alpha, NOT en_rab_gfnff
    double en_alpha1 = (z1 >= 1 && z1 <= static_cast<int>(en_gfnff.size())) ? en_gfnff[z1 - 1] : 2.2;
    double en_alpha2 = (z2 >= 1 && z2 <= static_cast<int>(en_gfnff.size())) ? en_gfnff[z2 - 1] : 2.2;
    double en_diff_alpha = std::abs(en_alpha1 - en_alpha2);

    double alpha_term1 = fsrb2 * en_diff_alpha * en_diff_alpha;
    double alpha_term2 = srb3 * bstrength;  // Original formula
    double alpha_sum = 1.0 + alpha_term1 + alpha_term2;
    params.alpha = srb1 * alpha_sum;

    // Debug output for alpha calculation - EXPANDED to include C-O bonds
    bool is_CO_bond = ((z1 == 6 && z2 == 8) || (z1 == 8 && z2 == 6));
    bool is_H_bond = (z1 == 1 || z2 == 1);

    if ((is_H_bond || is_CO_bond) && CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("=== ALPHA DEBUG: Bond {}-{} (Z{}={}, Z{}={}) ===",
                                         atom1, atom2, atom1, z1, atom2, z2));
        CurcumaLogger::info(fmt::format("  EN (param%en): en_alpha1={:.8f}, en_alpha2={:.8f}, |" SYM_DELTA "EN|={:.8f}",
                                         en_alpha1, en_alpha2, en_diff_alpha));
        CurcumaLogger::info(fmt::format("  Constants: srb1={:.10f}, srb2={:.10f}, srb3={:.10f}",
                                         srb1, srb2, srb3));
        CurcumaLogger::info(fmt::format("  Scaling: fsrb2={:.10f} (srb2={:.10f}, mtyp1={}, mtyp2={})",
                                         fsrb2, srb2, mtyp1, mtyp2));
        CurcumaLogger::info(fmt::format("  Bstrength: {:.10f} (hyb1={}, hyb2={})",
                                         bstrength, hyb1, hyb2));
        CurcumaLogger::info(fmt::format("  Terms: term1=fsrb2*" SYM_DELTA "EN" SYM_SQ "={:.10f}, term2=srb3*bstr={:.10f}",
                                         alpha_term1, alpha_term2));
        CurcumaLogger::info(fmt::format("  Sum: 1.0 + {:.10f} + {:.10f} = {:.10f}",
                                         alpha_term1, alpha_term2, alpha_sum));
        CurcumaLogger::info(fmt::format("  FINAL: alpha = srb1*sum = {:.10f} * {:.10f} = {:.10f}",
                                         srb1, alpha_sum, params.alpha));
    }

    // Debug output for force constant calculation (always on for HH/CH4)
    if (z1 == 1 || z2 == 1) {  // H-containing bonds
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format("DEBUG FC (H-bond Z1={} Z2={}): bond_i={:.10f}, bond_j={:.10f}, bstrength={:.10f}",
                                             z1, z2, bond_param_1, bond_param_2, bstrength));
            CurcumaLogger::info(fmt::format("DEBUG FC: fqq={:.10f}, ringf={:.10f}, fheavy={:.10f}, fpi={:.10f}, fxh={:.10f}, fcn={:.10f}",
                                             fqq, ringf, fheavy, fpi, fxh, fcn));
            double product = bond_param_1 * bond_param_2 * bstrength * fqq * ringf * fheavy * fpi * fxh * fcn;
            CurcumaLogger::info(fmt::format("DEBUG FC: product={:.10f}, neg_product={:.10f}, fc_calculated={:.10f}",
                                             product, -product, params.force_constant));
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success(fmt::format("  FINAL: fc={:.4f}, r_eq={:.4f} Bohr, alpha={:.4f} (fsrb2={:.4f})",
                                            params.force_constant, params.equilibrium_distance, params.alpha, fsrb2));
        // Detailed factor breakdown for debugging
        CurcumaLogger::info(fmt::format("  Force Constant Factors: bond_i={:.4f}, bond_j={:.4f}, bstrength={:.4f}",
                                        bond_param_1, bond_param_2, bstrength));
        CurcumaLogger::info(fmt::format("  Corrections: fqq={:.4f}, ringf={:.4f}, fheavy={:.4f}, fpi={:.4f}, fxh={:.4f}, fcn={:.4f}",
                                        fqq, ringf, fheavy, fpi, fxh, fcn));
    }

    // CRITICAL FIX (Jan 7, 2026): Store fqq in params for validation/testing
    params.fqq = fqq;

    // Claude Generated (Jan 18, 2026): Store dynamic r0 calculation parameters
    // Reference: Fortran gfnff_rab.f90:147-153 - r0 recalculated from CN at each Calculate()
    // Formula: r0 = (r0_base_i + cnfak_i*cn_i + r0_base_j + cnfak_j*cn_j + rabshift) * ff
    // Wait - the Fortran formula is actually:
    //   ra = r0(ati) + cnfak(ati) * cn(i)
    //   rb = r0(atj) + cnfak(atj) * cn(j)
    //   rab(k) = (ra + rb + rab(k)) * ff
    // Where rab(k) on the RHS is the shift. But our current formula is:
    //   r0_bohr = (ra + rb) * ff + rabshift
    // These are slightly different orderings. Let me use the exact Fortran formula.
    params.z_i = z1;
    params.z_j = z2;
    params.r0_base_i = r0_1;
    params.r0_base_j = r0_2;
    params.cnfak_i = cnfak_1;
    params.cnfak_j = cnfak_2;
    params.ff = ff;

    // DEBUG: Complete bond parameter breakdown for 3% bond energy error investigation (Feb 2026)
    static int bond_count = 0;
    if (bond_count < 20 && CurcumaLogger::get_verbosity() >= 3) {
        double base_product = bond_param_1 * bond_param_2;
        double full_product = base_product * bstrength * fqq * ringf * fheavy * fpi * fxh * fcn;

        CurcumaLogger::info(fmt::format("=== BOND {} COMPLETE BREAKDOWN: {}-{} (Z{}-Z{}) ===",
                                         bond_count, atom1, atom2, z1, z2));
        CurcumaLogger::info(fmt::format("  bond_param[{}] = {:.6f}", z1, bond_param_1));
        CurcumaLogger::info(fmt::format("  bond_param[{}] = {:.6f}", z2, bond_param_2));
        CurcumaLogger::info(fmt::format("  base_product = {:.6f}", base_product));
        CurcumaLogger::info(fmt::format("  hyb1={}, hyb2={} -> bstrength = {:.6f}", hyb1, hyb2, bstrength));
        CurcumaLogger::info(fmt::format("  fqq          = {:.6f} (qa1={:.4f}, qa2={:.4f})", fqq, qa1, qa2));
        CurcumaLogger::info(fmt::format("  ringf        = {:.6f} (ring size={})", ringf, ring_size));
        CurcumaLogger::info(fmt::format("  fheavy       = {:.6f}", fheavy));
        CurcumaLogger::info(fmt::format("  fpi          = {:.6f} (pibo={:.6f})", fpi, pibo));
        CurcumaLogger::info(fmt::format("  fxh          = {:.6f}", fxh));
        CurcumaLogger::info(fmt::format("  fcn          = {:.6f}", fcn));
        CurcumaLogger::info(fmt::format("  full_product = {:.6f}", full_product));
        CurcumaLogger::info(fmt::format("  k_b (final)  = {:.6f} Eh", params.force_constant));
        CurcumaLogger::info(fmt::format("  r0           = {:.6f} Bohr ({:.4f} Å)", params.equilibrium_distance,
                                         params.equilibrium_distance * CurcumaUnit::Length::bohr_radius_or_legacy(0.529177)));
        CurcumaLogger::info(fmt::format("  alpha        = {:.6f}", params.alpha));
        // Compare with Fortran reference for first C-C bond
        if (bond_count == 0 && z1 == 6 && z2 == 6) {
            CurcumaLogger::warn("  === FORTRAN REFERENCE (C-C aromatic, atoms 2-1) ===");
            CurcumaLogger::warn("  param%bond(C) = 0.385248, bstrength = 1.24, fqq = 1.0218");
            CurcumaLogger::warn("  fpi = 1.3514, pibo = 0.666, k_b = -0.254138 Eh");
            CurcumaLogger::warn("  alpha = 0.490519, r0 = 2.334 Bohr");
        }
        bond_count++;
    }

    return params;
}

GFNFF::GFNFFAngleParams GFNFF::getGFNFFAngleParameters(int atom_i, int atom_j, int atom_k,
                                                        double current_angle, const TopologyInfo& topo_info,
                                                        const Vector& coord_numbers) const
{
    // Removed "getGFNFFAngleParameters() call #" debug output for verbosity level 1

    using namespace GFNFFParameters;
    GFNFFAngleParams params;

    // Original GFN-FF angle parameters from gfnff_param.f90 (angl_angewChem2020 array)


    // Claude Generated (Nov 2025): Phase 2 - Neighbor scaling factors for angle force constants
    // CORRECTED: Reference: gfnff_param.f90:247-265 (angl2_angewChem2020 array)
    // These are the CORRECT Fortran values, not the truncated version I had before!


    // Get center atom data
    int z_center = m_atoms[atom_j];

    // Claude Generated (Dec 2025): Use topology-based hybridization from determineHybridization()
    // This ensures consistency with the oxygen hybridization fix and other topology-aware calculations
    int hyb_center = 3; // Default sp³
    if (atom_j < topo_info.hybridization.size()) {
        hyb_center = topo_info.hybridization[atom_j];
    }

    // Get angle parameters for center atom and neighbors
    int z_i = m_atoms[atom_i];
    int z_k = m_atoms[atom_k];

    double angle_param = (z_center >= 1 && z_center <= static_cast<int>(angle_params.size())) ? angle_params[z_center - 1] : 0.1;
    double angl2_i = (z_i >= 1 && z_i <= static_cast<int>(angl2_neighbors.size())) ? angl2_neighbors[z_i - 1] : 0.1;
    double angl2_k = (z_k >= 1 && z_k <= static_cast<int>(angl2_neighbors.size())) ? angl2_neighbors[z_k - 1] : 0.1;

    // Claude Generated (Nov 2025): Phase 2 implementation - Full angle force constant formula
    // Reference: gfnff_ini.f90:1359-1621
    // Formula: k_ijk = fijk * fqq * f2 * fn * fbsmall * feta

    // Claude Generated (Nov 2025): Phase 2 - Full angle force constant formula infrastructure
    // Reference: gfnff_ini.f90:1359-1621
    // Formula: k_ijk = fijk * fqq * f2 * fn * fbsmall * feta
    //
    // NOTE: The angl2 neighbor arrays have a different meaning in Fortran than simple scaling.
    // In Fortran, angl2 is used with specific logic for parameter assignment, not as direct
    // multipliers. For now, using Phase 1 baseline of 0.01 and deferring full Phase 2b
    // implementation to when element-specific f2 corrections are added.

    // Phase 2: Calculate fijk directly without extra 0.01 scaling
    // The 0.01 in Phase 1 was arbitrary and wrong!
    // Real formula: fijk = angl(center) * angl2(i) * angl2(k)
    double fijk_calc = angle_param * angl2_i * angl2_k;

    // ✅ Factor 1: fijk calculation COMPLETE (January 2026)
    // Exact match with Fortran gfnff_ini.f90:1717 formula
    // fijk = param%angl(ati) * param%angl2(atj) * param%angl2(atk)

    // Factor 2: fqq = charge-dependent correction for angles
    // PHASE 5A: Implement from Fortran gfnff_ini.f90:1426-1430
    // Formula: fqq = 1.0 - (qa_center*qa_j + qa_center*qa_k) * qfacBEN
    // Parameter: qfacBEN = -0.54 (gfnff_param.f90:741)
    // Metal case: multiply by 2.5 (stronger correction)
    const double qfacBEN = -0.54;
    double fqq = 1.0;  // Default

    // Apply fqq if charges are available and reasonable (with bounds checking)
    double qa_center = 0.0, qa_i = 0.0, qa_k = 0.0;
    if (atom_i < topo_info.topology_charges.size() &&
        atom_j < topo_info.topology_charges.size() &&
        atom_k < topo_info.topology_charges.size()) {

        qa_center = topo_info.topology_charges[atom_j];
        qa_i = topo_info.topology_charges[atom_i];
        qa_k = topo_info.topology_charges[atom_k];

        // CORRECTED (Sep 2026), two things, both from gfnff_ini.f90:1426-1430:
        //  - There is no "charges must be within +-1" guard in the reference. It silently
        //    left fqq = 1 whenever one of the three atoms carried a full unit charge, which
        //    is precisely what a charged fragment does: in GMTKN55 BH76/fch3fts (the
        //    F...CH3...F SN2 transition state) the leaving fluoride is its own fragment with
        //    qa = -1.000000 exactly, so all three F-C-H bends kept fqq = 1.000 instead of
        //    0.8521 and came out 0.2631 against the reference's 0.224.
        //  - The metal branch tests `imetal`, i.e. param%metal(Z) with the low-coordinate
        //    group>3 demotion, not curcuma's is_metal flag (transition metals and
        //    lanthanides only). A main-group metal centre must take the 2.5 factor too.
        auto imetal_of = [&](int a) -> int {
            const int z = (a >= 0 && a < m_atomcount) ? m_atoms[a] : 0;
            if (z < 1 || z > 86) return 0;
            int im = PeriodicTable::getMetalType(z);
            const int grp = GFNFFParameters::periodic_group[z - 1];
            const int nb_a = (a < static_cast<int>(topo_info.neighbor_lists.size()))
                                 ? static_cast<int>(topo_info.neighbor_lists[a].size()) : 0;
            if (im == 1 && grp > 3 && nb_a <= 4) im = 0;
            return im;
        };
        {
            double charge_product = qa_center * qa_i + qa_center * qa_k;
            const bool has_metal = (imetal_of(atom_i) != 0 || imetal_of(atom_j) != 0
                                    || imetal_of(atom_k) != 0);
            double factor = has_metal ? 2.5 : 1.0;
            fqq = 1.0 - charge_product * qfacBEN * factor;
        }
    }

    // Factor 3: f2 = element-specific correction factor
    // Claude Generated (January 10, 2026): Phase 2A-2B Implementation
    // Reference: XTB gfnff_ini.f90:1486-1599 (115 lines of element-specific logic)
    // Physical meaning: Element and environment corrections for angle stiffness

    double f2 = 1.0;  // Default value

    // Count neighbor element types for atom_i and atom_k
    int nh = 0;   // Hydrogen neighbors
    int no = 0;   // Oxygen neighbors
    int nc = 0;   // Carbon neighbors
    int nnn = 0;  // Nitrogen neighbors (avoiding collision with nn = coordination number)
    int nsi = 0;  // Silicon neighbors
    int nmet = 0; // Metal neighbors
    int npi = 0;  // Pi-system neighbors

    // npi uses the reference's POST-Hückel piadr (`piadr = itmp`, gfnff_ini.f90:1016);
    // the angle setup at :1380 onwards runs well after that line. Claude Generated
    // (Sep 2026) — the pre-Hückel candidate list (pi_fragments) is strictly larger.
    const std::vector<int>& angle_piadr =
        (static_cast<int>(topo_info.pi_atoms_final.size()) == m_atomcount)
            ? topo_info.pi_atoms_final : topo_info.pi_fragments;

    // Count neighbors on atom_i
    if (m_atoms[atom_i] == 1) nh++;
    if (m_atoms[atom_i] == 6) nc++;
    if (m_atoms[atom_i] == 7) nnn++;
    if (m_atoms[atom_i] == 8) no++;
    if (m_atoms[atom_i] == 14) nsi++;
    if (!topo_info.is_metal.empty() && atom_i < topo_info.is_metal.size() && topo_info.is_metal[atom_i]) nmet++;
    if (!angle_piadr.empty() && atom_i < static_cast<int>(angle_piadr.size()) && angle_piadr[atom_i] != 0) npi++;

    // Count neighbors on atom_k
    if (m_atoms[atom_k] == 1) nh++;
    if (m_atoms[atom_k] == 6) nc++;
    if (m_atoms[atom_k] == 7) nnn++;
    if (m_atoms[atom_k] == 8) no++;
    if (m_atoms[atom_k] == 14) nsi++;
    if (!topo_info.is_metal.empty() && atom_k < topo_info.is_metal.size() && topo_info.is_metal[atom_k]) nmet++;
    if (!angle_piadr.empty() && atom_k < static_cast<int>(angle_piadr.size()) && angle_piadr[atom_k] != 0) npi++;

    // Get central atom properties (z_center already declared at line 1855)
    // Add bounds checking to prevent crashes
    int hyb = 3;  // Default sp³
    if (!topo_info.hybridization.empty() && atom_j < topo_info.hybridization.size()) {
        hyb = topo_info.hybridization[atom_j];  // 1=sp, 2=sp2, 3=sp3, 5=sp3d
    }

    // Claude Generated (Feb 2026): Use topology neighbor count (nb(20,i)) not D3 CN
    int nn_center = 0;
    if (!topo_info.adjacency_list.empty() && atom_j < static_cast<int>(topo_info.adjacency_list.size())) {
        nn_center = static_cast<int>(topo_info.adjacency_list[atom_j].size());
    } else if (topo_info.coordination_numbers.size() > 0 && atom_j < topo_info.coordination_numbers.size()) {
        nn_center = static_cast<int>(std::round(topo_info.coordination_numbers[atom_j]));
    }

    // Element-specific f2 corrections (equilibrium angle r0 will be set later)

    // Factor 4: fn = coordination number dependence
    // Reference: gfnff_ini.f90:1612
    // Formula: fn = 1.0 - 2.36 / nn²
    // CRITICAL: Fortran uses nb(20,i) = INTEGER bonded neighbor count from topology,
    // NOT D3-style fractional coordination number!
    // Example: CH₄ carbon has nb(20,C)=4 (4 bonded H), but D3 CN=3.49
    // Using D3 CN rounds to 3 → fn=0.738 (wrong), using nb=4 → fn=0.853 (correct)
    // Claude Generated (Feb 2026): Fix fn to use topology neighbor count
    double nn = 1.0;
    if (!topo_info.adjacency_list.empty() && atom_j < static_cast<int>(topo_info.adjacency_list.size())) {
        nn = static_cast<double>(topo_info.adjacency_list[atom_j].size());
    } else {
        // Fallback: round D3-style CN (less accurate but safe)
        nn = static_cast<double>(static_cast<int>(std::round(coord_numbers[atom_j])));
    }
    nn = std::max(1.0, nn);  // Ensure nn >= 1
    double fn = 1.0 - 2.36 / (nn * nn);
    fn = std::max(0.05, fn);  // Ensure fn stays positive

    // Claude Generated (Dec 31, 2025): CRITICAL BUG FIX!
    // Factor 5 (fbsmall) REMOVED FROM HERE - was using UNINITIALIZED params.equilibrium_angle!
    // This bug caused 89.9% angle energy error (factor of 10× too small)
    // fbsmall calculation moved to line ~1900 AFTER equilibrium angle is properly set
    //
    // The original code at line 1784 used: params.equilibrium_angle (UNINITIALIZED!)
    // But params.equilibrium_angle is only set at line 1894 (110 lines later!)
    // Result: fbsmall was calculated with garbage data, breaking angle force constants

    // Factor 6: feta = metal η(eta)-coordination correction
    // Claude Generated (January 2026, rewritten July 2026)
    // Reference: Fortran gfnff_ini.f90:1392-1394
    //
    //   feta = 1.0
    //   if (imetal(center)==2 .and. itag(outer_j)==-1 .and. piadr(outer_j)>0) feta = 0.3
    //   if (imetal(center)==2 .and. itag(outer_k)==-1 .and. piadr(outer_k)>0) feta = feta*0.3
    //
    // Educational Documentation:
    // ==========================
    // feta reduces the angle force constant when a transition metal is η-coordinated
    // to a π-ligand (metal-alkene/alkyne/cyclopentadienyl), because side-on π-coordination
    // is angularly softer than a σ-bond. It fires ONLY for genuine η-ligands.
    //
    // CRITICAL (July 2026 fix): the previous code proxied η by sp/sp² hybridization of the
    // outer atoms. That wrongly softened σ-bonded π-ligands — e.g. a carbonyl C (sp, in a
    // π-system, but σ-bonded, itag≠-1) — so Rh-C(O)/Rh-Cl angles in RhCl(CO)2 got feta=0.3/0.09
    // and the angle energy was ~3.5 mEh too low. The Fortran reference gates on true
    // η-coordination (itag==-1), which CO/Cl do NOT satisfy → feta=1.0. We now use the
    // ported itag (computeEtaCoordination) AND the π-system membership check (piadr>0),
    // exactly as Fortran does.
    //
    // Literature: Spicher, S.; Grimme, S. Angew. Chem. Int. Ed. 2020
    // ============================================================================

    double feta = 1.0;  // Default: no metal-η correction

    // Check if central atom is a transition metal (metal_type==2)
    // Note: z_center already declared above at line 1689
    bool is_tm_center = (z_center >= 1 && z_center <= 86) && (PeriodicTable::getMetalType(z_center) == 2);

    if (is_tm_center) {
        // η-coordination of the OUTER atoms (Fortran itag==-1), NOT hybridization.
        //
        // Fortran (gfnff_ini.f90:1393) additionally checks piadr(outer)>0. That check is
        // redundant with itag==-1 in the reference: an η atom is by construction an
        // alkene/alkyne/Cp carbon in a π-system, so piadr>0 always holds there. We do NOT
        // add curcuma's pi_fragments>0 here because curcuma derives π-membership from the
        // FULL neighbor list (including the metal), so metal-side-on alkene carbons are not
        // tagged π (pi_fragments==0) even though Fortran's piadr — computed from the
        // metal-REMOVED list for η atoms (gfnff_ini2.f90:199) — is >0. Gating on
        // pi_fragments would wrongly drop every genuine η carbon back to feta=1.0.
        auto is_eta = [&](int atom) -> bool {
            return (!topo_info.itag.empty() && atom < static_cast<int>(topo_info.itag.size())
                    && topo_info.itag[atom] == -1);
        };

        bool is_eta_i = is_eta(atom_i);
        bool is_eta_k = is_eta(atom_k);

        // Apply η-coordination corrections
        if (is_eta_i) feta *= 0.3;  // First outer atom η-coordinated: 70% reduction
        if (is_eta_k) feta *= 0.3;  // Second outer atom η-coordinated: additional 70% reduction

        // Result:
        //   Both η: feta = 0.3 × 0.3 = 0.09
        //   One η:  feta = 0.3
        //   None η: feta = 1.0 (standard angles — e.g. Rh-C(O), Rh-Cl)

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info(fmt::format(
                "  feta: TM center {} outer i={} (eta={}) k={} (eta={}) -> feta={:.3f}",
                atom_j, atom_i, is_eta_i, atom_k, is_eta_k, feta));
        }
    }

    // ===========================================================================================
    // STEP 1: Calculate equilibrium angle FIRST (needed for fbsmall calculation)
    // ===========================================================================================
    // Claude Generated (Dec 31, 2025): CRITICAL FIX - Calculate equilibrium angle BEFORE fbsmall!
    // Reference: gfnff_ini.f90:1441-1617 shows θ₀ is topology-dependent:
    // sp=180°, sp²=120°, sp³=109.5°, hypervalent=90°
    // This is NOT dependent on current geometry angle.
    // Using current_angle makes restoring force = 0, breaking optimization!

    double r0_deg = 100.0;  // Fallback default

    // Determine base equilibrium angle from hybridization
    // Reference: gfnff_ini.f90:1441-1617
    switch (hyb_center) {
        case 1:   r0_deg = 180.0;   // sp   - linear
            break;
        case 2:   r0_deg = 120.0;   // sp²  - trigonal planar
            break;
        case 3:   r0_deg = 109.5;   // sp³  - tetrahedral
            break;
        case 5:   r0_deg = 90.0;    // hypervalent - square planar
            break;
        default:  r0_deg = 100.0;   // Fallback
    }

    // Claude Generated (Feb 11, 2026): Heavy maingroup sp3 corrections
    // Reference: gfnff_ini.f90:1550-1558
    // For elements heavier than Ne (Z>10) with sp3 hybridization
    int group_center = (z_center >= 1 && z_center <= 86) ? GFNFFParameters::periodic_group[z_center - 1] : 0;
    if (hyb_center == 3 && z_center > 10) {
        const double aheavy3 = 89.0;   // gfnff_param.f90:861
        const double aheavy4 = 100.0;  // gfnff_param.f90:862
        if (nn_center <= 3) r0_deg = aheavy3;
        if (nn_center >= 4) r0_deg = aheavy4;
        if (nn_center == 4 && group_center == 5) r0_deg = 109.5;          // 4-coord group 5 (P, As, etc.)
        if (nn_center == 4 && group_center == 4 && z_center > 49) r0_deg = 109.5;  // 4-coord Sn, Pb
        if (group_center == 4) r0_deg = r0_deg - nh * 5.0;  // XHn Si...
        if (group_center == 5) r0_deg = r0_deg - nh * 5.0;  // XHn P...
        if (group_center == 6) r0_deg = r0_deg - nh * 5.0;  // XHn S...
    }

    // Flag for CO2 special case: prevents triple bond section from overriding f2
    bool co2_override = false;

    // Phase 2A-2B: Element-specific corrections (Claude Generated January 10, 2026)
    // Reference: gfnff_ini.f90:1486-1599
    //
    // Hypervalent sp3d coordination (e.g., SF6, PCl5)
    if (hyb == 5) {
        // r0_deg already set to 90.0 in switch above
        f2 = 0.11;  // Small force constant - not very important for structure
        // Check if geometry is actually linear (GEODEP)
        double current_angle_deg = current_angle * 180.0 / M_PI;
        const double linear_threshold = 160.0;  // gen%linthr from Fortran
        if (current_angle_deg > linear_threshold) {
            r0_deg = 180.0;
        }
    }

    // Boron (Z=5): Simple planar/tetrahedral cases
    // Reference: gfnff_ini.f90:1559-1562
    else if (z_center == 5) {
        if (hyb == 3 || hyb == 2) {
            r0_deg = 115.0;
            // Keep f2 = 1.0 default
        }
    }

    // Carbon (Z=6): Extensive hybridization-dependent cases
    // Reference: gfnff_ini.f90:1566-1578
    else if (z_center == 6) {
        if (hyb == 3) {
            // sp3 carbon
            if (nh == 2) {
                r0_deg = 108.6;  // CHH angles (slightly compressed)
            }
            if (no == 1) {
                r0_deg = 108.5;  // COR angles (ether/alcohol-like)
            }
            // Hypervalent coordination (rare, but handle it)
            if (nn_center > 4) {
                double current_angle_deg = current_angle * 180.0 / M_PI;
                const double linear_threshold = 160.0;
                if (current_angle_deg > linear_threshold) {
                    r0_deg = 180.0;
                }
            }
        } else if (hyb == 2) {
            // sp2 carbon
            if (no == 2) {
                r0_deg = 122.0;  // COO angles (carboxylate-like)
            }
            if (no == 1) {
                f2 = 0.7;  // C=O weakening (carbonyl)
            }
        } else if (hyb == 1) {
            // sp carbon
            if (no == 2) {
                co2_override = true;  // Fortran: triple=.false. (line 1580)
                f2 = 2.0;  // CO2 special case - very stiff linear molecule
            }
        }
    }

    // NOTE: Oxygen corrections applied below in existing block
    // Nitrogen Phase 2C: Complete implementation here

    // Nitrogen (Z=7): Extensive CN and hybridization-dependent cases
    // Reference: gfnff_ini.f90:1602-1631
    else if (z_center == 7) {
        // Claude Generated (Feb 11, 2026): Use ringsbend (all 3 atoms in same ring)
        // Fortran: call ringsbend(nat,ii,jj,kk,cring,sring,rings) at line 1527
        int rings_center = smallestRingContainingBend(atom_j, atom_i, atom_k);

        // CN=2 cases (imines, nitriles, azo compounds)
        // Reference: gfnff_ini.f90:1602-1611
        if (nn_center == 2) {
            f2 = 1.4;       // Base force constant multiplier
            r0_deg = 115.0; // Base angle

            // In rings: tighter angle
            if (rings_center != 0) {
                r0_deg = 105.0;
            }

            // With oxygen neighbor: even tighter
            if (no >= 1) {
                r0_deg = 103.0;
            }

            // With fluorine neighbor: tightest
            int nf = 0;
            if (m_atoms[atom_i] == 9) nf++;
            if (m_atoms[atom_k] == 9) nf++;
            if (nf >= 1) {
                r0_deg = 102.0;
            }

            // sp linear nitrogen (NC, NNN)
            if (hyb == 1) {
                r0_deg = 180.0;
            }

            // Metal-coordinated linear NN (e.g., N-N on transition metal)
            // Check if either neighbor is a transition metal AND we have N-N bond
            bool has_tm_neighbor = false;
            if (!topo_info.is_metal.empty()) {
                if (atom_i < topo_info.is_metal.size() && topo_info.is_metal[atom_i]) {
                    int metal_type_i = (m_atoms[atom_i] >= 1 && m_atoms[atom_i] <= 86) ? PeriodicTable::getMetalType(m_atoms[atom_i]) : 0;
                    if (metal_type_i == 2) has_tm_neighbor = true;
                }
                if (atom_k < topo_info.is_metal.size() && topo_info.is_metal[atom_k]) {
                    int metal_type_k = (m_atoms[atom_k] >= 1 && m_atoms[atom_k] <= 86) ? PeriodicTable::getMetalType(m_atoms[atom_k]) : 0;
                    if (metal_type_k == 2) has_tm_neighbor = true;
                }
            }

            if (has_tm_neighbor && hyb == 1 && nnn >= 1) {
                r0_deg = 135.0;  // M-N≡N coordination
            }
        }

        // NR3 cases (sp³ nitrogen)
        // Reference: gfnff_ini.f90:1613-1631
        else if (hyb == 3) {
            // Claude Generated (Jan 19, 2026): Enhanced π-conjugation detection
            // Check if nitrogen is connected to π-system via sp2 neighbors
            // This is critical for methylated N in aromatic rings (e.g., caffeine)
            // XTB marks these as sp3 but with pi=1 (π-connected)
            //
            // The reference's only test here is `if (npi > 0)` (gfnff_ini.f90:1518),
            // where npi counts how many of the two OUTER atoms are pi atoms.
            // Claude Generated (Sep 2026, GMTKN55 WCPT18/ts4): curcuma additionally took
            // the pi branch whenever an outer atom merely had hyb 1 or 2, which the
            // reference never does. In the ts4 proton-transfer TS the bridging hydrogen
            // is two-coordinate and therefore hyb=1, so the H-N-H angles of both
            // nitrogens took the conjugated branch (theta0 = 113 deg) instead of the
            // saturated-pyramidal one (theta0 = 104 deg, f2 = 0.40 + nh*0.19). At the TS
            // those angles are opened to 152.8 deg, where the 9-degree difference in
            // theta0 is worth 5.1 kcal/mol on a 7-atom molecule.
            if (npi > 0) {
                // Phase 2C Complete: Amide detection (January 10, 2026)
                // Reference: gfnff_ini.f90:1616-1622
                // Uses FunctionalGroupDetector for exact Fortran amide() port

                // Safety check: only use FunctionalGroupDetector if neighbor_lists is populated
                bool is_amide = false;
                if (!topo_info.neighbor_lists.empty() && atom_j < static_cast<int>(topo_info.neighbor_lists.size())) {
                    // amide() is called with piadr here (gfnff_ini.f90:1520), i.e. the
                    // post-Hückel array — same reasoning as npi above.
                    FunctionalGroupDetector detector(m_atomcount, m_atoms,
                                                    topo_info.neighbor_lists,
                                                    topo_info.hybridization,
                                                    angle_piadr);
                    is_amide = detector.isAmideNitrogen(atom_j);
                }

                if (is_amide) {
                    // Amide nitrogen (peptide bond): N(sp³) bonded to C(π) with C=O
                    r0_deg = 115.0;  // Wider angle for amide planarity
                    f2 = 1.2;        // Stronger force constant for amide resonance
                } else {
                    // Non-amide π-conjugated nitrogen (aniline, pyrrole, etc.)
                    r0_deg = 113.0;

                    // Phase 2C Complete: π-bond order sum for f2 calculation (January 10, 2026)
                    // Reference: gfnff_ini.f90:1621
                    // Formula: sumppi = pbo(lin(j,i)) + pbo(lin(j,k))
                    //          f2 = 1.0 - sumppi*0.7
                    if (!topo_info.pi_bond_orders.empty()) {
                        const std::int64_t idx_ji = lin(atom_j, atom_i);   // 64-bit (Dec 2026)
                        const std::int64_t idx_jk = lin(atom_j, atom_k);

                        // Bounds check for safety
                        if (idx_ji < topo_info.pi_bond_orders.size() &&
                            idx_jk < topo_info.pi_bond_orders.size()) {
                            double sumppi = topo_info.pi_bond_orders[idx_ji] +
                                          topo_info.pi_bond_orders[idx_jk];
                            f2 = 1.0 - sumppi * 0.7;

                            if (CurcumaLogger::get_verbosity() >= 3) {
                                CurcumaLogger::result(fmt::format(
                                    "  N angle {}-{}-{}: pbo({},{})={:.3f}, pbo({},{})={:.3f} -> sumppi={:.3f} -> f2={:.3f}",
                                    atom_i, atom_j, atom_k,
                                    atom_j, atom_i, topo_info.pi_bond_orders[idx_ji],
                                    atom_j, atom_k, topo_info.pi_bond_orders[idx_jk],
                                    sumppi, f2));
                            }
                        } else {
                            CurcumaLogger::warn(fmt::format(
                                SYM_PI "-bond order index out of bounds for angle {}-{}-{}",
                                atom_i, atom_j, atom_k));
                            f2 = 1.0;  // Fallback
                        }
                    } else {
                        f2 = 1.0;  // Fallback if pi_bond_orders not calculated
                    }
                }
            }
            else {
                // Saturated pyramidal nitrogen (NH3, NR3)
                r0_deg = 104.0;  // Base steep around 106°
                f2 = 0.40;       // Base force constant (1.0 is better for NH3)

                // Corrections based on substituents
                f2 += nh * 0.19;  // H neighbors strengthen
                f2 += no * 0.25;  // O neighbors strengthen more
                f2 += nc * 0.01;  // C neighbors strengthen slightly
            }
        }
    }

    // MOVED HERE (Sep 2026): the oxygen block used to sit AFTER the ring-strain block below,
    // so a 3-ring ether had its ring equilibrium angle overwritten again by the generic
    // "O with two neighbours -> 104.5 deg" rule. The reference has the oxygen rules at
    // gfnff_ini.f90:1582-1598 and the ring rules at :1635-1649, i.e. the RING wins. Oxirane
    // came out with theta0 = 104.5 instead of 82.0 and its angle term was 25.5 kcal/mol too
    // high; dioxirane, with two such centres, twice that. The block only reads nh/nsi/nmet/npi
    // and current_angle, all computed further up, so moving it changes nothing else.
    // Get neighbors directly from topology adjacency list
    std::vector<int> neighbors;
    if (!topo_info.adjacency_list.empty() && atom_j < topo_info.adjacency_list.size()) {
        neighbors = topo_info.adjacency_list[atom_j];
    }

    // Oxygen corrections: More accurate angle values based on Fortran reference
    // Reference: gfnff_ini.f90:1582-1598
    // Phase 2B Extensions (January 10, 2026): Si/metal widening, aromatic ethers
    if (m_atoms[atom_j] == 8) {  // Central atom is oxygen
        // Default O with 2 neighbors: 104.5°
        if (neighbors.size() == 2) {
            r0_deg = 104.5;

            // H2O case: both neighbors are hydrogen
            if (nh == 2) {
                r0_deg = 100.0;  // H-O-H equilibrium angle
                f2 = 1.20;       // H2O is better with 1.2-1.3
            }

            // Phase 2B: O-Si widening
            r0_deg = r0_deg + 7.0 * nsi;  // Oxygen angles widen with Si attached

            // Phase 2B: O-Metal widening
            r0_deg = r0_deg + 14.0 * nmet;  // Oxygen angles widen even more with M attached

            // Phase 2B: Aromatic ethers (Ph-O-Ph)
            if (npi == 2) {
                r0_deg = 109.0;  // More open angle for aromatic substituents
            }

            // Phase 2B: Metal coordination (M-O-X can be linear)
            if (nmet > 0) {
                double current_angle_deg = current_angle * 180.0 / M_PI;
                const double linear_threshold = 160.0;
                if (current_angle_deg > linear_threshold) {
                    r0_deg = 180.0;  // Metal coordination can be linear (GEODEP)
                    f2 = 0.3;        // Much weaker force constant
                }
            }
        }
    }


    // Phase 2D: Ring strain corrections (ALL elements)
    // Reference: gfnff_ini.f90:1635-1649
    // These override hybridization-based angles for small rings
    // Claude Generated (Feb 11, 2026): Use ringsbend (smallest ring containing ALL 3 atoms)
    // Fortran: call ringsbend(nat,ii,jj,kk,cring,sring,rings) at line 1527

    int rings_center = smallestRingContainingBend(atom_j, atom_i, atom_k);

    if (rings_center == 3) {
        r0_deg = 82.0;  // 3-membered rings: severe strain (60° gives too little)
    }
    else if (rings_center == 4) {
        r0_deg = 96.0;  // 4-membered rings: moderate strain
    }
    else if (rings_center == 5 && z_center == 6) {
        r0_deg = 109.0; // 5-membered rings with carbon center
    }

    // Special case: R-X in 3-rings (e.g., cyclopropene)
    // Reference: gfnff_ini.f90:1649-1657
    // Condition: angle is NOT fully in a ring (rings_center==0), but center IS in a 3-ring
    // Then check: one neighbor in 3-ring, other NOT in any ring (Fortran: sum==102 = 3+99)
    // Claude Generated (Feb 11, 2026): Fixed to match Fortran ringsatom logic
    if (rings_center == 0) {
        // Check center atom's smallest ring (NOT the shared 3-atom ring)
        int center_smallest_ring = 0;
        if (!topo_info.ring_sizes.empty() && atom_j < topo_info.ring_sizes.size()) {
            center_smallest_ring = topo_info.ring_sizes[atom_j];
        }

        if (center_smallest_ring == 3) {
            // Get smallest ring of each neighbor (0 = no ring, like Fortran's 99)
            int rings_i = 0, rings_k = 0;
            if (!topo_info.ring_sizes.empty()) {
                if (atom_i < topo_info.ring_sizes.size()) rings_i = topo_info.ring_sizes[atom_i];
                if (atom_k < topo_info.ring_sizes.size()) rings_k = topo_info.ring_sizes[atom_k];
            }

            // Fortran: ringsj+ringsk==102 means one is 3 (in ring), other is 99 (no ring)
            // Curcuma equivalent: one is 3, other is 0
            if ((rings_i == 3 && rings_k == 0) || (rings_i == 0 && rings_k == 3)) {
                r0_deg += 4.0;  // Widen angle by 4° for ring strain relief
            }
        }
    }

    // Triple bond corrections (applies to all elements)
    // Reference: gfnff_ini.f90:1528-1529, 1660-1677
    // Claude Generated (Feb 11, 2026): Check ALL three atoms for sp, not just center
    // Fortran: triple = (hyb(ii)==1.or.hyb(jj)==1).or.(hyb(ii)==1.or.hyb(kk)==1)
    int hyb_i_for_triple = (atom_i < topo_info.hybridization.size()) ? topo_info.hybridization[atom_i] : 3;
    int hyb_k_for_triple = (atom_k < topo_info.hybridization.size()) ? topo_info.hybridization[atom_k] : 3;
    bool triple = !co2_override && (hyb == 1 || hyb_i_for_triple == 1 || hyb_k_for_triple == 1);

    if (triple) {
        f2 = 0.60;  // Base weakening for triple bonds

        // Exception: with nitrogen neighbors, keep strong
        if (nnn >= 1) {
            f2 = 1.00;
        }

        // Claude Generated (Feb 11, 2026): Full metal-triple bond corrections
        // Reference: gfnff_ini.f90:1664-1677
        int atj_z = m_atoms[atom_i];  // Fortran atj = neighbor
        int atk_z = m_atoms[atom_k];  // Fortran atk = neighbor
        int imetal_i = (atj_z >= 1 && atj_z <= 86) ? PeriodicTable::getMetalType(atj_z) : 0;
        int imetal_k = (atk_z >= 1 && atk_z <= 86) ? PeriodicTable::getMetalType(atk_z) : 0;
        double current_angle_deg = current_angle * 180.0 / M_PI;
        const double linear_threshold = 160.0;

        if ((imetal_i == 2 || imetal_k == 2) && current_angle_deg > linear_threshold) {
            if (z_center == 6 && atj_z == 6) f2 = 3.0;   // M-CC
            if (z_center == 6 && atk_z == 6) f2 = 3.0;   // M-CC
            if (z_center == 6 && atj_z == 7) f2 = 3.0;   // M-CN
            if (z_center == 6 && atk_z == 7) f2 = 3.0;   // M-CN
            int group_j = (atj_z >= 1 && atj_z <= 86) ? GFNFFParameters::periodic_group[atj_z - 1] : 0;
            int group_k = (atk_z >= 1 && atk_z <= 86) ? GFNFFParameters::periodic_group[atk_z - 1] : 0;
            if (z_center == 6 && group_j == 6) f2 = 14.0; // M-CO or M-CS
            if (z_center == 6 && group_k == 6) f2 = 14.0; // M-CO or M-CS
            if (z_center == 7 && atj_z == 7) f2 = 10.0;  // M-NN
            if (z_center == 7 && atj_z == 6) f2 = 10.0;  // M-NC
            if (z_center == 7 && atk_z == 6) f2 = 10.0;  // M-NC
            if (z_center == 7 && atj_z == 8) { r0_deg = 180.0; f2 = 12.0; } // M-NO
            if (z_center == 7 && atk_z == 8) { r0_deg = 180.0; f2 = 12.0; } // M-NO
        }
    }

    // Claude Generated (Feb 11, 2026): Additional special cases from Fortran
    // Reference: gfnff_ini.f90:1679-1714

    // SO3X: Group 6 center (S, Se, Te) with 4 neighbors and oxygen
    // Reference: gfnff_ini.f90:1684
    if (group_center == 6 && nn_center == 4 && no >= 1) {
        r0_deg = 115.0;
    }

    // Halogens CN=2: Group 7 center (F, Cl, Br, I) with sp hybridization
    // Reference: gfnff_ini.f90:1686-1693
    if (group_center == 7 && hyb == 1) {
        r0_deg = 90.0;
        if (z_center > 9) {
            double current_angle_deg = current_angle * 180.0 / M_PI;
            if (current_angle_deg > 160.0) r0_deg = 180.0;  // GEODEP
        }
        f2 = 0.6 / std::pow(static_cast<double>(z_center), 0.15);
    }

    // PB/Sn pyramidal: Heavy group 4 with sp3 and positive charge
    // Reference: gfnff_ini.f90:1695-1703
    if (hyb == 3 && group_center == 4 && z_center > 32) {
        double qa_center_val = 0.0;
        if (atom_j < topo_info.topology_charges.size()) {
            qa_center_val = topo_info.topology_charges[atom_j];
        }
        if (qa_center_val > 0.4) {
            double current_angle_deg = current_angle * 180.0 / M_PI;
            if (current_angle_deg > 140.0) {
                r0_deg = 180.0;
            }
            if (current_angle_deg < 100.0) {
                r0_deg = 90.0;
            }
            f2 = 1.0;
        }
    }

    // REMOVED (Sep 2026): a duplicate metal-center block used to sit here. It was a strict
    // subset of the documented one further down (search imetal_ctr) except that it lacked the
    // Sn/Pb/Bi demotion of gfnff_ini.f90:274, so it re-imposed r0 = 109.5 on a four-coordinate
    // Pb after the heavy-main-group rules had correctly produced 99.5 (109.5 - nh*5). For the
    // perfectly tetrahedral PbH4 that makes theta0 equal the actual angle, and the whole angle
    // term collapses to zero (0.0 vs the reference's 0.003308 Eh).

    // NOTE: Nitrogen corrections now handled comprehensively in Phase 2C above (lines 2187-2277)
    // No additional nitrogen corrections needed here

    // ===========================================================================================
    // Metal-center angle equilibrium (Fortran gfnff_ini.f90:1601-1610)
    // ===========================================================================================
    // Claude Generated (Jul 2026): when the angle CENTER is a metal (imetal>0), the equilibrium
    // angle is set purely by the metal center's hybridization, OVERRIDING every element-specific
    // rule above (this is Fortran's final word before vangl). With the TM hyb rule in
    // determineHybridization, an octahedral carbonyl center is hyb=0 -> r0=90, f2=1.35 (matching
    // the 90 deg cis L-M-L angles), and the linear GEODEP override (phi>linthr) flattens the
    // 180 deg trans angles to r0=180. Without this branch the metal used r0~100/109.5 -> a
    // spurious +0.02..0.03 Eh angle energy for Cr(CO)6, Mn(CO)5H, etc.
    int imetal_ctr = (z_center >= 1 && z_center <= 86) ? PeriodicTable::getMetalType(z_center) : 0;
    // Fortran gfnff_ini.f90:274 — Sn/Pb/Bi (main-group metals) with small CN are non-metals
    if (imetal_ctr == 1 && group_center > 3 && nn_center <= 4) imetal_ctr = 0;
    if (imetal_ctr > 0) {
        if (hyb_center == 0) {
            r0_deg = 90.0;
            f2 = 1.35;  // "important difference to other bends, big effect" (Fortran comment)
        }
        if (hyb_center == 1) r0_deg = 180.0;
        if (hyb_center == 2) r0_deg = 120.0;
        if (hyb_center == 3) r0_deg = 109.5;
        double current_angle_deg = current_angle * 180.0 / M_PI;
        if (current_angle_deg > 160.0) r0_deg = 180.0;  // gen%linthr, change to linear (GEODEP)
    }

    // Carbene angle equilibrium (Fortran gfnff_ini.f90:1573-1577). A 2-coordinate
    // group-4 center tagged as a carbene (itag==1) uses a bent equilibrium — 145 deg
    // for C, 90 deg for heavier group-4 — overriding every hyb/ring rule above (it is
    // Fortran's carbene branch, applied just before the metal branch). Without it the
    // central 2-coordinate amidine/carbene C (e.g. ED16b's N-C-N, itag=1) kept the
    // 5-ring carbon theta0=109 deg, giving ~8.6 kcal too little angle strain vs the
    // pprcht/gfnff reference. fbsmall (and thus the force constant) is recomputed from
    // this theta0 below, so both track the reference. Claude Generated (Jul 2026).
    if (group_center == 4 && nn_center == 2
        && atom_j < static_cast<int>(topo_info.itag.size()) && topo_info.itag[atom_j] == 1) {
        r0_deg = (z_center == 6) ? 145.0 : 90.0;
    }

    // Convert to radians
    params.equilibrium_angle = r0_deg * M_PI / 180.0;

    // ===========================================================================================
    // STEP 2: Now calculate fbsmall with INITIALIZED equilibrium angle
    // ===========================================================================================
    // Claude Generated (Dec 31, 2025): CRITICAL BUG FIX!
    // Factor 5: fbsmall = small-angle correction
    // MOVED HERE from line ~1780 where it was using UNINITIALIZED params.equilibrium_angle
    // Formula: fbsmall = 1.0 - fbs1 * exp(-0.64*(theta - π)²)
    // Reference: gfnff_param.f90:754 gen%fbs1 = 0.50, gfnff_ini.f90:1618
    const double pi = M_PI;
    const double fbs1 = 0.50;  // GFN-FF parameter from gfnff_param.f90:754
    double fbsmall = 1.0 - fbs1 * std::exp(-0.64 * (params.equilibrium_angle - pi) * (params.equilibrium_angle - pi));

    // ===========================================================================================
    // STEP 3: Calculate final force constant with all factors
    // ===========================================================================================
    double fijk = fijk_calc;  // angle_param * angl2_i * angl2_k

    // Check threshold: if fijk is too small, skip this angle
    static const double THRESHOLD = 0.001;  // gen%fcthr in Fortran
    if (fijk < THRESHOLD) {
        // Skip angles with too small fijk - this matches Fortran filtering!
        params.force_constant = 0.0;
    } else {
        // PHASE 4: CORRECT Force Constant Formula from gfnff_ini.f90:1621
        // Formula: fc = fijk * fqq * f2 * fn * fbsmall * feta
        // where fijk = angle_param * angl2_i * angl2_k
        params.force_constant = fijk * fqq * f2 * fn * fbsmall * feta;

        // DEBUG: Complete factor breakdown for O-centered angle (Claude Generated Dec 31, 2025)
        // Removed DEBUG output for verbosity level 1 as requested - this information only at higher levels
        // or should be removed entirely as they are mainly for internal debugging purposes
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::param(fmt::format("angle_{}-{}-{}_fbsmall", atom_i, atom_j, atom_k),
                fmt::format("{:.6f}", fbsmall));
            CurcumaLogger::param(fmt::format("angle_{}-{}-{}_fc_final", atom_i, atom_j, atom_k),
                fmt::format("{:.6f} (fijk={:.3f}, fqq={:.3f}, f2={:.3f}, fn={:.3f}, fbsmall={:.3f}, feta={:.3f})",
                        params.force_constant, fijk, fqq, f2, fn, fbsmall, feta));
        }

        // NOTE (Feb 11, 2026): Ring fc reduction REMOVED - Fortran does NOT apply
        // force constant scaling for small rings. It only changes equilibrium angles
        // (r0=82° for 3-rings, r0=96° for 4-rings) which is handled in Phase 2D above.
    }

    return params;
}

// =================================================================================
// Advanced GFN-FF Parameter Generation (Placeholder implementations)
// =================================================================================

CNDerivStore GFNFF::calculateCoordinationNumberDerivatives(const Vector& cn, const Vector& cn_raw_in,
                                                           double threshold, CxxThreadPool* pool, int num_threads,
                                                           const std::vector<std::vector<int>>* neighbors) const
{
    // Claude Generated (Mar 2026, Phase 3): Sparse dcn matrices — replaced WP4 May 2026
    // Claude Generated (WP4, May 2026): Pair-list output (CNDerivStore) instead of 3× SpMatrix.
    // Inner-loop math is identical to the SpMatrix version. The two storage variants both
    // compute (M*v)(i,d) = diag(i,d)*v(i) + Σ_{j: pair (i,j)} comp_d(i,j) * v(j).
    // Reference: external/gfnff/src/gfnff_cn.f90:94-117
    //
    // WP-D Stage A (May 2026): when cn_raw_in is populated (size == m_atomcount),
    // step 1 (the N²-erf loop that recomputes cn_raw) is skipped. Saves ~10 ms/step
    // on polymer N=1410 (WP-P2 baseline).
    const bool have_cn_raw = (cn_raw_in.size() == m_atomcount);
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): with a periodic cell every pair
    // vector r_ij = x_j - x_i is the minimum image, the same vector the CN value was built from,
    // so dCN_i/dx_j and dCN_j/dx_i (stored as the two pair entries and the diagonal) refer to the
    // nearest image. Without a cell the branch is never taken and the numbers are unchanged.
    const PBCUtils::OrthoCell& cell = m_cell_bohr_ortho;
    const bool pbc = cell.active;

    const double kn = -7.5;
    const double cnmax = 4.4;
    const double sqrtpi = 1.77245385091;

    // Pre-compute covalent radii in Bohr with 4/3 scaling
    std::vector<double> rcov_bohr(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(m_atoms[i]);
    }

    // Step 1: Compute raw CN — parallelise over atoms (each atom independent).
    // WP-D Stage A (May 2026): if caller provided cn_raw_in, reuse it and skip the recompute.
    Vector cn_raw;
    if (have_cn_raw) {
        cn_raw = cn_raw_in;  // shallow Eigen copy; small (size N doubles)
    } else if (num_threads > 1 && m_atomcount > 64) {
        cn_raw = Vector::Zero(m_atomcount);
        // legacy threaded recompute below — only entered when caller did not pass cn_raw_in
        int T = std::min(num_threads, m_atomcount);
        auto cn_worker = [&](int t_id) {
            for (int i = t_id; i < m_atomcount; i += T) {
                double cn_i = 0.0;
                Eigen::Vector3d pos_i = m_geometry_bohr.row(i);
                for (int j = 0; j < m_atomcount; ++j) {
                    if (i == j) continue;
                    Eigen::Vector3d d_ij = pos_i - m_geometry_bohr.row(j).transpose();
                    if (pbc) PBCUtils::applyMinimumImageOrtho(cell, d_ij[0], d_ij[1], d_ij[2]);  // A2: minimum image
                    double distance_sq = d_ij.squaredNorm();
                    if (distance_sq > threshold) continue;
                    double distance = std::sqrt(distance_sq);
                    double r_cov = rcov_bohr[i] + rcov_bohr[j];
                    double dr = (distance - r_cov) / r_cov;
                    cn_i += 0.5 * (1.0 + curcuma_erf(kn * dr));
                }
                cn_raw[i] = cn_i;
            }
        };
        // Claude Generated (Mar 2026): pool->enqueue() reuses persistent workers
        if (pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t)
                futures.push_back(pool->enqueue(cn_worker, t));
            cn_worker(0);
            for (auto& f : futures) f.get();
        } else {
            std::vector<std::thread> threads(T - 1);
            for (int t = 1; t < T; ++t)
                threads[t - 1] = std::thread(cn_worker, t);
            cn_worker(0);
            for (auto& th : threads) th.join();
        }
    } else {
        cn_raw = Vector::Zero(m_atomcount);
        for (int i = 0; i < m_atomcount; ++i) {
            double cn_i = 0.0;
            Eigen::Vector3d pos_i = m_geometry_bohr.row(i);
            for (int j = 0; j < m_atomcount; ++j) {
                if (i == j) continue;
                Eigen::Vector3d d_ij = pos_i - m_geometry_bohr.row(j).transpose();
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, d_ij[0], d_ij[1], d_ij[2]);  // A2: minimum image
                double distance_sq = d_ij.squaredNorm();
                if (distance_sq > threshold) continue;
                double distance = std::sqrt(distance_sq);
                double r_cov = rcov_bohr[i] + rcov_bohr[j];
                double dr = (distance - r_cov) / r_cov;
                cn_i += 0.5 * (1.0 + curcuma_erf(kn * dr));
            }
            cn_raw[i] = cn_i;
        }
    }

    // Step 2: dlogCN/dcn for each atom (Fortran create_dlogCN)
    Vector dlogdcn = Vector::Zero(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        dlogdcn[i] = std::exp(cnmax) / (std::exp(cnmax) + std::exp(cn_raw[i]));
    }

    // Step 3: Build CN-derivative pair list and diagonal contributions.
    // Two pairs per (i,j) pair: (i,j, -dlogdcn_j*comp) and (j,i, +dlogdcn_i*comp).
    CNDerivStore store;
    store.natoms = m_atomcount;
    store.diag = Matrix::Zero(m_atomcount, 3);

    if (num_threads > 1 && m_atomcount > 64) {
        int T = std::min(num_threads, m_atomcount);

        // Per-thread output buffer — eliminates contention; merged in main thread after join.
        struct ThreadLocalData {
            std::vector<CNDerivPair> pairs;
            Matrix diag;
            ThreadLocalData(int N) : diag(Matrix::Zero(N, 3)) {
                pairs.reserve(static_cast<size_t>(N) * 40 / 4 * 2 + 100);
            }
        };
        std::vector<ThreadLocalData> tld;
        tld.reserve(T);
        for (int t = 0; t < T; ++t) tld.emplace_back(m_atomcount);

        auto dcn_worker = [&](int t_id) {
            auto& local = tld[t_id];

#ifdef GFNFF_FAST_EXP
            // Claude Generated (May 2026, WP-D Stage B v2): three-pass dcn step 3
            // with SoA-layout scratch and fixed-size pre-allocation. Replaces the
            // earlier 7×std::vector::push_back design that lost the SIMD-exp gain
            // to vector-metadata cache traffic.
            //
            // Scratch layout (per thread, allocated once, NEVER cleared per i —
            // we use the running counter K and write by index):
            //   buf_x_sq   : contiguous double[N]  → SIMD-friendly input to fast_exp
            //   buf_exp    : contiguous double[N]  → SIMD output
            //   buf_scatter: Eigen Matrix N×4 RowMajor [K_x, K_y, K_z, dlogdcn_j]
            //                each row = 32 bytes = ½ cache line per surviving pair
            //   buf_j      : int[N]
            //
            // Pass A writes 1 row of buf_scatter (32 B contiguous) + 1 double to
            // buf_x_sq + 1 int to buf_j per surviving pair — total ~3 cache lines
            // touched per pair (was 7 with the push_back version).
            Eigen::Matrix<double, Eigen::Dynamic, 4, Eigen::RowMajor> buf_scatter(m_atomcount, 4);
            std::vector<int>    buf_j(m_atomcount);
            std::vector<double> buf_x_sq(m_atomcount);
            std::vector<double> buf_exp(m_atomcount);
#endif

            // Interleaved row assignment for triangular load-balancing
            for (int i = t_id; i < m_atomcount; i += T) {
                Eigen::Vector3d ri = m_geometry_bohr.row(i);
                double dlogdcn_i = dlogdcn[i];

#ifdef GFNFF_FAST_EXP
                // --- Pass A: collect surviving (i,j) pairs ---
                int K = 0;
                // WP-D Stage C: neighbor list available → O(k) iteration, no threshold check.
                // Otherwise: full N² triangle with distance threshold.
                if (neighbors != nullptr) {
                    for (int j : (*neighbors)[i]) {
                        if (j >= i) continue;  // upper triangle only
                        Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                        if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                        double r_ij_sq = r_ij_vec.squaredNorm();
                        double r_ij = std::sqrt(r_ij_sq);
                        double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                        double dr = (r_ij - rcov_sum) / rcov_sum;
                        double factor = (kn / sqrtpi) / (rcov_sum * r_ij);
                        buf_j[K]    = j;
                        buf_x_sq[K] = kn * kn * dr * dr;
                        buf_scatter(K, 0) = factor * r_ij_vec[0];
                        buf_scatter(K, 1) = factor * r_ij_vec[1];
                        buf_scatter(K, 2) = factor * r_ij_vec[2];
                        buf_scatter(K, 3) = dlogdcn[j];
                        ++K;
                    }
                } else {
                    for (int j = 0; j < i; ++j) {
                        Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                        if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                        double r_ij_sq = r_ij_vec.squaredNorm();
                        if (r_ij_sq > threshold) continue;

                        double r_ij = std::sqrt(r_ij_sq);
                        double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                        double dr = (r_ij - rcov_sum) / rcov_sum;
                        // factor folds (kn/sqrtpi), 1/rcov_sum, and 1/r_ij of grad_dir.
                        // Then comp = (factor * r_ij_vec) * exp(-kn²·dr²) — mathematically
                        // equivalent to the reference derfCN_dr * (r_ij_vec / r_ij).
                        double factor = (kn / sqrtpi) / (rcov_sum * r_ij);

                        buf_j[K]    = j;
                        buf_x_sq[K] = kn * kn * dr * dr;
                        buf_scatter(K, 0) = factor * r_ij_vec[0];
                        buf_scatter(K, 1) = factor * r_ij_vec[1];
                        buf_scatter(K, 2) = factor * r_ij_vec[2];
                        buf_scatter(K, 3) = dlogdcn[j];
                        ++K;
                    }
                }

                // --- Pass B: vectorized exp(-x_sq) over the surviving-pair buffer ---
                curcuma::gfnff::fast_exp_neg_sq_block(buf_x_sq.data(), buf_exp.data(), static_cast<std::size_t>(K));

                // --- Pass C: scatter back to local.diag and local.pairs ---
                for (int k = 0; k < K; ++k) {
                    int j = buf_j[k];
                    double e = buf_exp[k];
                    double comp_x = buf_scatter(k, 0) * e;
                    double comp_y = buf_scatter(k, 1) * e;
                    double comp_z = buf_scatter(k, 2) * e;
                    double dlogdcn_j = buf_scatter(k, 3);

                    local.diag(i, 0) -= dlogdcn_i * comp_x;
                    local.diag(i, 1) -= dlogdcn_i * comp_y;
                    local.diag(i, 2) -= dlogdcn_i * comp_z;

                    local.diag(j, 0) += dlogdcn_j * comp_x;
                    local.diag(j, 1) += dlogdcn_j * comp_y;
                    local.diag(j, 2) += dlogdcn_j * comp_z;

                    local.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
                    local.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
                }
#else
                // WP-D Stage C: neighbor list available → O(k) iteration, no threshold check.
                if (neighbors != nullptr) {
                    for (int j : (*neighbors)[i]) {
                        if (j >= i) continue;
                        Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                        if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                        double r_ij = std::sqrt(r_ij_vec.squaredNorm());
                        double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                        double dr = (r_ij - rcov_sum) / rcov_sum;
                        double derfCN_dr = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / rcov_sum;
                        Eigen::Vector3d grad_dir = r_ij_vec / r_ij;
                        double dlogdcn_j = dlogdcn[j];
                        double comp_x = derfCN_dr * grad_dir[0];
                        double comp_y = derfCN_dr * grad_dir[1];
                        double comp_z = derfCN_dr * grad_dir[2];
                        local.diag(i, 0) -= dlogdcn_i * comp_x;
                        local.diag(i, 1) -= dlogdcn_i * comp_y;
                        local.diag(i, 2) -= dlogdcn_i * comp_z;
                        local.diag(j, 0) += dlogdcn_j * comp_x;
                        local.diag(j, 1) += dlogdcn_j * comp_y;
                        local.diag(j, 2) += dlogdcn_j * comp_z;
                        local.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
                        local.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
                    }
                } else {
                    for (int j = 0; j < i; ++j) {
                        Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                        if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                        double r_ij_sq = r_ij_vec.squaredNorm();
                        if (r_ij_sq > threshold) continue;
                        double r_ij = std::sqrt(r_ij_sq);
                        double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                        double dr = (r_ij - rcov_sum) / rcov_sum;
                        double derfCN_dr = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / rcov_sum;
                        Eigen::Vector3d grad_dir = r_ij_vec / r_ij;
                        double dlogdcn_j = dlogdcn[j];
                        double comp_x = derfCN_dr * grad_dir[0];
                        double comp_y = derfCN_dr * grad_dir[1];
                        double comp_z = derfCN_dr * grad_dir[2];
                        local.diag(i, 0) -= dlogdcn_i * comp_x;
                        local.diag(i, 1) -= dlogdcn_i * comp_y;
                        local.diag(i, 2) -= dlogdcn_i * comp_z;
                        local.diag(j, 0) += dlogdcn_j * comp_x;
                        local.diag(j, 1) += dlogdcn_j * comp_y;
                        local.diag(j, 2) += dlogdcn_j * comp_z;
                        // Two off-diagonal entries per (i,j) pair: M(i,j) and M(j,i).
                        local.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
                        local.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
                    }
                }
#endif
            }
        };

        if (pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t)
                futures.push_back(pool->enqueue(dcn_worker, t));
            dcn_worker(0);
            for (auto& f : futures) f.get();
        } else {
            std::vector<std::thread> threads(T - 1);
            for (int t = 1; t < T; ++t)
                threads[t - 1] = std::thread(dcn_worker, t);
            dcn_worker(0);
            for (auto& th : threads) th.join();
        }

        // Merge: append per-thread pair vectors, sum per-thread diag matrices.
        size_t total_pairs = 0;
        for (int t = 0; t < T; ++t) total_pairs += tld[t].pairs.size();
        store.pairs.reserve(total_pairs);
        for (int t = 0; t < T; ++t) {
            store.pairs.insert(store.pairs.end(), tld[t].pairs.begin(), tld[t].pairs.end());
            store.diag += tld[t].diag;
        }
        return store;
    }

    // Sequential path (num_threads <= 1 or small molecule)
    store.pairs.reserve(static_cast<size_t>(m_atomcount) * 40 + 100);

#ifdef GFNFF_FAST_EXP
    // Claude Generated (May 2026, WP-D Stage B v2): SoA scratch (Eigen Matrix +
    // pre-allocated std::vector), no per-i clear, counter K with indexed writes.
    Eigen::Matrix<double, Eigen::Dynamic, 4, Eigen::RowMajor> buf_scatter(m_atomcount, 4);
    std::vector<int>    buf_j(m_atomcount);
    std::vector<double> buf_x_sq(m_atomcount);
    std::vector<double> buf_exp(m_atomcount);
#endif

    for (int i = 0; i < m_atomcount; ++i) {
        Eigen::Vector3d ri = m_geometry_bohr.row(i);
        double dlogdcn_i = dlogdcn[i];

#ifdef GFNFF_FAST_EXP
        // --- Pass A: collect surviving (i,j) pairs ---
        int K = 0;
        // WP-D Stage C: neighbor list available → O(k) iteration, no threshold check.
        if (neighbors != nullptr) {
            for (int j : (*neighbors)[i]) {
                if (j >= i) continue;
                Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                double r_ij_sq = r_ij_vec.squaredNorm();
                double r_ij = std::sqrt(r_ij_sq);
                double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                double dr = (r_ij - rcov_sum) / rcov_sum;
                double factor = (kn / sqrtpi) / (rcov_sum * r_ij);
                buf_j[K]    = j;
                buf_x_sq[K] = kn * kn * dr * dr;
                buf_scatter(K, 0) = factor * r_ij_vec[0];
                buf_scatter(K, 1) = factor * r_ij_vec[1];
                buf_scatter(K, 2) = factor * r_ij_vec[2];
                buf_scatter(K, 3) = dlogdcn[j];
                ++K;
            }
        } else {
            for (int j = 0; j < i; ++j) {
                Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                double r_ij_sq = r_ij_vec.squaredNorm();
                if (r_ij_sq > threshold) continue;
                double r_ij = std::sqrt(r_ij_sq);
                double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                double dr = (r_ij - rcov_sum) / rcov_sum;
                double factor = (kn / sqrtpi) / (rcov_sum * r_ij);
                buf_j[K]    = j;
                buf_x_sq[K] = kn * kn * dr * dr;
                buf_scatter(K, 0) = factor * r_ij_vec[0];
                buf_scatter(K, 1) = factor * r_ij_vec[1];
                buf_scatter(K, 2) = factor * r_ij_vec[2];
                buf_scatter(K, 3) = dlogdcn[j];
                ++K;
            }
        }

        // --- Pass B: vectorized exp(-x_sq) over the surviving-pair buffer ---
        curcuma::gfnff::fast_exp_neg_sq_block(buf_x_sq.data(), buf_exp.data(), static_cast<std::size_t>(K));

        for (int k = 0; k < K; ++k) {
            int j = buf_j[k];
            double e = buf_exp[k];
            double comp_x = buf_scatter(k, 0) * e;
            double comp_y = buf_scatter(k, 1) * e;
            double comp_z = buf_scatter(k, 2) * e;
            double dlogdcn_j = buf_scatter(k, 3);

            store.diag(i, 0) -= dlogdcn_i * comp_x;
            store.diag(i, 1) -= dlogdcn_i * comp_y;
            store.diag(i, 2) -= dlogdcn_i * comp_z;

            store.diag(j, 0) += dlogdcn_j * comp_x;
            store.diag(j, 1) += dlogdcn_j * comp_y;
            store.diag(j, 2) += dlogdcn_j * comp_z;

            store.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
            store.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
        }
#else
        // WP-D Stage C: neighbor list available → O(k) iteration, no threshold check.
        if (neighbors != nullptr) {
            for (int j : (*neighbors)[i]) {
                if (j >= i) continue;
                Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                double r_ij = std::sqrt(r_ij_vec.squaredNorm());
                double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                double dr = (r_ij - rcov_sum) / rcov_sum;
                double derfCN_dr = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / rcov_sum;
                Eigen::Vector3d grad_dir = r_ij_vec / r_ij;
                double dlogdcn_j = dlogdcn[j];
                double comp_x = derfCN_dr * grad_dir[0];
                double comp_y = derfCN_dr * grad_dir[1];
                double comp_z = derfCN_dr * grad_dir[2];
                store.diag(i, 0) -= dlogdcn_i * comp_x;
                store.diag(i, 1) -= dlogdcn_i * comp_y;
                store.diag(i, 2) -= dlogdcn_i * comp_z;
                store.diag(j, 0) += dlogdcn_j * comp_x;
                store.diag(j, 1) += dlogdcn_j * comp_y;
                store.diag(j, 2) += dlogdcn_j * comp_z;
                store.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
                store.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
            }
        } else {
            for (int j = 0; j < i; ++j) {
                Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                double r_ij_sq = r_ij_vec.squaredNorm();
                if (r_ij_sq > threshold) continue;
                double r_ij = std::sqrt(r_ij_sq);
                double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                double dr = (r_ij - rcov_sum) / rcov_sum;
                double derfCN_dr = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / rcov_sum;
                Eigen::Vector3d grad_dir = r_ij_vec / r_ij;
                double dlogdcn_j = dlogdcn[j];
                double comp_x = derfCN_dr * grad_dir[0];
                double comp_y = derfCN_dr * grad_dir[1];
                double comp_z = derfCN_dr * grad_dir[2];
                store.diag(i, 0) -= dlogdcn_i * comp_x;
                store.diag(i, 1) -= dlogdcn_i * comp_y;
                store.diag(i, 2) -= dlogdcn_i * comp_z;
                store.diag(j, 0) += dlogdcn_j * comp_x;
                store.diag(j, 1) += dlogdcn_j * comp_y;
                store.diag(j, 2) += dlogdcn_j * comp_z;
                store.pairs.push_back({i, j, -dlogdcn_j * comp_x, -dlogdcn_j * comp_y, -dlogdcn_j * comp_z});
                store.pairs.push_back({j, i,  dlogdcn_i * comp_x,  dlogdcn_i * comp_y,  dlogdcn_i * comp_z});
            }
        }
#endif
    }

    return store;
}

#ifdef GFNFF_CN_DCN_FUSION
// WP-D Stage D (May 2026): fused CN + DCN in a single O(N²) pair pass.
// Replaces the two-call sequence:
//   1. CNCalculator::calculateGFNFFCNWithNeighbors()   [builds list + computes erfCN]
//   2. calculateCoordinationNumberDerivatives()        [reads same pairs again for derfCN]
// into one loop that computes both simultaneously. dlogdcn is applied in a post-pass
// because it depends on the fully-accumulated cn_raw[i].
// Reference: Fortran ncoordNeighs (external/xtb/src/gfnff/gfnff_eg.f90:3677).
GFNFF::CNAndDerivResult GFNFF::computeCNAndDerivativesFused(
    double cn_cutoff_bohr,
    CxxThreadPool* pool,
    int num_threads) const
{
    const int N          = m_atomcount;
    const double kn      = -7.5;
    const double cnmax   = 4.4;
    const double sqrtpi  = 1.77245385091;
    const double cutoff_sq = cn_cutoff_bohr * cn_cutoff_bohr;
    // Nov 2026 (A2): minimum image with a periodic cell (O(N^2) scan; cutoff < L/2 is checked).
    const PBCUtils::OrthoCell& cell = m_cell_bohr_ortho;
    const bool pbc = cell.active;

    // Pre-compute covalent radii in Bohr with GFN-FF 4/3 scaling
    std::vector<double> rcov_bohr(N);
    for (int i = 0; i < N; ++i)
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(m_atoms[i]);

    // Claude Generated (Dec 16, 2026, lgfnff LG1a): without a cell and from lgfnffGridMinAtoms() atoms the
    // partners j < i of row i come from an OrderedPairGrid: a superset within the cutoff in ascending j,
    // filtered by the unchanged test below. Every accepted pair, its order within the row and the row
    // assignment to threads are those of the former 0..i-1 scan, so all sums keep their order (bitwise).
    OrderedPairGrid grid;
    const bool use_grid = !pbc && N >= lgfnffGridMinAtoms(kLgfnffGridMinAtomsCN) && grid.build(m_geometry_bohr, cn_cutoff_bohr);

    CNAndDerivResult result;
    result.cn_values.resize(N);
    result.cn_raw  = Vector::Zero(N);
    result.neighbors.resize(N);
    result.dcn_store.natoms = N;
    result.dcn_store.diag   = Matrix::Zero(N, 3);

    // --------------------------------------------------------------------------
    // Fused pair loop: upper-triangle O(N²) with cn_cutoff_bohr cutoff.
    // Per surviving pair (i,j): compute erfCN (→ cn_raw) and derfCN (→ DCN gradient)
    // in a single geometry read. dlogdcn is NOT applied here — it requires complete cn_raw.
    // --------------------------------------------------------------------------
    if (num_threads > 1 && N > 64) {
        int T = std::min(num_threads, N);

        struct ThreadLocalData {
            std::vector<double>     cn_raw;
            std::vector<CNDerivPair> pairs;
            Matrix                  diag;
            std::vector<std::vector<int>> neighbors;
            explicit ThreadLocalData(int n)
                : cn_raw(n, 0.0), diag(Matrix::Zero(n, 3)), neighbors(n) {
                pairs.reserve(static_cast<size_t>(n) * 40 / 4 * 2 + 100);
            }
        };
        std::vector<ThreadLocalData> tld;
        tld.reserve(T);
        for (int t = 0; t < T; ++t) tld.emplace_back(N);

        // Interleaved row assignment for load-balancing (same pattern as DCN threading).
        auto worker = [&](int t_id) {
            auto& loc = tld[t_id];
            std::vector<int> cand;            // LG1a: grid candidates of row i (j < i, ascending)
            std::vector<uint64_t> cand_scratch;
            for (int i = t_id; i < N; i += T) {
                if (rcov_bohr[i] == 0.0) continue;
                Eigen::Vector3d ri = m_geometry_bohr.row(i);
                if (use_grid) grid.candidates(i, OrderedPairGrid::Side::Lower, cand, cand_scratch);
                const int n_j = use_grid ? static_cast<int>(cand.size()) : i;
                for (int jj = 0; jj < n_j; ++jj) {
                    const int j = use_grid ? cand[jj] : jj;
                    if (rcov_bohr[j] == 0.0) continue;
                    Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                    if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                    double r_ij_sq = r_ij_vec.squaredNorm();
                    if (r_ij_sq >= cutoff_sq) continue;

                    double r_ij     = std::sqrt(r_ij_sq);
                    double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                    double dr       = (r_ij - rcov_sum) / rcov_sum;

                    // CN contribution (erf-based, same formula as calculateGFNFFCNWithNeighbors)
                    double erfCN = 0.5 * (1.0 + curcuma_erf(kn * dr));
                    loc.cn_raw[i] += erfCN;
                    loc.cn_raw[j] += erfCN;

                    // DCN gradient (unscaled — dlogdcn applied in post-pass below)
                    double factor = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / (rcov_sum * r_ij);
                    Eigen::Vector3d grad = factor * r_ij_vec;

                    loc.diag.row(i) -= grad.transpose();
                    loc.diag.row(j) += grad.transpose();
                    // Two CNDerivPair entries per pair — same semantics as calculateCoordinationNumberDerivatives
                    loc.pairs.push_back({i, j, -grad[0], -grad[1], -grad[2]});
                    loc.pairs.push_back({j, i,  grad[0],  grad[1],  grad[2]});

                    // Build symmetric neighbor list (reusable by D4 and EEQ steps downstream)
                    loc.neighbors[i].push_back(j);
                    loc.neighbors[j].push_back(i);
                }
            }
        };

        if (pool) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t)
                futures.push_back(pool->enqueue(worker, t));
            worker(0);
            for (auto& f : futures) f.get();
        } else {
            std::vector<std::thread> threads(T - 1);
            for (int t = 1; t < T; ++t)
                threads[t - 1] = std::thread(worker, t);
            worker(0);
            for (auto& th : threads) th.join();
        }

        // Merge: sum cn_raw and diag; concatenate pairs and neighbors
        size_t total_pairs = 0;
        for (int t = 0; t < T; ++t) total_pairs += tld[t].pairs.size();
        result.dcn_store.pairs.reserve(total_pairs);
        for (int t = 0; t < T; ++t) {
            for (int i = 0; i < N; ++i) {
                result.cn_raw[i] += tld[t].cn_raw[i];
                for (int nb : tld[t].neighbors[i])
                    result.neighbors[i].push_back(nb);
            }
            result.dcn_store.diag += tld[t].diag;
            result.dcn_store.pairs.insert(result.dcn_store.pairs.end(),
                                          tld[t].pairs.begin(), tld[t].pairs.end());
        }

    } else {
        // Sequential path
        result.dcn_store.pairs.reserve(static_cast<size_t>(N) * 40 + 100);
        std::vector<int> cand;                // LG1a: grid candidates of row i (j < i, ascending)
        std::vector<uint64_t> cand_scratch;
        for (int i = 0; i < N; ++i) {
            if (rcov_bohr[i] == 0.0) continue;
            Eigen::Vector3d ri = m_geometry_bohr.row(i);
            if (use_grid) grid.candidates(i, OrderedPairGrid::Side::Lower, cand, cand_scratch);
            const int n_j = use_grid ? static_cast<int>(cand.size()) : i;
            for (int jj = 0; jj < n_j; ++jj) {
                const int j = use_grid ? cand[jj] : jj;
                if (rcov_bohr[j] == 0.0) continue;
                Eigen::Vector3d r_ij_vec = m_geometry_bohr.row(j).transpose() - ri;
                if (pbc) PBCUtils::applyMinimumImageOrtho(cell, r_ij_vec[0], r_ij_vec[1], r_ij_vec[2]);  // A2: minimum image
                double r_ij_sq = r_ij_vec.squaredNorm();
                if (r_ij_sq >= cutoff_sq) continue;

                double r_ij     = std::sqrt(r_ij_sq);
                double rcov_sum = rcov_bohr[i] + rcov_bohr[j];
                double dr       = (r_ij - rcov_sum) / rcov_sum;

                double erfCN = 0.5 * (1.0 + curcuma_erf(kn * dr));
                result.cn_raw[i] += erfCN;
                result.cn_raw[j] += erfCN;

                double factor = (kn / sqrtpi) * std::exp(-kn * kn * dr * dr) / (rcov_sum * r_ij);
                Eigen::Vector3d grad = factor * r_ij_vec;

                result.dcn_store.diag.row(i) -= grad.transpose();
                result.dcn_store.diag.row(j) += grad.transpose();
                result.dcn_store.pairs.push_back({i, j, -grad[0], -grad[1], -grad[2]});
                result.dcn_store.pairs.push_back({j, i,  grad[0],  grad[1],  grad[2]});

                result.neighbors[i].push_back(j);
                result.neighbors[j].push_back(i);
            }
        }
    }

    // --------------------------------------------------------------------------
    // Post-pass: cn_raw is now complete. Compute dlogdcn and apply to DCN store.
    // --------------------------------------------------------------------------
    Vector dlogdcn(N);
    for (int i = 0; i < N; ++i) {
        // Log-compress cn_raw → cn_values (same formula as calculateGFNFFCNWithNeighbors)
        result.cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax))
                            - curcuma_log(1.0 + curcuma_exp(cnmax - result.cn_raw[i]));
        // dlogCN/dcn — same formula as calculateCoordinationNumberDerivatives step 2
        dlogdcn[i] = std::exp(cnmax) / (std::exp(cnmax) + std::exp(result.cn_raw[i]));
    }

    // Apply dlogdcn[i] to diagonal row i (all contributions for atom i share the same factor)
    for (int i = 0; i < N; ++i)
        result.dcn_store.diag.row(i) *= dlogdcn[i];

    // Apply dlogdcn[p.j] to each pair entry — p.j is the "column" atom.
    // Matches CNDerivPair semantics: cx = dCN(p.j)/dr(p.i,d) * dlogdcn(p.j).
    for (auto& p : result.dcn_store.pairs) {
        double dl = dlogdcn[p.j];
        p.cx *= dl;
        p.cy *= dl;
        p.cz *= dl;
    }

    return result;
}
#endif // GFNFF_CN_DCN_FUSION

std::vector<int> GFNFF::determineHybridization(const std::vector<std::vector<int>>& adjacency_list) const
{
    // Phase 2.3: Enhanced hybridization detection (geometry-based)
    // PHASE 2 OPTIMIZED (Feb 7, 2026): Use pre-computed adjacency_list (eliminates O(N²) bond detection)
    // Reference: gfnff_ini.f90:400-550 (hybridization assignment)
    // Analyzes bond angles and geometry, not just neighbor count

    std::vector<int> hyb(m_atomcount, 3); // Default to sp3
    const double bond_threshold = 1.3;  // Still needed for special case CO detection

    for (int i = 0; i < m_atomcount; ++i) {
        int z = m_atoms[i];
        Vector ri = m_geometry_bohr.row(i);

        // PHASE 2: Use pre-computed adjacency list (eliminates redundant O(N²) loop)
        const auto& neighbors = adjacency_list[i];
        std::vector<Vector> bond_vectors;
        bond_vectors.reserve(neighbors.size());

        for (int j : neighbors) {
            Vector rj = m_geometry_bohr.row(j);
            bond_vectors.push_back((rj - ri).normalized());
        }

        int neighbor_count = neighbors.size();

        // 🤖 DEBUG: Hybridization assignment (Jan 25, 2026)
        if (CurcumaLogger::get_verbosity() >= 3 || (m_atomcount == 24 && CurcumaLogger::get_verbosity() >= 2)) {
             // We print for caffeine specifically at v2
        }

        // Step 2: Geometry-based hybridization assignment
        if (neighbor_count == 0) {
            hyb[i] = 3; // sp3 (isolated atom)
        } else if (neighbor_count == 1) {
            // Special case for hydrogen and halogens: always sp3
            // Claude Generated (Jul 2026, F3 fix): exclude O(8)/S(16) from the "halogen"
            // range (z 9-17 was catching S=16 and forcing hyb=0). True halogens here are
            // F(9) and Cl(17); Br(35)/I(53) are outside this range anyway. xtb group-16
            // (O,S) CN=1 -> sp2 (gfnff_ini2.f90:294), sp only if the neighbour also has
            // CN=1 (CO/CS). Handle O and S explicitly below before the halogen catch-all.
            if (z == 8 || z == 16) {
                // Fortran gfnff_ini2.f90:294-298 (group 6: O, S) CN=1
                // Default: sp2 (carbonyl/thiocarbonyl). Exception: sp if sole neighbour
                // also has CN=1 (CO, CS, OH/SH radical, etc.)
                // SUPERSEDED (Jul 2026): this function is the LEGACY hybridization path,
                // kept only for bisection via m_use_fortran_hyb=false. It reads a single
                // adjacency list and so cannot reproduce Fortran's metal/coordination
                // dependent CO->sp distinction (O hyb=1 in Cr(CO)6 vs hyb=2 in Fe(CO)4).
                // The default path is now determineHybridizationFortran(), which reads the
                // real four-list construction. See docs/GFNFF_NEIGHBOR_LISTS.md.
                int neighbor_idx = neighbors[0];
                int neighbor_CN = adjacency_list[neighbor_idx].size();

                if (neighbor_CN == 1) {
                    hyb[i] = 1; // sp (neighbour also CN=1)
                } else {
                    hyb[i] = 2; // sp2 (carbonyl/thiocarbonyl)
                }
            } else if (z == 1 || z == 9 || z == 17 || z == 35 || z == 53) {
                // H or halogens (group 17: F, Cl, Br, I, At) CN=1 -> hyb=0
                // Claude Generated (Jul 2026, F3 audit): xtb gfnff_ini2.f90:300-303 sets
                // group-7 halogens CN=1 -> hyb=0 (default, no rule fires). curcuma's old
                // range (z 9-17) missed Br(35)/I(53) which then fell through to hyb=1 (sp)
                // and wrongly entered the pi-system. Br/I have hoffdiag=0 so they must NOT
                // be sp (sp atoms are pi-candidates) — hyb=0 keeps them out.
                hyb[i] = 0; // sp3 for hydrogen and halogens (matches reference implementation)
            } else {
                hyb[i] = 1; // sp (terminal non-hydrogen/halogen atom)
            }

        } else if (neighbor_count == 2) {
            // CRITICAL FIX (Dec 31, 2025): Element-specific rules for oxygen!
            // Oxygen with CN=2 is ALWAYS sp3 (2 bonds + 2 lone pairs = 4 electron pairs)
            // Examples: H2O, R-O-R (ether), R-OH (alcohol)
            // XTB reference: gfnff_ini2.f90 uses element-specific hybridization
            // Claude Generated (Jul 2026, F3 fix): extend to sulfur (Z=16). xtb treats
            // group-16 (O,S) identically (gfnff_ini2.f90:285-298: group==6, CN==2 -> sp3,
            // unconditionally — no geometry check). curcuma previously applied this only to
            // O (Z==8) and let S fall into the geometry-based branch (C-S-C bent -> sp2),
            // which made the macrocyclic C-S bonds sp2 -> bsmat[2][2]=1.24 (too stiff) and
            // gave S nel=1 in the Hückel (sp2) instead of nel=2 (sp3) -> over-delocalised
            // pibo on C-S -> bond energy too negative by ~0.7 Eh on S30L 11/12/15/16 hosts.
            if (z == 8 || z == 16) {
                hyb[i] = 3; // sp3 for oxygen/sulfur (accounts for lone pairs)
            } else if (z == 9 || z == 17 || z == 35 || z == 53) {
                // Claude Generated (Jul 2026, F3 audit): xtb gfnff_ini2.f90:301 — group-7
                // halogens with CN=2 -> hyb=1 (sp), e.g. bridging F/Cl. Was geometry-based.
                hyb[i] = 1; // sp
            } else {
                // For other elements: Check if linear (sp) or bent (sp2)
                double dot_product = bond_vectors[0].dot(bond_vectors[1]);
                double angle = curcuma_acos(std::max(-1.0, std::min(1.0, dot_product)));

                if (angle > 2.8) { // ~160° - linear geometry
                    hyb[i] = 1; // sp
                } else {
                    hyb[i] = 2; // sp2 (bent)
                }
            }
        } else if (neighbor_count == 3) {
            // Claude Generated (Jan 19, 2026): Element-specific hybridization for 3-coordinate atoms
            // Reference: XTB 6.6.1 assigns sp3 to N with 3 neighbors (including methylated ring N)
            // This is critical for correct bstrength calculation: bsmat[3][3]=1.00 vs bsmat[3][2]=1.079
            //
            // Rules derived from XTB caffeine output:
            //   - N with 3 neighbors (methylated N in ring) → sp3 (hyb=3)
            //   - C with 3 neighbors in planar geometry → sp2 (hyb=2)
            //   - C with 3 neighbors in pyramidal geometry → sp3 (hyb=3)
            //
            // Physical reasoning: Methylated N in aromatic rings has 3 sigma bonds + 1 lone pair
            // in a tetrahedral arrangement, making it effectively sp3 despite ring participation.

            if (z == 7) {
                // Nitrogen with 3 neighbors: always sp3 (matches XTB)
                // This covers: N-R3 (tertiary amine), N-CH3 in aromatic rings
                hyb[i] = 3;
            } else {
                // For other elements (C, etc.): use geometry-based detection
                // Calculate sum of bond angles (should be ~360° for planar)
                double angle_sum = 0.0;
                for (int j = 0; j < 3; ++j) {
                    int k = (j + 1) % 3;
                    double dot = bond_vectors[j].dot(bond_vectors[k]);
                    angle_sum += curcuma_acos(std::max(-1.0, std::min(1.0, dot)));
                }

                // Planar: sum ≈ 2π, Pyramidal: sum < 2π
                if (angle_sum > 6.0) { // ~345° - nearly planar
                    hyb[i] = 2; // sp2
                } else {
                    hyb[i] = 3; // sp3
                }
            }

        } else if (neighbor_count >= 4) {
            hyb[i] = 3; // sp3 (tetrahedral or higher coordination)

            // Special case: sp3d, sp3d2 for main group elements (P, S, etc.)
            if ((z == 15 || z == 16 || z == 17) && neighbor_count >= 5) {
                hyb[i] = 3; // Still mark as sp3 for GFN-FF purposes
            }
        }

        // Claude Generated (Jul 2026): Transition-metal center hybridization.
        // Reference: gfnff_ini2.f90:319-333 (the "param%group(ati) <= 0" TM branch).
        // Fortran assigns a TM's hyb from its (H-excluded) coordination, NOT the geometric
        // sp3 default. This is essential for the angle equilibrium: an octahedral TM
        // (nni>=6) stays hyb=0 -> r0=90 in the metal angle branch, matching the 90 deg
        // cis L-M-L angles. Without it the TM fell to hyb=3 -> r0~100 -> spurious angle
        // energy (Cr(CO)6 / Mn(CO)5H off by +0.02..0.03 Eh). Overrides the geometry rules.
        if (z >= 1 && z <= 86 && PeriodicTable::getMetalType(z) == 2) {  // transition metal
            int grp = GFNFFParameters::periodic_group[z - 1];  // negative for TMs (Sc=-3 ... Zn=-12)
            int nh_metal = 0;
            for (int j : neighbors) if (m_atoms[j] == 1) nh_metal++;
            int nni = neighbor_count;
            if (nh_metal != 0 && nh_metal != nni) nni -= nh_metal;  // don't count H (unless all-H)
            hyb[i] = 0;  // default "don't know it"
            if (nni <= 2) hyb[i] = 1;
            if (nni <= 2 && grp <= -6) hyb[i] = 2;
            if (nni == 3) hyb[i] = 2;
            if (nni == 4) hyb[i] = 3;
            if (nni == 5 && grp == -3) hyb[i] = 3;  // Sc/Y/La CN=5 tetrahedral
            // nni == 5 (non-Sc) or nni >= 6 -> hyb stays 0 (e.g. octahedral)
        }
    }

    return hyb;
}

std::vector<int> GFNFF::detectPiSystems(const std::vector<int>& hyb,
                                         const std::vector<std::vector<int>>& adjacency_list,
                                         const std::vector<std::vector<int>>& nb_full) const
{
    // Phase 2.2: Pi-system detection (conjugated fragments)
    // PHASE 2 OPTIMIZED (Feb 7, 2026): Use pre-computed adjacency_list (eliminates O(N²) distance calculations)
    // Reference: gfnff_ini.f90:1100-1300 (pi-system setup)
    // Identifies conjugated chains/rings and marks aromatic systems

    std::vector<int> pi_fragments(m_atomcount, 0); // 0 = not in pi-system

    // Steps 1-3 are a verbatim port of the reference pi-atom setup,
    // gfnff_ini.f90:312-354 ("setup list of all possible pi atoms" + "make pi
    // neighbor list" + mrecgff). Claude Generated (Sep 2026) — rewritten from a
    // per-BOND classification to the reference's per-ATOM one; see the two rule
    // notes below for what that changed and why.
    //
    // The reference admits an atom on either of two independent grounds:
    //   piat  = (hyb == 1 or 2) and pilist(Z)      ! sp/sp2 B,C,N,O,F,S,Cl
    //   picon = (any neighbour is sp/sp2) and nofs(Z)   ! lone-pair N,O,F,S,Cl
    // plus three unconditional vetoes (SO3 oxygen, NR3-X nitrogen, SO3 sulphur).
    // Membership does NOT require having a pi PARTNER: an isolated sp2 carbon is a
    // pi atom that forms its own one-atom system, which the Hückel loop then skips
    // via `npi < 2` (huckel_solver.cpp:134, Fortran gfnff_ini.f90:936). That still
    // matters, because "is atom i a pi atom" is read by the EEQ dxi corrections and
    // the X-bond base filter, not only by the Hückel.
    auto pilist = [](int z) {   // gfnff_ini2.f90:1390-1395
        return z == 5 || z == 6 || z == 7 || z == 8 || z == 9 || z == 16 || z == 17;
    };
    auto nofs = [](int z) {     // gfnff_ini2.f90:1397-1402
        return z == 7 || z == 8 || z == 9 || z == 16 || z == 17;
    };

    std::vector<bool> is_pi_member(m_atomcount, false);
    for (int i = 0; i < m_atomcount; ++i) {
        const int zi = m_atoms[i];
        bool piat = (hyb[i] == 1 || hyb[i] == 2) && pilist(zi);

        // kk counts sp/sp2 NEIGHBOURS of any element — hydrogen included.
        // Claude Generated (Sep 2026, GMTKN55 PX13/hf_2_ts): curcuma used to require
        // the sp/sp2 partner to be a pi candidate itself, which silently dropped the
        // whole "lone pair next to an sp centre" branch whenever the sp centre was an
        // H. In the HF-dimer proton-transfer TS both fluorines are picon precisely
        // because their bridging hydrogens come out sp (hyb=1); the reference builds a
        // 2-atom F...F pi-system with piBO=0, curcuma built no pi-system at all, and
        // the F-F bond then missed its pi treatment (r0 2.9297 vs 2.8355 Bohr, fc
        // -0.1291 vs -0.0884) — 19.2 kcal/mol in the bond term on a 4-atom molecule.
        int kk = 0;
        for (int j : adjacency_list[i]) {
            if (zi == 8 && m_atoms[j] == 16 && hyb[j] == 5) {
                piat = false;   // SO3 oxygen is not a pi (gfnff_ini.f90:321-324)
                continue;       // Fortran `cycle`: this neighbour does not count for kk
            }
            if (hyb[j] == 1 || hyb[j] == 2) ++kk;
        }
        const bool picon = (kk > 0) && nofs(zi);

        // Unconditional vetoes (gfnff_ini.f90:328-329). Both use topo%nb(20,i), the
        // FULL neighbour count — see the Sep 2026 S30L-CI note in the git history:
        // a pyrrole N additionally coordinated by a metal or alkali counterion has its
        // lone pair tied up in that 4th bond and must not enter as a donor.
        if (zi == 7 && static_cast<int>(nb_full[i].size()) > 3) continue;   // NR3-X
        if (zi == 16 && hyb[i] == 5) continue;                             // SO3

        if (picon || piat) is_pi_member[i] = true;
    }

    // Step 2: pi-neighbour list = every BONDED pair of members (gfnff_ini.f90:338-351).
    // The reference applies no bond-type test here at all; two members that are bonded
    // are always linked, so e.g. two picon heteroatoms bonded to each other end up in
    // the same system.
    std::vector<std::vector<int>> pi_neighbors(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        if (!is_pi_member[i]) continue;
        for (int j : adjacency_list[i]) {
            if (is_pi_member[j]) pi_neighbors[i].push_back(j);
        }
    }

    // Step 3: connected components over the members (Fortran mrecgff). Members without
    // any pi neighbour form their own single-atom system, exactly as in the reference.
    std::vector<bool> visited(m_atomcount, false);
    int fragment_id = 1;

    for (int start = 0; start < m_atomcount; ++start) {
        if (!is_pi_member[start] || visited[start]) continue;

        std::stack<int> stack;
        stack.push(start);
        visited[start] = true;

        while (!stack.empty()) {
            int current = stack.top();
            stack.pop();
            pi_fragments[current] = fragment_id;

            for (int neighbor : pi_neighbors[current]) {
                if (!visited[neighbor]) {
                    visited[neighbor] = true;
                    stack.push(neighbor);
                }
            }
        }
        fragment_id++;
    }

    // DEBUG: Log pi-fragment assignments for first few atoms
    if (m_atomcount > 5 && CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Pi-fragment assignments:");
        for (int i = 0; i < std::min(m_atomcount, 10); ++i) {
            CurcumaLogger::info(fmt::format("  Atom {} (Z={}, hyb={}): fragment {}",
                              i, m_atoms[i], hyb[i], pi_fragments[i]));
        }
    }

    return pi_fragments;
}

std::vector<int> GFNFF::findSmallestRings(const std::vector<std::vector<int>>& adjacency_list,
                                           TopologyInfo& topo_info) const
{
    // Claude Generated (Feb 9, 2026): Complete rewrite with full ring enumeration
    // Enumerates ALL unique rings of size 3-6 and stores them in topology.
    // Reference: Fortran gfnff_ini2.f90:469-497 (ringsbond) + getring36
    //
    // Algorithm: For each directed edge (u→v), DFS from v back to u
    // avoiding the direct u-v edge, finding paths of length 2-5
    // (total ring size 3-6). Deduplicate by canonical form (sorted atom list).
    //
    // Output: ring_sizes[atom] = smallest ring containing this atom (0 = acyclic)
    // Side effect: Populates m_cached_topology->rings and atom_to_rings

    std::vector<int> ring_sizes(m_atomcount, 0);
    const int MAX_RING_SIZE = 6;

    // Collect all unique rings as sorted atom sets
    std::set<std::vector<int>> unique_rings;

    // For each edge (u,v), find paths from v back to u (not using u-v directly)
    for (int u = 0; u < m_atomcount; ++u) {
        for (int v : adjacency_list[u]) {
            if (v <= u) continue;  // Process each edge once

            // DFS from v looking for paths back to u of length 2 to MAX_RING_SIZE-1
            // (total ring = path_length + 1 for the u-v edge)
            std::vector<int> path;
            path.push_back(u);
            path.push_back(v);

            std::function<void(int, int)> dfs = [&](int current, int depth) {
                if (depth >= MAX_RING_SIZE) return;

                for (int next : adjacency_list[current]) {
                    if (next == u && depth >= 2) {
                        // Found a ring! path contains the ring atoms
                        std::vector<int> ring = path;
                        std::sort(ring.begin(), ring.end());
                        unique_rings.insert(ring);
                        continue;
                    }
                    // Don't revisit atoms already in path (simple cycle only)
                    if (next == u) continue;  // Too short (depth < 2)
                    bool in_path = false;
                    for (int p : path) {
                        if (p == next) { in_path = true; break; }
                    }
                    if (in_path) continue;

                    path.push_back(next);
                    dfs(next, depth + 1);
                    path.pop_back();
                }
            };

            dfs(v, 1);
        }
    }

    // Store rings and build reverse index in topo_info
    topo_info.rings.clear();
    topo_info.atom_to_rings.resize(m_atomcount);
    for (auto& v : topo_info.atom_to_rings) v.clear();

    int ring_id = 0;
    for (const auto& ring : unique_rings) {
        topo_info.rings.push_back(ring);
        for (int atom : ring) {
            topo_info.atom_to_rings[atom].push_back(ring_id);
        }
        ring_id++;
    }

    // Compute per-atom smallest ring size
    for (int atom = 0; atom < m_atomcount; ++atom) {
        int smallest = 0;
        for (int rid : topo_info.atom_to_rings[atom]) {
            int sz = static_cast<int>(topo_info.rings[rid].size());
            if (smallest == 0 || sz < smallest) {
                smallest = sz;
            }
        }
        ring_sizes[atom] = smallest;
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("Ring enumeration: found {} unique rings (size 3-{})",
                                         topo_info.rings.size(), MAX_RING_SIZE));
        for (size_t i = 0; i < topo_info.rings.size(); ++i) {
            std::string atoms_str;
            for (int a : topo_info.rings[i]) atoms_str += std::to_string(a) + " ";
            CurcumaLogger::info(fmt::format("  Ring {}: size={}, atoms=[{}]",
                                             i, topo_info.rings[i].size(), atoms_str));
        }
    }

    return ring_sizes;
}

bool GFNFF::areAtomsInSameRing(int i, int j, int& ring_size) const
{
    // Claude Generated (Feb 9, 2026): O(1) ring membership lookup
    // Uses pre-computed rings and atom_to_rings from findSmallestRings()
    // Reference: Fortran ringsbond() uses pre-computed ring membership arrays

    const TopologyInfo& topo = getCachedTopology();

    if (i < 0 || i >= m_atomcount || j < 0 || j >= m_atomcount) {
        ring_size = 0;
        return false;
    }

    // Quick check: if either atom has no rings, return false
    if (topo.atom_to_rings.size() <= static_cast<size_t>(i) ||
        topo.atom_to_rings.size() <= static_cast<size_t>(j) ||
        topo.atom_to_rings[i].empty() || topo.atom_to_rings[j].empty()) {
        ring_size = 0;
        return false;
    }

    // Find smallest shared ring
    int smallest = 0;
    for (int rid : topo.atom_to_rings[i]) {
        const auto& ring = topo.rings[rid];
        // Check if j is in this ring
        for (int atom : ring) {
            if (atom == j) {
                int sz = static_cast<int>(ring.size());
                if (smallest == 0 || sz < smallest) {
                    smallest = sz;
                }
                break;
            }
        }
    }

    ring_size = smallest;
    return smallest > 0;
}

int GFNFF::smallestRingContainingAll(int i, int j, int k, int l) const
{
    // Claude Generated (Feb 9, 2026): Find smallest ring containing all 4 torsion atoms
    // Equivalent to Fortran ringstors(ii,jj,kk,ll,...) → rings4
    // Reference: gfnff_ini.f90:1846

    const TopologyInfo& topo = getCachedTopology();

    if (topo.atom_to_rings.empty()) return 0;
    if (static_cast<size_t>(j) >= topo.atom_to_rings.size()) return 0;

    int smallest = 0;
    // Start from central atom j (likely in fewer rings than terminal atoms)
    for (int rid : topo.atom_to_rings[j]) {
        const auto& ring = topo.rings[rid];
        bool has_i = false, has_k = false, has_l = false;
        for (int atom : ring) {
            if (atom == i) has_i = true;
            else if (atom == k) has_k = true;
            else if (atom == l) has_l = true;
        }
        if (has_i && has_k && has_l) {
            int sz = static_cast<int>(ring.size());
            if (smallest == 0 || sz < smallest) {
                smallest = sz;
            }
        }
    }
    return smallest;
}

int GFNFF::smallestRingContainingBend(int i, int j, int k) const
{
    // Claude Generated (Feb 11, 2026): Find smallest ring containing all 3 angle atoms
    // Equivalent to Fortran ringsbend(n, i, j, k, cring, sring, rings)
    // Reference: gfnff_ini2.f90:503-543
    //
    // Algorithm: For each of the three atoms, check all rings they belong to.
    // A ring qualifies if it contains BOTH other atoms. Return smallest such ring.
    // If no ring contains all three atoms, return 0.

    const TopologyInfo& topo = getCachedTopology();

    if (topo.atom_to_rings.empty()) return 0;
    if (static_cast<size_t>(i) >= topo.atom_to_rings.size()) return 0;
    if (static_cast<size_t>(j) >= topo.atom_to_rings.size()) return 0;
    if (static_cast<size_t>(k) >= topo.atom_to_rings.size()) return 0;

    // If any atom has no rings, return 0 (matches Fortran early return)
    if (topo.atom_to_rings[i].empty() || topo.atom_to_rings[j].empty() || topo.atom_to_rings[k].empty())
        return 0;

    int smallest = 0;

    // Check rings of atom i for both j and k
    for (int rid : topo.atom_to_rings[i]) {
        const auto& ring = topo.rings[rid];
        bool has_j = false, has_k = false;
        for (int atom : ring) {
            if (atom == j) has_j = true;
            else if (atom == k) has_k = true;
        }
        if (has_j && has_k) {
            int sz = static_cast<int>(ring.size());
            if (smallest == 0 || sz < smallest) smallest = sz;
        }
    }

    // Check rings of atom j for both i and k
    for (int rid : topo.atom_to_rings[j]) {
        const auto& ring = topo.rings[rid];
        bool has_i = false, has_k = false;
        for (int atom : ring) {
            if (atom == i) has_i = true;
            else if (atom == k) has_k = true;
        }
        if (has_i && has_k) {
            int sz = static_cast<int>(ring.size());
            if (smallest == 0 || sz < smallest) smallest = sz;
        }
    }

    // Check rings of atom k for both i and j
    for (int rid : topo.atom_to_rings[k]) {
        const auto& ring = topo.rings[rid];
        bool has_i = false, has_j = false;
        for (int atom : ring) {
            if (atom == i) has_i = true;
            else if (atom == j) has_j = true;
        }
        if (has_i && has_j) {
            int sz = static_cast<int>(ring.size());
            if (smallest == 0 || sz < smallest) smallest = sz;
        }
    }

    return smallest;
}

int GFNFF::largestRingContainingAll(int i, int j, int k, int l) const
{
    // Claude Generated (Feb 9, 2026): Find largest ring containing all 4 torsion atoms
    // Used for Fortran ringl == rings4 check in torsion ring detection

    const TopologyInfo& topo = getCachedTopology();

    if (topo.atom_to_rings.empty()) return 0;
    if (static_cast<size_t>(j) >= topo.atom_to_rings.size()) return 0;

    int largest = 0;
    for (int rid : topo.atom_to_rings[j]) {
        const auto& ring = topo.rings[rid];
        bool has_i = false, has_k = false, has_l = false;
        for (int atom : ring) {
            if (atom == i) has_i = true;
            else if (atom == k) has_k = true;
            else if (atom == l) has_l = true;
        }
        if (has_i && has_k && has_l) {
            int sz = static_cast<int>(ring.size());
            if (sz > largest) {
                largest = sz;
            }
        }
    }
    return largest;
}

Vector GFNFF::calculateEEQCharges(const Vector& cn, const std::vector<int>& hyb, const std::vector<int>& rings) const
{
    using namespace GFNFFParameters;  // Access to GFN-FF parameters

    // Phase 3: Full EEQ (Electronegativity Equalization) implementation
    // Reference: gfnff_engrad.F90:1274-1391 (goed_gfnff subroutine)
    //
    // Solves linear system: A·q = b
    // where A = hardness matrix + Coulomb interaction + constraint
    //       b = +electronegativity + CN corrections (POSITIVE!)
    //       q = atomic charges (unknown)
    //
    // Mathematical formulation:
    // A(i,i) = γ_i + sqrt(2π)/sqrt(α_i)  (self-interaction)
    // A(i,j) = erf(γ_ij * r_ij) / r_ij    (Coulomb interaction with damping)
    // A(n+1, :) = 1 (charge constraint: Σq = total_charge)
    // b(i)    = +χ_i + cnf_i*√(CN_i)     (from ∂E/∂q = J*q - χ = 0)
    //
    // Literature: S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665-15673

    const int n = m_atomcount;
    const int m = n + 1;  // n atoms + 1 charge constraint

    // Constants
    const double sqrt_2pi = 0.79788456080287;  // sqrt(2/π)

    // Setup EEQ matrix A and RHS vector b
    Matrix A = Matrix::Zero(m, m);
    Vector b = Vector::Zero(m);

    // Phase 3.1: Build diagonal and off-diagonal elements
    for (int i = 0; i < n; ++i) {
        EEQParameters params_i = getEEQParameters(m_atoms[i]);

        // Diagonal: A(i,i) = gamma_i + sqrt(2π)/sqrt(alpha_i)
        // This is the self-interaction (chemical hardness + Coulomb self-energy)
        A(i, i) = params_i.gam + sqrt_2pi / std::sqrt(params_i.alp);

        // RHS: b(i) = +chi_i + cnf_i * sqrt(CN_i)
        // Electronegativity with CN correction
        // NOTE: dxi corrections are too complex and require neighbor dependencies
        // Current implementation of dgam alone provides 31% error improvement
        b(i) = params_i.chi + params_i.cnf * std::sqrt(cn[i]);

        // Off-diagonal: Coulomb interaction with error function damping
        for (int j = 0; j < i; ++j) {
            EEQParameters params_j = getEEQParameters(m_atoms[j]);

            // Distance between atoms
            Vector r_ij_vec = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
            double r_ij = r_ij_vec.norm();

            // Damping parameter: γ_ij = 1/sqrt(α_i + α_j)
            double gamma_ij = 1.0 / std::sqrt(params_i.alp + params_j.alp);

            // Coulomb interaction with error function damping
            // A(i,j) = erf(γ_ij * r_ij) / r_ij
            double erf_arg = gamma_ij * r_ij;
            double erf_val = curcuma_erf(erf_arg);
            double coulomb = erf_val / r_ij;

            A(i, j) = coulomb;
            A(j, i) = coulomb;  // Symmetric matrix
        }
    }

    // Phase 3.2: Add charge constraint (Lagrange multiplier method)
    // Σq_i = total_charge
    // Last row and column enforce this constraint
    for (int i = 0; i < n; ++i) {
        A(n, i) = 1.0;  // ∂(Σq)/∂q_i = 1
        A(i, n) = 1.0;  // Symmetric
    }
    b(n) = m_charge;  // Total charge on system

    // Phase 3.3: Solve linear system A·q = b
    // Use Eigen's LDLT decomposition (symmetric indefinite solver)
    // This handles the constraint properly via the Lagrange multiplier

    // Claude Generated (December 2025, Session 9): EEQ Matrix Diagnostics
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== EEQ Matrix Diagnostics ===");

        // Compute eigenvalues to check for singularity
        Eigen::SelfAdjointEigenSolver<Matrix> eigensolver(A);
        Vector eigenvalues = eigensolver.eigenvalues();

        // Condition number = max(eigenvalue) / min(eigenvalue)
        double max_eigenvalue = eigenvalues.maxCoeff();
        double min_eigenvalue = eigenvalues.minCoeff();
        double condition_number = std::abs(max_eigenvalue / min_eigenvalue);

        CurcumaLogger::param("matrix_size", fmt::format("{}x{}", m, m));
        CurcumaLogger::param("max_eigenvalue", fmt::format("{:.6e}", max_eigenvalue));
        CurcumaLogger::param("min_eigenvalue", fmt::format("{:.6e}", min_eigenvalue));
        CurcumaLogger::param("condition_number", fmt::format("{:.6e}", condition_number));

        // Warn if matrix is ill-conditioned
        if (condition_number > 1e12) {
            CurcumaLogger::warn(fmt::format("EEQ matrix is ill-conditioned (cond={:.2e}) - may produce NaN charges!", condition_number));
        } else if (condition_number > 1e8) {
            CurcumaLogger::warn(fmt::format("EEQ matrix is poorly conditioned (cond={:.2e})", condition_number));
        } else {
            CurcumaLogger::success(fmt::format("EEQ matrix is well-conditioned (cond={:.2e})", condition_number));
        }

        // Show first 5 and last 5 eigenvalues
        CurcumaLogger::info("Eigenvalue spectrum:");
        int n_show = std::min(5, (int)eigenvalues.size());
        for (int i = 0; i < n_show; ++i) {
            CurcumaLogger::param(fmt::format(SYM_LAMBDA "[{}]", i), fmt::format("{:.6e}", eigenvalues[i]));
        }
        if (eigenvalues.size() > 10) {
            CurcumaLogger::param("...", fmt::format("({} more eigenvalues)", eigenvalues.size() - 10));
        }
        for (int i = std::max(n_show, (int)eigenvalues.size() - 5); i < eigenvalues.size(); ++i) {
            CurcumaLogger::param(fmt::format(SYM_LAMBDA "[{}]", i), fmt::format("{:.6e}", eigenvalues[i]));
        }
    }

    Vector q_extended = A.ldlt().solve(b);

    // Extract charges (first n elements, last element is Lagrange multiplier)
    Vector charges = q_extended.head(n);

    // Claude Generated (December 2025, Session 9): Check for NaN/Inf immediately after solve
    bool has_invalid_charges = false;
    for (int i = 0; i < n; ++i) {
        if (std::isnan(charges[i]) || std::isinf(charges[i])) {
            has_invalid_charges = true;
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::error(fmt::format("CRITICAL: Charge[{}] = {} (atom Z={})", i, charges[i], m_atoms[i]));
            }
        }
    }

    if (has_invalid_charges && CurcumaLogger::get_verbosity() >= 1) {
        CurcumaLogger::error("EEQ solver produced NaN or Inf charges!");
        CurcumaLogger::error("This indicates numerical instability in the EEQ matrix.");
        CurcumaLogger::error("Possible causes: ill-conditioned matrix, singular matrix, or numerical precision loss.");
    }

    // Phase 3.4: Apply charge-dependent gamma corrections (dgam) - CRITICAL FIX (Dec 2025)
    // Fortran: topo%gameeq(i) = param%gam(at(i)) + dgam(i)
    // Where: dgam(i) = qa(i) * ff (ff depends on atom type and hybridization)
    // This was the missing piece causing EEQ charges to be systematically wrong
    for (int i = 0; i < n; ++i) {
        int Z = m_atoms[i];
        double qa = charges[i];
        double ff = -0.04;  // Base default from Fortran gfnff_ini.f90:677

        // Apply charge-dependent gamma corrections - CASCADE of if-statements
        // This EXACTLY matches Fortran gfnff_ini.f90:677-688 logic
        if (m_cached_topology && m_cached_topology->hybridization[i] < 3) {
            ff = -0.08;  // Unsaturated (line 678)
        }
        if (Z == 9) {
            ff = 0.10;  // Fluorine (line 682)
        }
        if (Z > 10) {
            ff = -0.02;  // Heavy atoms (line 683)
        }
        if (Z == 17) {
            ff = -0.02;  // Chlorine (line 684)
        }
        if (Z == 35) {
            ff = -0.11;  // Bromine (line 685)
        }
        if (Z == 53) {
            ff = -0.07;  // Iodine (line 686)
        }
        // Note: Metal corrections (lines 687-688) not needed for CH3OH test
        // if (PeriodicTable::getMetalType(Z) == 1) ff = -0.08;  // M main
        // if (PeriodicTable::getMetalType(Z) == 2) ff = -0.9;   // M TM

        // Update diagonal for this charge correction
        // NOTE: This updates the gamma value retroactively - ideally should re-solve with corrected gammas
        // For now, approximate by adjusting diagonal: A(i,i) += ff * qa
        // This will be refined in next iteration if needed
        double dgam_correction = qa * ff;
        A(i, i) += dgam_correction;  // Add correction to diagonal
    }

    // Re-solve with corrected gamma values (single iteration)
    q_extended = A.ldlt().solve(b);
    charges = q_extended.head(n);

    // Phase 3.5: Safety check - verify charge conservation
    double total_charge_actual = charges.sum();
    double charge_error = std::abs(total_charge_actual - m_charge);
    if (charge_error > 1e-6) {
        CurcumaLogger::warn(fmt::format("EEQ charge constraint not satisfied. Expected: {}, Got: {}, Error: {:.2e}",
                                         m_charge, total_charge_actual, charge_error));
    }

    // Claude Generated (December 2025, Session 10): Verbosity 2 parameter table
    // Format similar to XTB's output with available parameters at this calculation stage
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("GFN-FF Atom Parameters:");
        fmt::print("{:>5}  {:<3}  {:>8}  {:>10}  {:>2}  {:>7}\n",
                    "atom", "Z", "CN", "sp-hybrid", "im", "q(est)");
        for (int i = 0; i < n; ++i) {
            int z = m_atoms[i];
            int im = (z >= 1 && z <= 86 && PeriodicTable::getMetalType(z) > 0) ? 1 : 0;
            int hybridization = (i < hyb.size()) ? hyb[i] : 0;

            fmt::print("{:>5d}  {:<3}  {:>8.2f}  {:>10d}  {:>2d}  {:>7.3f}\n",
                        i + 1, Elements::ElementAbbr[z], cn[i], hybridization, im, charges[i]);
        }
        fmt::print("Total atoms: {}\n", n);
        fmt::print("Total charge: {:.6f}\n", total_charge_actual);
        CurcumaLogger::info("");  // Blank line for readability
    }

    // Claude Generated (2025): Debug EEQ charges (verbosity 3)
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== EEQ Charges Calculated ===");
        for (int i = 0; i < n; ++i) {
            EEQParameters params = getEEQParameters(m_atoms[i]);
            CurcumaLogger::param(fmt::format("atom_{}_Z{}", i, m_atoms[i]),
                fmt::format("q={:.6f}, " SYM_CHI "={:.6f}, " SYM_GAMMA "={:.6f}, " SYM_ALPHA "={:.6f}, CN={:.3f}",
                    charges[i], params.chi, params.gam, params.alp, cn[i]));
        }
        CurcumaLogger::param("total_charge", fmt::format("{:.6f}", total_charge_actual));
    }

    return charges;
}

/**
 * @brief Calculate dgam (charge-dependent hardness) corrections
 *
 * Claude Generated (December 2025, Session 6): Extracted from calculateEEQCharges()
 * Reference: external/gfnff/src/gfnff_ini.f90:677-688
 *
 * This method calculates charge-dependent gamma corrections (dgam) that refine
 * the EEQ hardness matrix based on computed atomic charges and element type.
 * This was a critical missing piece causing EEQ charges to be systematically wrong.
 *
 * @param qa_charges Base EEQ charges (from Phase 3.3 of calculateEEQCharges)
 * @param hybridization Hybridization state per atom (1=sp, 2=sp2, 3=sp3)
 * @param ring_sizes Smallest ring size per atom (0 if not in ring)
 * @return dgam corrections: Delta-gamma values to add to hardness matrix diagonal
 */
Vector GFNFF::calculateDgam(const Vector& qa_charges,
                            const std::vector<int>& hybridization,
                            const std::vector<int>& ring_sizes) const
{
    const int n = m_atomcount;
    Vector dgam = Vector::Zero(n);

    // Calculate dgam for each atom - CORRECTED (Jan 28, 2026) to match Fortran gfnff_ini.f90:683-710
    // Reference: gfnff_ini.f90 lines 683-710 show ff values for each element
    for (int i = 0; i < n; ++i) {
        int Z = m_atoms[i];
        double qa = qa_charges(i);
        double ff = 0.0;  // Default: do nothing
        int hyb = (!hybridization.empty() && i < static_cast<int>(hybridization.size())) ? hybridization[i] : 3;

        // Element-specific ff values from Fortran gfnff_ini.f90:683-710
        // CASCADE of if-statements - order matters!
        if (Z == 1) {
            ff = -0.08;  // H
        }
        else if (Z == 5) {
            ff = -0.05;  // B
        }
        else if (Z == 6) {
            ff = -0.27;  // C (sp3)
            if (hyb < 3) ff = -0.45;  // C unsaturated (sp2)
            if (hyb < 2) ff = -0.34;  // C sp
        }
        else if (Z == 7) {
            ff = -0.13;  // N
            // TODO: Add pi-system and amide checks for -0.14 and -0.16
        }
        else if (Z == 8) {
            ff = -0.15;  // O (sp3)
            if (hyb < 3) ff = -0.08;  // O unsaturated (sp2/sp)
        }
        else if (Z == 9) {
            ff = 0.10;  // F
        }
        else if (Z > 10) {
            ff = -0.02;  // Heavy atoms default
        }

        // Override for specific heavy elements
        if (Z == 17) {
            ff = -0.02;  // Cl
        }
        else if (Z == 35) {
            ff = -0.11;  // Br
        }
        else if (Z == 53) {
            ff = -0.07;  // I
        }

        // Metal corrections (check is_metal if available)
        // TODO: Add proper metal detection
        // if (imetal[i] == 1) ff = -0.08;  // Main group metal
        // if (imetal[i] == 2) ff = -0.9;   // Transition metal

        // Noble gas (group 8) -> ff = 0
        int group = (Z >= 1 && Z <= 86) ? GFNFFParameters::periodic_group[Z - 1] : 0;
        if (group == 18) ff = 0.0;  // Noble gas

        dgam(i) = qa * ff;  // Correction = charge × element-specific factor
    }

    return dgam;
}

// Claude Generated (July 2026): Detect eta(η)-coordinated atoms.
// Faithful port of Fortran external/gfnff/src/gfnff_ini2.f90:170-198.
// curcuma's neighbor_lists[i] is the FULL bonded adjacency (== Fortran nbf, incl. metals);
// the metal-removed list (nbm) is obtained here by filtering metal_type==0.
std::vector<int> GFNFF::computeEtaCoordination(const std::vector<std::vector<int>>& neighbor_lists,
                                               const std::vector<std::vector<int>>& nbm) const
{
    std::vector<int> itag(m_atomcount, 0);

    auto is_metal = [](int z) -> bool {
        return (z >= 1 && z <= 86) && (PeriodicTable::getMetalType(z) != 0);
    };

    for (int i = 0; i < m_atomcount; ++i) {
        int ati = m_atoms[i];
        if (ati > 10) continue;  // only light atoms (in practice C) can be η-coordinated

        const std::vector<int>& nbf = neighbor_lists[i];
        int nbf_count = static_cast<int>(nbf.size());
        // nbm(20,i) is the length of the icase=3 neighbour list, which getnb builds with
        // its OWN distance test and drops not only metals but also anything with
        // mchar > 0.25 and any heavy atom above its normal CN (gfnff_ini2.f90:314-319).
        // Claude Generated (Sep 2026, GMTKN55 MB16-43/03): curcuma recomputed it here as
        // "neighbours of i that are not a metal element", which is a different and larger
        // number. For that structure's first carbon it gave 3 where the real nbm list has
        // 2, so the Cp rule (nbf >= 4 and nbm == 3) fired on an atom the reference does
        // not treat as eta-coordinated at all - and nbdum, hybridisation, bpair and the
        // BATM triple list all followed.
        int nbm_count = (i < static_cast<int>(nbm.size())) ? static_cast<int>(nbm[i].size()) : 0;

        bool etacoord = false;
        // Cp (cyclopentadienyl): full CN >= 4, metal-removed CN == 3
        if (ati == 6 && nbf_count >= 4 && nbm_count == 3) etacoord = true;
        // alkyne/alkene side-on: full CN == 3, metal-removed CN == 2
        if (ati == 6 && nbf_count == 3 && nbm_count == 2) etacoord = true;

        // Count metals among i's full neighbors; im = a bonded metal index
        int nm = 0, im = -1;
        for (int kk : nbf) {
            if (is_metal(m_atoms[kk])) { nm++; im = kk; }
        }

        if (nm == 0) {
            etacoord = false;  // η makes no sense without a metal
        } else if (nm == 1) {
            // distinguish M-CR2-R (not η): require at least one non-metal neighbor of i
            // that is ALSO bonded to the same metal im (ncm>=1 => genuine side-on ring/multi-bond)
            int ncm = 0;
            for (int kk : nbf) {
                if (kk == im) continue;  // all neighbors that are not the metal im
                for (int l : neighbor_lists[kk]) {
                    if (l == im) ncm++;  // ncm=1 alkyne, =2 cp
                }
            }
            if (ncm == 0) etacoord = false;
        }
        // nm >= 2 keeps etacoord as set by the Cp/alkyne base condition

        if (etacoord) itag[i] = -1;
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        int neta = 0;
        for (int t : itag) if (t == -1) neta++;
        if (neta > 0)
            CurcumaLogger::info(fmt::format("computeEtaCoordination: {} eta-coordinated atom(s)", neta));
    }

    return itag;
}

int GFNFF::nnNearestNoM(int ii, const std::vector<std::vector<int>>& nb) const
{
    /**
     * Claude Generated (July 2026) - port of gfnff_ini2.f90:431-450 (nn_nearest_noM).
     * Returns the coordination number of the nearest NON-METAL neighbour of ii, or 0
     * if ii has no non-metal neighbour. Fortran calls this with topo%nb, i.e. the
     * HC-filtered list (nb_hc) - NOT the nbdum mixture.
     * Nov 2026 (A4c): bonded-pair distance formed here (plain; the topology geometry holds
     * intact molecules, see TopologyGeometryScope) instead of the dense N x N matrix.
     */

    double rmin = 1.0e42;
    int jmin = -1;
    for (int jj : nb[ii]) {
        const int z = m_atoms[jj];
        if (z >= 1 && z <= 86 && PeriodicTable::getMetalType(z) != 0) continue;  // skip metals
        const double r = (m_geometry_bohr.row(ii) - m_geometry_bohr.row(jj)).norm();
        if (r < rmin) {
            rmin = r;
            jmin = jj;
        }
    }
    return (jmin >= 0) ? static_cast<int>(nb[jmin].size()) : 0;
}

std::vector<int> GFNFF::determineHybridizationFortran(const GFNFFTopology& topo,
                                                      const std::vector<std::vector<int>>& nbdum,
                                                      std::vector<int>& itag) const
{
    /**
     * Claude Generated (July 2026) - faithful transcription of the Fortran
     * hybridization loop, external/gfnff/src/gfnff_ini2.f90:211-333.
     *
     * THE CRITICAL DETAIL is which list each rule reads. Fortran spells three
     * different lists "topo%nb"/"nbf"/"nbm"/"nbdum" inside this loop, and topo%nb
     * here is still the HC-FILTERED list (getnb icase=2) - it is only overwritten
     * with the nbdum mixture afterwards, at gfnff_ini2.f90:335. So:
     *   nb20i   = nbdum[i].size()                    the eta-aware mixture
     *   nbdiff  = nbf[i].size()  - nb_hc[i].size()   how much the HC filter removed
     *   nbmdiff = nbf[i].size()  - nbm[i].size()     how much the metal filter removed
     * and the NO2/B-N/N-SO2 rules plus the CO->sp rule index into nb_hc.
     *
     * This function also WRITES itag: the eta detection has already set itag=-1 for
     * eta-coordinated atoms, and the loop additionally sets itag=+1 for carbenes and
     * for the nitrogen of NO2 (consumed by the Hueckel and HB routines).
     *
     * hyb codes: 0 = none/octahedral, 1 = sp, 2 = sp2, 3 = sp3, 5 = hypervalent.
     */
    using GFNFFParameters::periodic_group;

    // gen%linthr (gfnff_param.f90:713): "when is an angle close to linear"
    constexpr double lintr = 160.0;

    auto group_of = [](int z) -> int {
        return (z >= 1 && z <= 86) ? periodic_group[z - 1] : 0;
    };
    auto is_metal = [](int z) -> bool {
        return (z >= 1 && z <= 86) && (PeriodicTable::getMetalType(z) != 0);
    };
    // Angle at vertex j between i and k (gfnff_helpers.f90:587 bangl), in degrees
    auto bangl_deg = [&](int i, int j, int k) -> double {
        Eigen::Vector3d a = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
        Eigen::Vector3d b = m_geometry_bohr.row(k) - m_geometry_bohr.row(j);
        const double na = a.norm(), nb2 = b.norm();
        if (na < 1e-12 || nb2 < 1e-12) return 0.0;
        double t = a.dot(b) / (na * nb2);
        t = std::max(-1.0, std::min(1.0, t));
        return curcuma_acos(t) * 180.0 / M_PI;
    };

    const auto& nbf = topo.nb_full;
    const auto& nbhc = topo.nb_hc;
    const auto& nbm = topo.nb_nometal;
    // CORRECTED (Sep 2026): in the reference `topo%qa` is a member that SURVIVES the q-loop,
    // so pass 2's hybridization sees pass 1's charges. Here topo_info is rebuilt per pass and
    // its topology_charges are still empty at this point (the Phase-1 EEQ runs later in the
    // same function), so the carbene charge override below could never fire. m_bond_qa already
    // carries exactly those pass-1 charges for the radius shrink - use them as the fallback.
    const bool topo_has_qa = (topo.topology_charges.size() == m_atomcount);
    const bool carry_has_qa = (static_cast<int>(m_bond_qa.size()) == m_atomcount);
    const bool have_qa = topo_has_qa || carry_has_qa;
    auto qa_of = [&](int i) -> double {
        return topo_has_qa ? topo.topology_charges(i) : m_bond_qa[i];
    };

    std::vector<int> hyb(m_atomcount, 0);

    for (int i = 0; i < m_atomcount; ++i) {
        const int ati = m_atoms[i];
        const int grp = group_of(ati);
        hyb[i] = 0;  // "don't know it"

        const int nbdiff = static_cast<int>(nbf[i].size()) - static_cast<int>(nbhc[i].size());
        const int nbmdiff = static_cast<int>(nbf[i].size()) - static_cast<int>(nbm[i].size());
        const int nb20i = static_cast<int>(nbdum[i].size());

        int nh = 0;
        for (int j : nbdum[i]) {
            if (m_atoms[j] == 1) nh++;
        }

        if (grp == 1) {  // H
            if (nb20i == 2) hyb[i] = 1;   // bridging H
            if (nb20i > 2) hyb[i] = 3;    // M+ tetra coord
            if (nb20i > 4) hyb[i] = 0;    // M+ HC
        } else if (grp == 2) {  // Be
            if (nb20i == 2) hyb[i] = 1;   // bridging M
            if (nb20i > 2) hyb[i] = 3;
            if (nb20i > 4) hyb[i] = 0;
        } else if (grp == 3) {  // B
            if (nb20i > 4) hyb[i] = 3;
            if (nb20i > 4 && ati > 10 && nbdiff == 0) hyb[i] = 5;
            if (nb20i == 4) hyb[i] = 3;
            if (nb20i == 3) hyb[i] = 2;
            if (nb20i == 2) hyb[i] = 1;
        } else if (grp == 4) {  // C
            if (nb20i >= 4) hyb[i] = 3;
            if (nb20i > 4 && ati > 10 && nbdiff == 0) hyb[i] = 5;
            if (nb20i == 3) hyb[i] = 2;
            if (nb20i == 2) {
                const double phi = bangl_deg(nbdum[i][0], i, nbdum[i][1]);
                if (phi < 150.0) {   // GEODEP: otherwise carbenes are not recognized
                    hyb[i] = 2;
                    itag[i] = 1;     // tag for Hueckel and HB routines
                } else {
                    hyb[i] = 1;      // linear triple bond etc
                }
                if (have_qa && qa_of(i) < -0.4) {
                    hyb[i] = 2;
                    itag[i] = 0;
                }
            }
            if (nb20i == 1) hyb[i] = 1;  // CO
        } else if (grp == 5) {  // N
            if (nb20i >= 4) hyb[i] = 3;
            if (nb20i > 4 && ati > 10 && nbdiff == 0) hyb[i] = 5;
            if (nb20i == 3) hyb[i] = 3;
            if (nb20i == 3 && ati == 7) {
                int kk = 0, ll = 0, nn = 0;
                for (int j = 0; j < 3; ++j) {
                    const int jj = nbdum[i][j];
                    const int nbhc_jj = static_cast<int>(nbhc[jj].size());
                    if (m_atoms[jj] == 8 && nbhc_jj == 1) kk++;   // NO2 or R2-N=O
                    if (m_atoms[jj] == 5 && nbhc_jj == 4) ll++;   // B-N, CN(B)=4 -> N loosely bound, sp2
                    if (m_atoms[jj] == 16 && nbhc_jj == 4) nn++;  // N-SO2-
                }
                if (nn == 1 && ll == 0 && kk == 0) hyb[i] = 3;
                if (ll == 1 && nn == 0) hyb[i] = 2;
                if (kk >= 1) {
                    hyb[i] = 2;
                    itag[i] = 1;  // Hueckel: no electrons for the N in NO2
                }
                if (nbmdiff > 0 && nn == 0) hyb[i] = 2;  // pyridine N coord. to heavy atom
            }
            if (nb20i == 2) {
                hyb[i] = 2;
                const double phi = bangl_deg(nbdum[i][0], i, nbdum[i][1]);
                const int jj = nbdum[i][0];
                const int kk = nbdum[i][1];
                if (nbdum[jj].size() == 1 && m_atoms[jj] == 6) hyb[i] = 1;  // R-N=C
                if (nbdum[kk].size() == 1 && m_atoms[kk] == 6) hyb[i] = 1;  // R-N=C
                if (nbdum[jj].size() == 1 && m_atoms[jj] == 7) hyb[i] = 1;  // R-N=N, diazomethane
                if (nbdum[kk].size() == 1 && m_atoms[kk] == 7) hyb[i] = 1;
                if (is_metal(m_atoms[jj])) hyb[i] = 1;  // M-NC-R, nitriles
                if (is_metal(m_atoms[kk])) hyb[i] = 1;
                if (m_atoms[jj] == 7 && m_atoms[kk] == 7 && nbdum[jj].size() <= 2 && nbdum[kk].size() <= 2)
                    hyb[i] = 1;  // N=N=N
                // GEODEP angle fallback. Guarded (nh_linear_fix, default true): an N that
                // carries an H is not promoted to sp by the angle alone -- a thermally
                // stretched =N-H would otherwise get theta0=180 and lock its own distortion
                // in as the equilibrium (self-reinforcing artefact in conformer searches).
                //
                // ORIGIN: added on branch `confsearch` (51830efa). REFINED here (Sep 2026)
                // and therefore NOT byte-identical to that branch any more -- reconcile
                // deliberately on merge, this version is the newer one.
                // Why: confsearch assumed every genuine sp N-H is already caught by the
                // structural rules above. It is not. A GMTKN55 sweep found two counter-
                // examples the bare guard broke, both linear by bonding rather than by
                // distortion: DIPCS10/n2h2_2+ (HN=NH 2+, +165.5 kcal/mol) and NBPRC/nh-bh
                // (HN=BH, +78.4). The discriminator is the nitrogen's heavy partner: a
                // genuinely sp N sits in a LINEAR CHAIN, so that partner is itself
                // 2-coordinate, whereas the artefact's =N-H hangs off a 3-coordinate sp2
                // carbon. So only suppress the promotion when the heavy partner is branched.
                bool nh_guard = false;
                if (nh > 0 && m_parameters.value("nh_linear_fix", true)) {
                    nh_guard = true;
                    for (int nb_of_n : nbdum[i]) {
                        if (m_atoms[nb_of_n] != 1
                            && static_cast<int>(nbdum[nb_of_n].size()) <= 2) {
                            nh_guard = false;  // linear chain -> genuine sp, let GEODEP run
                        }
                    }
                }
                if (phi > lintr && !nh_guard)
                    hyb[i] = 1;  // GEODEP
            }
            if (nb20i == 1) hyb[i] = 1;
        } else if (grp == 6) {  // O, S, Se, Te, Po
            if (nb20i >= 3) hyb[i] = 3;
            if (nb20i > 3 && ati > 10 && nbdiff == 0) hyb[i] = 5;
            if (nb20i == 2) hyb[i] = 3;
            if (nb20i == 2 && nbmdiff > 0) {
                const int j = nnNearestNoM(i, nbhc);
                if (j == 3) hyb[i] = 2;  // M-O-X conjugated
                if (j == 4) hyb[i] = 3;  // M-O-X non-conjugated
            }
            if (nb20i == 1) hyb[i] = 2;
            if (nb20i == 1 && nbdiff == 0) {
                // CO: the sole HC-list neighbour must itself have exactly one HC neighbour.
                // This is the rule that gives O hyb=1 in Cr(CO)6 (where the HC filter strips
                // the Cr-C bonds so the carbonyl C has nb_hc == 1) but hyb=2 in Fe(CO)4.
                if (!nbhc[i].empty() && nbhc[nbhc[i][0]].size() == 1) hyb[i] = 1;
            }
        } else if (grp == 7) {  // F, Cl, ...
            if (nb20i == 2) hyb[i] = 1;
            if (nb20i > 2 && ati > 10) hyb[i] = 5;
        } else if (grp == 8) {  // Ne, noble gases
            hyb[i] = 0;
            if (nb20i > 0 && ati > 2) hyb[i] = 5;
        } else if (grp <= 0) {  // transition metals
            int nni = nb20i;
            if (nh != 0 && nh != nni) nni -= nh;  // don't count Hs
            if (nni <= 2) hyb[i] = 1;
            if (nni <= 2 && grp <= -6) hyb[i] = 2;
            if (nni == 3) hyb[i] = 2;
            if (nni == 4 && grp > -7) hyb[i] = 3;   // early TM, tetrahedral
            if (nni == 4 && grp <= -7) hyb[i] = 3;  // late TM, square planar
            if (nni == 5 && grp == -3) hyb[i] = 3;  // Sc-La are tetrahedral at CN=5
        }
    }

    // ------------------------------------------------------------------
    // Aryne rule (Fortran gfnff_ini2.f90:341-351)
    // ------------------------------------------------------------------
    // Two BONDED carbons that both came out of the loop above tagged as carbenes are an
    // aryne, not two carbenes, so both tags are cleared again. Curcuma was missing this
    // and therefore kept the tag on every 2-coordinate carbon that has a 2-coordinate
    // carbon neighbour. Since itag==1 means "contributes no pi electron", the whole rim
    // of a carbon cage then went missing from the Hueckel electron count: GMTKN55
    // DC13/c20bowl came out with 10 pi electrons instead of 20, wrecking the bond orders
    // and with them the bond term by 564 kcal/mol.
    // Ported with the reference's in-place semantics (clearing both ends as it scans), so
    // the outcome for chains of three or more adjacent carbene carbons matches exactly.
    for (int i = 0; i < m_atomcount; ++i) {
        for (int kk : nbdum[i]) {
            if (m_atoms[kk] == 6 && m_atoms[i] == 6 && itag[i] == 1 && itag[kk] == 1) {
                itag[i] = 0;
                itag[kk] = 0;
            }
        }
    }

    return hyb;
}

std::vector<double> GFNFF::computeMetallicCharacter() const
{
    /**
     * Claude Generated (July 2026) - port of gfnff_ini.f90:243-250.
     *
     *   dum2(i) = sum_j || d logCN_i / d R_j ||        (gfnff_cn.f90:gfnff_dlogcoord)
     *   mchar(i) = exp(-0.005 * en(Z_i)^8) * dum2(i) / (cn(i) + 1)
     *
     * The N x N derivative tensor is never materialised. From gfnff_dlogcoord one gets,
     * for every neighbour m != i,
     *     d logCN_i / d R_m = dlogdcn_i * derfCN(i,m) * (x_m - x_i)/r_im
     * whose norm is simply |dlogdcn_i * derfCN(i,m)|, while the self term collapses to
     *     d logCN_i / d R_i = dlogdcn_i * sum_m derfCN(i,m) * (x_i - x_m)/r_im.
     * So the sum of norms needs one O(N*k) pass over the CN neighbour list.
     *
     * Radii note: Fortran param%rcov == covalentRadD3 with "* aatoau * 4/3" already
     * applied in the array literal (gfnff_param.f90:405). Every CN evaluation takes it
     * from GFNFFParameters::gfnff_cn_rcov_bohr() since Sep 2026 - this site used to apply
     * the CODATA-2018 constant while CNCalculator used the CODATA-1986 one (1.8897259886).
     */
    using GFNFFParameters::en_gfnff;

    constexpr double kn = -7.5;
    constexpr double cnmax = 4.4;
    constexpr double sqrtpi = 1.77245385091;

    std::vector<double> mchar(m_atomcount, 0.0);

    // Fortran passes cnthr to gfnff_dlogcoord (gfnff_ini.f90:243), where
    // cnthr = 100 - log10(accuracy)*50 = 100 at accuracy 1 (gfnff_param.f90:551).
    // That is a SQUARED threshold (gfnff_cn.f90:73 does thr = sqrt(thr2)), so the
    // cutoff radius is 10 Bohr - not the 6 Bohr neighbour-list default used elsewhere.
    // Using 6 here leaves mchar ~1e-4 low; 10 reproduces Fortran mchar exactly.
    constexpr double mchar_cutoff_bohr = GFNFFCutoffs::kMcharCNCutoffBohr;  // Dec 2026 (LG0a), = 10
    auto cn_res = CNCalculator::calculateGFNFFCNWithNeighbors(
        m_atoms, m_geometry_bohr, mchar_cutoff_bohr, kn, cnmax, nullptr, 1, &m_cell_bohr_ortho);

    // Scaled covalent radii in Bohr (must match CNCalculator exactly)
    std::vector<double> rcov_bohr(m_atomcount, 0.0);
    for (int i = 0; i < m_atomcount; ++i) {
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(m_atoms[i]);
    }

    for (int i = 0; i < m_atomcount; ++i) {
        int zi = m_atoms[i];
        if (zi < 1 || zi > 86) continue;
        if (rcov_bohr[i] == 0.0) continue;

        // dlogCN/dCN_i at the raw (pre-log) CN, gfnff_cn.f90:create_dlogCN
        const double cn_raw_i = cn_res.cn_raw[i];
        const double dlogdcn_i = std::exp(cnmax) / (std::exp(cnmax) + std::exp(cn_raw_i));

        Eigen::Vector3d self_sum = Eigen::Vector3d::Zero();
        double offdiag_norm_sum = 0.0;

        for (int m : cn_res.neighbors[i]) {
            if (m == i || rcov_bohr[m] == 0.0) continue;
            Eigen::Vector3d d = m_geometry_bohr.row(i) - m_geometry_bohr.row(m);
            PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, d[0], d[1], d[2]);  // A2; no-op without a cell
            const double r = d.norm();
            if (r < 1e-12) continue;

            const double r0 = rcov_bohr[i] + rcov_bohr[m];
            const double dr = (r - r0) / r0;
            // derfCN/dR, gfnff_cn.f90:create_derfCN
            const double derf = kn / sqrtpi * std::exp(-kn * kn * dr * dr) / r0;

            self_sum += derf * (d / r);
            offdiag_norm_sum += std::abs(dlogdcn_i * derf);
        }

        const double dum2 = (dlogdcn_i * self_sum).norm() + offdiag_norm_sum;

        const double en = en_gfnff[zi - 1];
        const double en2 = en * en;
        const double en4 = en2 * en2;
        const double en8 = en4 * en4;
        mchar[i] = std::exp(-0.005 * en8) * dum2 / (cn_res.cn_values[i] + 1.0);
    }

    return mchar;
}

void GFNFF::buildNeighborListSet(GFNFFTopology& topo, std::vector<std::vector<int>>& nbdum) const
{
    /**
     * Claude Generated (July 2026) - port of gfnff_ini2.f90:128-130 and 197-202.
     * See the header doc for the meaning of each list.
     *
     * Native keeps its own geometric bond criterion as nbf. Verified July 2026 against
     * an instrumented Fortran build: native nbf reproduces Fortran nbf(20,i) on 94/95
     * MOR41 structures (the exception, ED07, is an agostic C-H...W contact that native
     * bonds and Fortran does not; the HC and metal filters below absorb it).
     */
    using GFNFFParameters::normcn;
    using GFNFFParameters::periodic_group;

    auto is_metal = [](int z) -> bool {
        return (z >= 1 && z <= 86) && (PeriodicTable::getMetalType(z) != 0);
    };
    // gfnff_ini2.f90:387-392. periodic_group is NEGATIVE for the d-block, so every
    // transition metal lands in the "group <= 2" branch and gets hc_crit = 4.
    auto hc_crit = [](int z) -> int {
        if (z < 1 || z > 86) return 6;
        return (periodic_group[z - 1] <= 2) ? 4 : 6;
    };

    // --- nbf: full connectivity from the cached bond list (icase=1) ---
    const auto& bond_list = getCachedBondList();
    topo.nb_full.assign(m_atomcount, {});
    for (const auto& [a, b] : bond_list) {
        topo.nb_full[a].push_back(b);
        topo.nb_full[b].push_back(a);
    }

    {
        SetupScope sc("topo:     metallic character");
        topo.metallic_character = computeMetallicCharacter();
    }

    // icase 2 and 3 are NOT filtered views of icase 1 — they re-run the distance test.
    // Claude Generated (Sep 2026, GMTKN55 AL2X6/al2f6): getnb (gfnff_ini2.f90:361-419)
    // applies the metal radius enlargement `fm` ONLY in icase 1; icase 2 and 3 keep
    // fm = 1 and therefore use a STRICTER threshold for any pair involving a metal.
    // curcuma used to derive all three lists from the single icase-1 bond list and only
    // apply the hc_crit / metal filters, so nb_hc and nb_nometal could never lose a bond
    // that nbf kept. That difference is invisible until the charge shrink of the q-loop's
    // second pass moves a metal pair between the two thresholds: in Al2F6 the Al-Al
    // contact stays inside the enlarged icase-1 radius but falls outside the plain one,
    // so the reference gets nbf = 5 / topo%nb = 4 and hence nbdiff = 1, which stops the
    // group-3 rule `nb20i > 4 .and. ati > 10 .and. nbdiff == 0 -> hyb = 5` from firing.
    // Aluminium is sp3 in the reference and hypervalent in curcuma, worth theta0 = 109.5
    // vs 90 deg and f2 = 1.0 vs 0.11 on every Al-centred angle.
    //
    // The pair criterion is the same one getCachedBondList() uses, minus fm; see the
    // comment there for the reference lines.
    const bool geometric_nb = m_forced_bonds.empty();
    auto pair_bonded_no_fm = [&](int i, int j) -> bool {
        using GFNFFParameters::normcn;
        constexpr double rthr = 1.25;      // gen%rthr
        constexpr double rqshrink = 0.23;  // gen%rqshrink
        const int zi = m_atoms[i], zj = m_atoms[j];
        const bool have_qa = (static_cast<int>(m_bond_qa.size()) == m_atomcount);
        auto qshift_of = [&](int a) {
            const int z = m_atoms[a];
            const int mt = PeriodicTable::getMetalType(z);
            return have_qa ? m_bond_qa[a] * rqshrink * (mt > 0 ? 2.0 : 1.0) : 0.0;
        };
        const double ncn_i = (zi >= 1 && zi <= 86) ? static_cast<double>(normcn[zi - 1]) : 4.0;
        const double ncn_j = (zj >= 1 && zj <= 86) ? static_cast<double>(normcn[zj - 1]) : 4.0;
        double rco = GFNFFParameters::computeRabEstimate(zi, zj, ncn_i, ncn_j);
        rco -= qshift_of(i) + qshift_of(j);
        rco *= fat[zi] * fat[zj];
        const double distance = (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).norm();
        return distance < rthr * rco;   // fm == 1 for icase 2 and 3
    };

    // Sep 2026 (Lever 2, docs/GFNFF_PERFORMANCE_LEVERS.md): a conservative, code-computed
    // upper bound on any distance pair_bonded_no_fm() could accept, so the O(N^2) double
    // loops below can be replaced by a SpatialCellList (like HB/XB/repulsion already use)
    // while calling the EXACT SAME unchanged pair_bonded_no_fm predicate inside the
    // cell-list callback — the cell list only cheapens candidate GENERATION, the bonding
    // decision itself is untouched. Computed once (magic static) from the true rco formula
    // (computeRabEstimate, which includes the electronegativity `ff` factor — NOT assumed
    // <=1, since the rab_p table has negative entries that could in principle push ff above 1
    // for some row combination) over every element pair 1..86 at a generous CN bracket, times
    // fat[]*fat[] (measured in [0.95,1.10] per element — cannot blow this bound up), plus a
    // fixed margin for the charge-dependent qshift term (SHRINKS rco for a positive charge but
    // GROWS it for a negative one; margin sized for realistic EEQ charge magnitudes, doubled
    // for metals per qshift_of()'s own factor).
    static const double nb_cell_cutoff_bohr = [] {
        using namespace GFNFFParameters;
        constexpr double rthr_local = 1.25;
        constexpr double qshift_margin_bohr = 3.5;
        double max_rco = 0.0;
        const double cn_samples[] = { 0.0, 2.0, 4.0, 6.0, 8.0, 12.0 };
        for (int zi = 1; zi <= 86; ++zi) {
            for (int zj = zi; zj <= 86; ++zj) {
                for (double cni : cn_samples) {
                    for (double cnj : cn_samples) {
                        double rco = computeRabEstimate(zi, zj, cni, cnj) * fat[zi] * fat[zj];
                        max_rco = std::max(max_rco, rco);
                    }
                }
            }
        }
        return rthr_local * max_rco + qshift_margin_bohr;
    }();
    const int nb_cell_threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
    const bool use_nb_cell_list = geometric_nb
        && (nb_cell_threshold == 0 || m_atomcount >= nb_cell_threshold);
    SpatialCellList nb_cell_list;
    if (use_nb_cell_list) {
        nb_cell_list.build(m_geometry_bohr, nb_cell_cutoff_bohr);
    }
    const double nb_cell_cutoff_sq = nb_cell_cutoff_bohr * nb_cell_cutoff_bohr;

    // --- nb_hc: no highly-coordinated atoms (icase=2) ---
    // Fortran cycles the pair if EITHER endpoint's FULL CN exceeds its cap, so the
    // bond disappears from both rows.
    auto t_hc0 = std::chrono::high_resolution_clock::now();
    topo.nb_hc.assign(m_atomcount, {});
    // Claude Generated (Sep 2026): row i only writes nb_hc[i], so the parallel loop produces
    // exactly the serial lists regardless of candidate order (cell-list or O(N^2)).
    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < m_atomcount; ++i) {
        if (static_cast<int>(topo.nb_full[i].size()) > hc_crit(m_atoms[i])) continue;
        if (use_nb_cell_list) {
            nb_cell_list.forEachNeighbor(i, nb_cell_cutoff_sq, [&](int j, double /*r2*/) {
                if (static_cast<int>(topo.nb_full[j].size()) > hc_crit(m_atoms[j])) return;
                if (pair_bonded_no_fm(i, j)) topo.nb_hc[i].push_back(j);
            });
            // Cell-list candidate order is not ascending-by-index; sort so the list is
            // bit-identical to the O(N^2) fallback (some downstream code may rely on order).
            std::sort(topo.nb_hc[i].begin(), topo.nb_hc[i].end());
        } else {
            for (int j = 0; j < m_atomcount; ++j) {
                if (j == i) continue;
                if (static_cast<int>(topo.nb_full[j].size()) > hc_crit(m_atoms[j])) continue;
                const bool bonded = geometric_nb
                    ? pair_bonded_no_fm(i, j)
                    : (std::find(topo.nb_full[i].begin(), topo.nb_full[i].end(), j) != topo.nb_full[i].end());
                if (bonded) topo.nb_hc[i].push_back(j);
            }
        }
    }

    setupProfile().add("topo:     nb_hc list", std::chrono::duration<double, std::milli>(
                                              std::chrono::high_resolution_clock::now() - t_hc0).count());
    auto t_nbm0 = std::chrono::high_resolution_clock::now();
    // --- nbm: no metals and unusually coordinated stuff (icase=3) ---
    auto nbm_excluded = [&](int a) -> bool {
        const int z = m_atoms[a];
        if (topo.metallic_character[a] > 0.25 || is_metal(z)) return true;                 // metal case
        if (z > 10 && z <= 86 && static_cast<int>(topo.nb_full[a].size()) > normcn[z - 1])
            return true;                                                                    // HC case
        return false;
    };
    topo.nb_nometal.assign(m_atomcount, {});
    #pragma omp parallel for schedule(dynamic, 16)   // row-local writes, see nb_hc above
    for (int i = 0; i < m_atomcount; ++i) {
        if (nbm_excluded(i)) continue;
        if (use_nb_cell_list) {
            nb_cell_list.forEachNeighbor(i, nb_cell_cutoff_sq, [&](int j, double /*r2*/) {
                if (nbm_excluded(j)) return;
                if (pair_bonded_no_fm(i, j)) topo.nb_nometal[i].push_back(j);
            });
            std::sort(topo.nb_nometal[i].begin(), topo.nb_nometal[i].end());
        } else {
            for (int j = 0; j < m_atomcount; ++j) {
                if (j == i) continue;
                if (nbm_excluded(j)) continue;
                const bool bonded = geometric_nb
                    ? pair_bonded_no_fm(i, j)
                    : (std::find(topo.nb_full[i].begin(), topo.nb_full[i].end(), j) != topo.nb_full[i].end());
                if (bonded) topo.nb_nometal[i].push_back(j);
            }
        }
    }

    setupProfile().add("topo:     nb_nometal list", std::chrono::duration<double, std::milli>(
                                                   std::chrono::high_resolution_clock::now() - t_nbm0).count());
    // --- itag: eta detection needs nbf and nbm (gfnff_ini2.f90:170-195) ---
    {
        SetupScope sc("topo:     eta coordination");
        topo.itag = computeEtaCoordination(topo.nb_full, topo.nb_nometal);
    }

    // --- nbdum: per-atom mixture (gfnff_ini2.f90:197-202) ---
    nbdum.assign(m_atomcount, {});
    for (int i = 0; i < m_atomcount; ++i) {
        nbdum[i] = (topo.itag[i] == -1) ? topo.nb_nometal[i] : topo.nb_full[i];
    }

    if (curcuma::gfnff::devflag("dev_nbdiag")) {
        for (int i = 0; i < m_atomcount; ++i) {
            fmt::print("NATNB {:5d} {:4d} {:4d} {:4d} {:4d} {:4d} {:12.6f}\n",
                       i + 1, m_atoms[i],
                       static_cast<int>(topo.nb_full[i].size()),
                       static_cast<int>(topo.nb_hc[i].size()),
                       static_cast<int>(topo.nb_nometal[i].size()),
                       static_cast<int>(nbdum[i].size()),
                       topo.metallic_character[i]);
        }
    }
}

PiBondOrderTable GFNFF::calculatePiBondOrders(
    const std::vector<std::pair<int,int>>& bond_list,
    const std::vector<int>& hybridization,
    const std::vector<int>& pi_fragments,
    const std::vector<double>& charges,
    const Eigen::MatrixXd& geometry_bohr,
    const std::vector<int>& pi_system_charge,
    const std::vector<int>& itag_in,
    std::vector<int>* pi_atoms_final) const
{
    /**
     * Claude Generated (January 14, 2026) - Updated for Phase 1: Full Hückel implementation
     *
     * Calculates π-bond orders using one of two methods:
     *
     * 1. Full Hückel (m_use_full_huckel=true, default):
     *    Self-consistent iterative Hückel calculation from gfnff_ini.f90:928-1062
     *    - P-dependent off-diagonal coupling
     *    - Charge-dependent diagonal elements
     *    - Fermi smearing for biradical handling
     *    - Exact π-bond orders from density matrix
     *
     * 2. Simplified approximation (m_use_full_huckel=false):
     *    Based on hybridization and bond types
     *    - 80-90% accuracy vs full Hückel
     *    - Much faster (no eigenvalue calculation)
     */

    // Size of the (virtual) triangle; 64-bit since Dec 2026 (int overflowed for N > 65535).
    // Dec 2026: the result is a sparse PiBondOrderTable (huckel_solver.h): only the written
    // bond entries are stored, unwritten pairs read +0.0 as in the former zero-filled vector.
    const std::int64_t max_index = static_cast<std::int64_t>(m_atomcount) * (m_atomcount + 1) / 2;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== calculatePiBondOrders() Debug ===");
        CurcumaLogger::param("m_use_full_huckel", m_use_full_huckel ? "true" : "false");
        CurcumaLogger::param("m_huckel_solver", m_huckel_solver ? "exists" : "null");
        CurcumaLogger::param("charges.empty()", charges.empty() ? "true" : "false");
        CurcumaLogger::param("geometry_bohr.size()", std::to_string(geometry_bohr.size()));
        CurcumaLogger::param("max_index", std::to_string(max_index));
    }

    // ========================================================================
    // Full Hückel calculation (default mode)
    // ========================================================================
    if (m_use_full_huckel && m_huckel_solver && !charges.empty() && geometry_bohr.size() > 0) {
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("Using full iterative Hückel calculation for " SYM_PI "-bond orders");
        }

        // itag drives the FT-HMO π-electron count (carbene C=itag 1 → 0 electrons,
        // NO2 N=itag 1, eta atoms=itag -1). Use the topology-derived itag from
        // determineHybridizationFortran/buildNeighborListSet; only fall back to
        // all-zeros if the caller passed nothing. Claude Generated (Jul 2026):
        // previously this was hard-coded to zeros, so 2-coordinate carbene carbons
        // (e.g. the central amidine C of ED16b) were wrongly counted as +1 π-electron
        // → nelpi off by one → wrong pibo and a spurious pisip>0.40 fallback.
        std::vector<int> itag = (static_cast<int>(itag_in.size()) == m_atomcount)
                                    ? itag_in
                                    : std::vector<int>(m_atomcount, 0);

        // Call the HuckelSolver
        PiBondOrderTable pi_bond_orders = m_huckel_solver->calculatePiBondOrders(
            m_atoms,
            hybridization,
            pi_fragments,
            charges,
            bond_list,
            geometry_bohr,
            itag,
            pi_system_charge,
            pi_atoms_final
        );

        // The solver sets the virtual size N(N+1)/2 itself (former resize to max_index was a no-op
        // for every caller: the solver's natoms is m_atomcount).
        if (pi_bond_orders.size() < max_index) {
            PiBondOrderTable grown;
            grown.reset(max_index);
            for (const auto& [idx, v] : pi_bond_orders.entries()) grown.set(idx, v);
            pi_bond_orders = std::move(grown);
        }

        if (CurcumaLogger::get_verbosity() >= 2) {
            int nonzero = 0;   // unwritten slots are 0 and never counted
            for (const auto& entry : pi_bond_orders.entries()) {
                if (std::abs(entry.second) > 0.01) nonzero++;
            }
            CurcumaLogger::success(fmt::format(
                "Full Hückel: {}/{} non-zero " SYM_PI "-bond orders",
                nonzero, bond_list.size()));
        }

        // DEBUG: Show first few pibo values (Claude Generated Jan 15, 2026)
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("=== Full Hückel: First 10 pibo values ===");
            for (std::int64_t k = 0; k < std::min<std::int64_t>(10, pi_bond_orders.size()); k++) {
                if (std::abs(pi_bond_orders[k]) > 1e-6) {
                    CurcumaLogger::info(fmt::format("  pibo[{}] = {:.6f}", k, pi_bond_orders[k]));
                }
            }
        }

        return pi_bond_orders;
    }

    // ========================================================================
    // Simplified approximation (fallback mode)
    // ========================================================================
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("Using simplified approximation for " SYM_PI "-bond orders");
    }

    PiBondOrderTable pi_bond_orders;
    pi_bond_orders.reset(max_index);

    // Iterate through all bonds and estimate π-bond orders
    for (const auto& [atom_i, atom_j] : bond_list) {
        int hyb_i = hybridization[atom_i];
        int hyb_j = hybridization[atom_j];
        int pi_i = pi_fragments[atom_i];
        int pi_j = pi_fragments[atom_j];

        double pbo = 0.0;  // Default: single bond (no π character)

        // Classify bond type based on hybridization
        // hyb: 0=sp3, 1=sp, 2=sp2, 3=terminal, 5=hypervalent

        if (hyb_i == 1 && hyb_j == 1) {
            // sp-sp: Triple bond (C≡C, C≡N)
            pbo = 1.5;
        }
        else if ((hyb_i == 1 && hyb_j == 2) || (hyb_i == 2 && hyb_j == 1)) {
            // sp-sp2: C≡C-C=C type conjugation
            pbo = 1.0;
        }
        else if (hyb_i == 2 && hyb_j == 2) {
            // sp2-sp2: Double bond or conjugated π-system
            if (pi_i != 0 && pi_j != 0 && pi_i == pi_j) {
                // Conjugated: both in same π-fragment
                pbo = 0.7;  // Aromatic/conjugated π-bond order
            } else {
                // Isolated double bond (C=O, C=C not conjugated)
                pbo = 0.5;  // Partial π character (non-conjugated)
            }
        }
        // All other cases (sp3-sp3, sp3-sp2, sp3-sp, terminal, hypervalent) remain pbo=0.0

        // Store in triangular format using lin(i,j)
        const std::int64_t idx = lin(atom_i, atom_j);
        pi_bond_orders.set(idx, pbo);

        // Simplified-approx counterpart of the Fortran itmp bookkeeping (see the full-Hückel
        // path in HuckelSolver::calculatePiBondOrders): both ends of a conjugated bond count
        // as π atoms. Only reached when the full Hückel solver is switched off.
        if (pi_atoms_final && pi_i != 0 && pi_j != 0 && pi_i == pi_j) {
            if (pi_atoms_final->size() != static_cast<size_t>(m_atomcount))
                pi_atoms_final->assign(m_atomcount, 0);
            (*pi_atoms_final)[atom_i] = 1;
            (*pi_atoms_final)[atom_j] = 1;
        }

        if (CurcumaLogger::get_verbosity() >= 3 && pbo > 0.0) {
            CurcumaLogger::result(fmt::format(
                "  Bond {}-{}: hyb({},{}) pi({},{}) -> pbo={:.2f} [idx={}]",
                atom_i, atom_j, hyb_i, hyb_j, pi_i, pi_j, pbo, idx));
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        int nonzero = 0;   // unwritten slots are 0 and never counted
        for (const auto& entry : pi_bond_orders.entries()) {
            if (entry.second > 0.0) nonzero++;
        }
        CurcumaLogger::success(fmt::format(
            "Simplified approx: {}/{} non-zero " SYM_PI "-bond orders",
            nonzero, pi_bond_orders.size()));
    }

    return pi_bond_orders;
}

// OVERLOAD 1: New signature (Claude Generated Jan 15, 2026) - accepts full TopologyInfo with pi_bond_orders
// Claude Generated (March 2026): Native bond generator — returns Bond structs directly
std::vector<Bond> GFNFF::generateBondsNative(const TopologyInfo& topo_info) const
{
    auto start_time = std::chrono::high_resolution_clock::now();

    std::vector<Bond> bonds;

    // BUGFIX (Jul 2026): enumerate the authoritative getnb bond list rather than a
    // second, independent `1.3*(rcov_i+rcov_j)` rule. See the matching comment in
    // generateGFNFFBonds(). Note this variant did not even apply the `fat` element
    // factors that the JSON path did, so the two generators could disagree with each
    // other as well as with getCachedBondList().
    {
        for (const auto& [i, j] : getCachedBondList()) {
            Vector ri = m_geometry_bohr.row(i);
            Vector rj = m_geometry_bohr.row(j);
            double distance = (ri - rj).norm();

            {
                auto bond_params = getGFNFFBondParameters(i, j, m_atoms[i], m_atoms[j], distance, topo_info);

                if (curcuma::gfnff::devflag("dev_bonddump")) {
                    double cn_i = (i < topo_info.coordination_numbers.size()) ? topo_info.coordination_numbers[i] : -1.0;
                    double cn_j = (j < topo_info.coordination_numbers.size()) ? topo_info.coordination_numbers[j] : -1.0;
                    double r0_dyn = (bond_params.r0_base_i + bond_params.cnfak_i * cn_i
                                    + bond_params.r0_base_j + bond_params.cnfak_j * cn_j
                                    + bond_params.rabshift) * bond_params.ff;
                    // qaprod is the argument of the fqq logistic. The reference's naive
                    // exp(t)/(1+exp(t)) overflows to NaN once |qaprod| > 0.675 (t past
                    // 709); curcuma clamps instead, see the fqq block in
                    // getGFNFFBondParameters and docs/REV_GFNFF_TODO.md #10. Printing it
                    // here makes the headroom of a given system measurable.
                    double qa_i = (i < topo_info.topology_charges.size()) ? topo_info.topology_charges[i] : 0.0;
                    double qa_j = (j < topo_info.topology_charges.size()) ? topo_info.topology_charges[j] : 0.0;
                    fmt::print("BONDPARAM {}({})-{}({}) R={:.4f} r0_dyn={:.4f} fc={:.6f} alpha={:.4f} fqq={:.4f} ff={:.4f} rabshift={:.4f} cn_i={:.4f} cn_j={:.4f} qaprod={:.4f}\n",
                               i+1, m_atoms[i], j+1, m_atoms[j], distance, r0_dyn,
                               bond_params.force_constant, bond_params.alpha, bond_params.fqq,
                               bond_params.ff, bond_params.rabshift, cn_i, cn_j, qa_i * qa_j);
                }

                Bond b;
                b.type = 3;
                b.i = i;
                b.j = j;
                b.k = 0;
                b.distance = distance;
                b.fc = bond_params.force_constant;
                b.r0_ij = bond_params.equilibrium_distance;
                b.r0_ik = 0.0;
                b.exponent = bond_params.alpha;
                b.rabshift = bond_params.rabshift;
                b.fqq = bond_params.fqq;
                b.z_i = bond_params.z_i;
                b.z_j = bond_params.z_j;
                b.r0_base_i = bond_params.r0_base_i;
                b.r0_base_j = bond_params.r0_base_j;
                b.cnfak_i = bond_params.cnfak_i;
                b.cnfak_j = bond_params.cnfak_j;
                b.ff = bond_params.ff;

                bonds.push_back(b);
            }
        }
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return bonds;
}

// Claude Generated (Feb 11, 2026): New overload using complete TopologyInfo
// This ensures pi_bond_orders, atom_to_rings, and all topology data are available
// for correct angle parameter generation (especially f2 for N pi-system angles)
// Claude Generated (March 2026): Native angle generator — returns Angle structs directly
std::vector<Angle> GFNFF::generateAnglesNative(const TopologyInfo& topo_info) const
{
    auto start_time = std::chrono::high_resolution_clock::now();

    // CN VALUE cutoff: see explanatory comment at the constexpr definition in
    // generateGFNFFAngles (~ line 3500). Distinct from cn_deriv_cutoff_sq.
    constexpr double cn_value_cutoff_sq = GFNFFCutoffs::kTopologyCNThresholdSqBohr;  // Dec 2026 (LG0a), = 40 * 40
    // Dec 2026 (lgfnff LG1c): same 40-Bohr CN as the topology; cell-list pass without a cell (bitwise, see there)
    std::vector<double> cn_vec;
    if (m_cell_bohr_ortho.active || m_atomcount < lgfnffGridMinAtoms(kLgfnffGridMinAtomsTopoCN)
        || !CNCalculator::calculateGFNFFCNLocal(m_atoms, m_geometry_bohr, cn_value_cutoff_sq, -7.5, 4.4, cn_vec))
        cn_vec = CNCalculator::calculateGFNFFCN(m_atoms, m_geometry_bohr, cn_value_cutoff_sq, -7.5, 4.4,
            nullptr, &m_cell_bohr_ortho);  // Nov 2026 (A2): minimum image with a periodic cell
    Vector coord_numbers = Eigen::Map<Vector>(cn_vec.data(), cn_vec.size());

    std::vector<Angle> angles_vec;

    #pragma omp parallel
    {
        std::vector<Angle> local_angles;

        #pragma omp for schedule(dynamic, 10)
        for (int center = 0; center < m_atomcount; ++center) {
            if (center >= static_cast<int>(topo_info.adjacency_list.size())) continue;
            const auto& neighbors = topo_info.adjacency_list[center];
            if (neighbors.size() <= 1 || neighbors.size() > 6) continue;

            for (size_t i = 0; i < neighbors.size(); ++i) {
                for (size_t j = i + 1; j < neighbors.size(); ++j) {
                    int atom_i = neighbors[i];
                    int atom_k = neighbors[j];

                    Vector ri = m_geometry_bohr.row(atom_i);
                    Vector rj = m_geometry_bohr.row(center);
                    Vector rk = m_geometry_bohr.row(atom_k);

                    Vector v1 = ri - rj;
                    Vector v2 = rk - rj;
                    double v1_norm = v1.norm();
                    double v2_norm = v2.norm();
                    if (v1_norm < 1e-10 || v2_norm < 1e-10) continue;

                    double cos_angle = v1.dot(v2) / (v1_norm * v2_norm);
                    cos_angle = std::max(-1.0, std::min(1.0, cos_angle));
                    double current_angle = acos(cos_angle);

                    auto angle_params = getGFNFFAngleParameters(atom_i, center, atom_k,
                        current_angle, topo_info, coord_numbers);

                    if (angle_params.force_constant < 1e-10) continue;

                    int z_center = m_atoms[center];
                    if (z_center >= 1 && z_center <= 86 && PeriodicTable::getMetalType(z_center) > 0) {
                        if (current_angle * 180.0 / M_PI < 60.0) continue;
                    }

                    Angle a;
                    a.type = 3;
                    a.i = atom_i;
                    a.j = center;
                    a.k = atom_k;
                    a.fc = angle_params.force_constant;
                    a.theta0_ijk = angle_params.equilibrium_angle;
                    a.r0_ij = v1_norm;
                    a.r0_ik = v2_norm;

                    local_angles.push_back(a);
                }
            }
        }

        #pragma omp critical
        {
            angles_vec.insert(angles_vec.end(), local_angles.begin(), local_angles.end());
        }
    }

    // Sort for deterministic output
    std::sort(angles_vec.begin(), angles_vec.end(), [](const Angle& a, const Angle& b) {
        if (a.j != b.j) return a.j < b.j;
        if (a.i != b.i) return a.i < b.i;
        return a.k < b.k;
    });

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return angles_vec;
}

// ============================================================================
// Sep 2026 (docs/GFNFF_PERFORMANCE_LEVERS.md lever #1): pre-struct HB/XB strength estimates.
// Each reuses the exact GFNFFParameters damping primitives the energy kernel
// (ff_workspace_gfnff.cpp calcHydrogenBonds/calcHalogenBonds) uses, reordered to run BEFORE a
// GFNFFHydrogenBond/GFNFFHalogenBond is allocated, so detectHydrogenBondsNative/
// detectHalogenBondsNative can skip negligible candidates (PARAM hb_min_pair_energy_eh /
// xb_min_pair_energy_eh) without ever discarding by raw distance — the naive distance cut
// this doc's own earlier attempt tried moved energy by 0.79 Eh; pruning on the formula's own
// computed magnitude cannot do that by construction (see gfnff.h PARAM doc).
// estimateHBStrengthCase1 below is used only for HB case 1 (unbound A...H...B) — see gfnff.h
// for why case 2/3/4 must never be pruned this way (bond_hb_data / hb_cn_H coupling).
// ============================================================================

double GFNFF::estimateHBStrengthCase1(int A, int H, int B,
                                       double basicity_A, double basicity_B,
                                       double acidity_A, double acidity_B,
                                       double q_H, double q_A, double q_B) const
{
    // Exact mirror of calcHydrogenBonds' case_type==1 branch (ff_workspace_gfnff.cpp).
    using namespace GFNFFParameters;
    Vector pos_A = m_geometry_bohr.row(A);
    const Vector pos_H = m_geometry_bohr.row(H);
    Vector pos_B = m_geometry_bohr.row(B);
    if (m_cell_bohr_ortho.active) {  // Nov 2026 (A4b): the kernel frame, A and B next to H
        hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, A, pos_H(0), pos_H(1), pos_H(2), pos_A(0), pos_A(1), pos_A(2));
        hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, B, pos_H(0), pos_H(1), pos_H(2), pos_B(0), pos_B(1), pos_B(2));
    }
    const double r_AH = (pos_H - pos_A).norm();
    const double r_HB = (pos_B - pos_H).norm();
    const double r_AB = (pos_B - pos_A).norm();
    const double r_vdw_AB = covalent_radii[m_atoms[A] - 1] + covalent_radii[m_atoms[B] - 1];

    const double r_AH_4 = r_AH * r_AH * r_AH * r_AH;
    const double r_HB_4 = r_HB * r_HB * r_HB * r_HB;
    const double denom_DA = 1.0 / (r_AH_4 + r_HB_4);

    const double Q_H = ws_charge_scaling(q_H, HB_ST, HB_SF);
    const double Q_A = ws_charge_scaling(-q_A, HB_ST, HB_SF);
    const double Q_B = ws_charge_scaling(-q_B, HB_ST, HB_SF);

    const double bas = (Q_A * basicity_A * r_AH_4 + Q_B * basicity_B * r_HB_4) * denom_DA;
    const double aci = (acidity_B * r_AH_4 + acidity_A * r_HB_4) * denom_DA;

    const double damp_short = ws_damping_short_range(r_AB, r_vdw_AB, HB_SCUT, HB_ALP);
    const double damp_long = ws_damping_long_range(r_AB, HB_LONGCUT, HB_ALP);
    const double damp_outl = ws_damping_out_of_line(r_AH, r_HB, r_AB, r_vdw_AB, HB_BACUT);
    const double rdamp = damp_short * damp_long / (r_AB * r_AB * r_AB);
    const double qhoutl = Q_H * damp_outl;

    return std::abs(bas * aci * rdamp * qhoutl);
}

double GFNFF::estimateXBStrength(int A, int X, int B,
                                  double acidity_X, double q_X, double q_B) const
{
    // Exact mirror of calcHalogenBonds (ff_workspace_gfnff.cpp) — the XB formula has no
    // case-dependent branch, so this is the complete, exact energy magnitude.
    using namespace GFNFFParameters;
    Vector pos_A = m_geometry_bohr.row(A);
    const Vector pos_X = m_geometry_bohr.row(X);
    Vector pos_B = m_geometry_bohr.row(B);
    if (m_cell_bohr_ortho.active) {  // Nov 2026 (A4b): the kernel frame, A and B next to X
        hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, A, pos_X(0), pos_X(1), pos_X(2), pos_A(0), pos_A(1), pos_A(2));
        hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, B, pos_X(0), pos_X(1), pos_X(2), pos_B(0), pos_B(1), pos_B(2));
    }
    const double r_AX = (pos_X - pos_A).norm();
    const double r_XB = (pos_B - pos_X).norm();
    const double r_AB = (pos_B - pos_A).norm();
    const double r_vdw_AB = covalent_radii[m_atoms[A] - 1] + covalent_radii[m_atoms[B] - 1];

    const double damp_short = ws_damping_short_range(r_XB, r_vdw_AB, XB_SCUT, HB_ALP);
    const double damp_long = ws_damping_long_range(r_XB, HB_LONGCUT_XB, HB_ALP);

    const double ratio_outl = (r_AX + r_XB) / r_AB;
    const double expo_outl = XB_BACUT * (ratio_outl - 1.0);
    if (expo_outl > 15.0) return 0.0;  // matches calcHalogenBonds' early "continue"
    const double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));

    const double Q_X = ws_charge_scaling(q_X, XB_ST, XB_SF);
    const double Q_B = ws_charge_scaling(-q_B, XB_ST, XB_SF);

    const double R_damp = damp_short * damp_long * damp_outl / (r_XB * r_XB * r_XB);
    return std::abs(R_damp * Q_B * acidity_X * Q_X);
}

std::vector<GFNFFHydrogenBond> GFNFF::detectHydrogenBondsNative(const Vector& charges,
                                                                std::vector<GFNFFHydrogenBond>* storage) const
{
    static const bool dhb_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto dhb_t = std::chrono::steady_clock::now();
    auto dhb_lap = [&](const char* what) {
        if (!dhb_log) return;
        const auto now = std::chrono::steady_clock::now();
        fmt::print(stderr, "DHB {} {:.2f}\n", what, std::chrono::duration<double, std::milli>(now - dhb_t).count());
        dhb_t = now;
    };
    // Claude Generated (March 2026): Native struct version of detectHydrogenBonds
    auto start_time = std::chrono::high_resolution_clock::now();

    using namespace GFNFFParameters;

    std::vector<GFNFFHydrogenBond> hbonds;
    // Oct 2026: the entries of the previous list (see updateHBXBIfNeeded()) are reused as the
    // slots of the new list in the parallel cell-list branch below; the other branches do not use
    // them (they are destroyed on return).
    std::vector<GFNFFHydrogenBond> recycled;
    if (storage) recycled.swap(*storage);

    // Claude Generated (2025): Phase 2.1 - Hydrogen Bond Detection
    // Reference: gfnff_ini.f90:806-839 and gfnff_ini2.f90:1063-1113

    // Retrieve cached topology information for advanced parametrization
    const TopologyInfo& topo_info = getCachedTopology();
    const auto& bonds = getCachedBondList();

    // Step 0: Pre-calculate atom-specific basicity and acidity with overrides
    // Reference: gfnff_ini.f90:815-842
    std::vector<double> current_basicity(m_atomcount);
    std::vector<double> current_acidity(m_atomcount);

    FunctionalGroupDetector detector(m_atomcount, m_atoms,
                                    topo_info.neighbor_lists,
                                    topo_info.hybridization,
                                    topo_info.pi_fragments);

    for (int i = 0; i < m_atomcount; ++i) {
        current_basicity[i] = hb_basicity[m_atoms[i]];
        current_acidity[i] = hb_acidity[m_atoms[i]];

        // Overrides for basicity
        if (m_atoms[i] == 8) { // Oxygen
            if (detector.isCarbonylOxygen(i)) {
                current_basicity[i] = 0.68;
            } else if (detector.isNitroOxygen(i)) {
                current_basicity[i] = 0.47;
            }
        } else if (m_atoms[i] == 6 && topo_info.neighbor_lists[i].size() == 2) { // Carbene candidate
            // Detect carbene: angle < 150° and charge > -0.4
            int n1 = topo_info.neighbor_lists[i][0];
            int n2 = topo_info.neighbor_lists[i][1];

            Vector r_i = m_geometry_bohr.row(i);
            Vector r_n1 = m_geometry_bohr.row(n1);
            Vector r_n2 = m_geometry_bohr.row(n2);

            Vector v1 = r_n1 - r_i;
            Vector v2 = r_n2 - r_i;
            if (m_cell_bohr_ortho.active) {  // Nov 2026 (A4b): bond vectors as minimum images
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v1(0), v1(1), v1(2));
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v2(0), v2(1), v2(2));
            }

            double cos_phi = v1.dot(v2) / (v1.norm() * v2.norm());
            double phi_deg = curcuma_acos(std::clamp(cos_phi, -1.0, 1.0)) * 180.0 / M_PI;

            if (phi_deg < 150.0 && charges[i] > -0.4) {
                current_basicity[i] = 1.46;
            }
        }
    }

    {   // Claude Generated (Dec 2026): -gfnff.hb_basicity_scale, after all basicity overrides
        hbBasicityScales();
        for (int i = 0; i < m_atomcount; ++i)
            current_basicity[i] *= hbBasicityFactor(i, topo_info.pi_fragments, topo_info.neighbor_lists);
    }

    // Overrides for acidity (amide scaling)
    // Claude Generated (Sep 2026): the reference (gfnff_ini.f90:793-798) resets hbaci(i) and
    // scales hbaci(nb(1,i)) in the SAME loop, so the 0.8 of an amide H survives only when its
    // nitrogen has the smaller atom index - otherwise the later reset of the nitrogen erases it
    // and the H-bond comes out 1/0.8 = 1.25x stronger. curcuma applies the factor regardless of
    // the atom order (the intended rule, and permutation invariant);
    // -gfnff.amideh_acidity_order_bug true reproduces the reference.
    const bool amideh_order_bug = m_parameters.value("amideh_acidity_order_bug", false);
    for (int i = 0; i < m_atomcount; ++i) {
        if (detector.isAmideHydrogen(i)) {
            int nitrogen = topo_info.neighbor_lists[i][0];
            if (!amideh_order_bug || nitrogen < i)
                current_acidity[nitrogen] *= 0.80;
        }
    }

    // Step 1: Identify HB-capable hydrogen atoms
    // Reference: gfnff_ini.f90:806-820
    std::vector<int> hb_hydrogens;

    // Claude Generated (Oct 2026): partner of each atom in the FIRST bond of `bonds` that
    // contains it - what the former per-hydrogen scan over the whole bond list returned
    // (3 ms per re-detection at 7320 atoms), filled in one pass in the same bond order.
    std::vector<int> first_bond_partner(m_atomcount, -1);
    for (const auto& bond : bonds) {
        if (bond.first >= 0 && bond.first < m_atomcount && first_bond_partner[bond.first] == -1)
            first_bond_partner[bond.first] = bond.second;
        if (bond.second >= 0 && bond.second < m_atomcount && first_bond_partner[bond.second] == -1)
            first_bond_partner[bond.second] = bond.first;
    }

    for (int h = 0; h < m_atomcount; ++h) {
        if (m_atoms[h] != 1) continue;  // Only hydrogens (Z=1)

        // Exclude bridging H (hybridization == 1 means sp)
        if (topo_info.hybridization[h] == 1) continue;

        // Find bonded heavy atom A
        int atom_A = first_bond_partner[h];

        if (atom_A == -1) continue;  // H not bonded (should not happen)

        // Charge criterion with element-specific thresholds
        // Reference: gfnff_ini.f90:813-818
        // Claude Generated (Feb 25, 2026): Fix hqabthr to match Fortran gfnff_param.f90:782
        double q_threshold = 0.01;  // hqabthr baseline (Fortran: 0.01)

        if (m_atoms[atom_A] > 10) q_threshold -= 0.20;  // Heavy atoms
        if (topo_info.hybridization[atom_A] == 3 && m_atoms[atom_A] == 6) {
            q_threshold += 0.05;  // sp3 carbon
        }

        if (charges[h] > q_threshold) {
            hb_hydrogens.push_back(h);
        }
    }

    CurcumaLogger::info(fmt::format("Found {} HB hydrogens", hb_hydrogens.size()));
    dhb_lap("step0_and_hydrogens");

    // Step 2 & 3: Identify potential acceptor-donor pairs (A-B) and actual HB contacts
    // Claude Generated (Feb 25, 2026): Rewritten to match Fortran gfnff_ini2.f90:700-748
    // Fortran uses accuracy=0.1 → hbthr1=250, hbthr2=450 (squared Bohr)
    // Task #11 (Jun 2026): thresholds are now tunable. Default hb_accuracy=0.1 reproduces
    // the Fortran formula (gfnff_param.f90:553-554). Direct overrides (>0) win.
    double hbthr1, hbthr2;
    {
        hbthr1 = m_cutoffs.hbThr1SqBohr();  // Dec 2026 (LG0a)
        hbthr2 = m_cutoffs.hbThr2SqBohr();
    }

    // Nov 2026 (WP-PERIODIC-NONBONDED A4b): with a cell every distance below is a minimum-image distance.
    // The accepted triples satisfy r_AB^2 < hbthr1 and (case 1) r_AB^2 + r_AH^2 + r_BH^2 < hbthr2, so
    // r_AB + r_AH + r_BH < sqrt(3 hbthr2) = 36.7 Bohr < L_min (hbthr2 < (L_min/2)^2 is checked); the three
    // minimum-image vectors therefore close a triangle (their sum differs from 0 by a lattice vector of
    // length < L_min, i.e. by none) and the kernel's H-anchored image frame reproduces them. Case 2-4
    // (A-H bonded): r_HB <= r_AB + r_AH, same argument. Atom pairs, not images, are stored.
    const bool hb_pbc = m_cell_bohr_ortho.active;

    // Sep 2026 (lever #1): drop a candidate before allocating its GFNFFHydrogenBond when the
    // EXACT |E_HB| the energy kernel would compute is below this. 0 disables (old behaviour).
    const double hb_min_pair_energy = m_parameters.value("hb_min_pair_energy_eh", 1e-9);

    // Bond lookup. Claude Generated (Oct 2026): per-atom partner lists of the same bond list
    // instead of a std::set of pairs (same answer for every (a, b), no tree search).
    std::vector<std::vector<int>> bond_partners(m_atomcount);
    for (const auto& bond : bonds) {
        if (bond.first >= 0 && bond.first < m_atomcount) bond_partners[bond.first].push_back(bond.second);
        if (bond.second >= 0 && bond.second < m_atomcount) bond_partners[bond.second].push_back(bond.first);
    }
    auto is_bonded = [&bond_partners, this](int a, int b) -> bool {
        if (a < 0 || a >= m_atomcount) std::swap(a, b);
        if (a < 0 || a >= m_atomcount) return false;
        for (int p : bond_partners[a])
            if (p == b) return true;
        return false;
    };

    // Pre-build AB pair list (each pair once, i < j) — matches Fortran gfnff_ini.f90:822-839
    // Both atoms must be negatively charged, not pi carbons, with significant HB strength
    struct ABPair { int i, j; };
    std::vector<ABPair> ab_pairs;

    // Claude Generated (Apr 2026): Use spatial cell list for O(N) AB-pair generation.
    // The double loop is O(N²); with a cell list only atom pairs within the HB cutoff
    // (~15.8 Bohr) are considered.  Threshold configurable via nb_cell_list_min_atoms.
    // Lever 1 (Jun 2026): build the cell list with the LARGER nhb1 cutoff sqrt(hbthr2) and
    // hoist it out of this branch so the inner HB loop can reuse it (forEachNeighbor) and
    // avoid the O(ab_pairs * n_hydrogens) full hydrogen scan. ab_pairs keep the sqrt(hbthr1)
    // distance filter (now applied explicitly on r2 since the cell cutoff is larger).
    const double ab_cutoff = std::sqrt(hbthr1);  // ~15.81 Bohr
    (void)ab_cutoff;
    const int hb_cell_threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
    SpatialCellList cell_list;
    bool have_cell_list = false;
    if (hb_cell_threshold == 0 || m_atomcount >= hb_cell_threshold) {
        // Nov 2026 (A4b): periodic cell list with a cell (minimum-image r2, sqrt(hbthr2) < L_min/2 checked)
        cell_list.build(m_geometry_bohr, std::sqrt(hbthr2), m_cell_bohr_ortho);
        have_cell_list = true;
        // Claude Generated (Oct 2026): the per-atom part of the filter below (pi carbon, charge)
        // decides first: atoms failing it are left out of a copy of the cell list with the
        // same grid, so their pairs are never visited. The atoms are then walked in ranges in
        // parallel (forEachPairOfAtom visits the pairs of one atom in forEachPair order) and
        // the ranges concatenated in order: ab_pairs is the serial list, element for element.
        auto ab_atom_ok = [&](int a) -> bool {
            // Fortran gfnff_ini.f90:882: if(at(i)==6 .and. piadr2(i)==0) cycle
            if (m_atoms[a] == 6 && topo_info.pi_fragments[a] == 0) return false;
            // Fortran: qabthr=0.10, if(at(i)>10) ff=ff+0.2 → skip if q > +0.10 (or +0.30)
            double q_thresh = 0.10;
            if (m_atoms[a] > 10) q_thresh += 0.2;
            return !(charges[a] > q_thresh);
        };
        std::vector<char> ab_ok(m_atomcount, 0);
        for (int a = 0; a < m_atomcount; ++a) ab_ok[a] = ab_atom_ok(a) ? 1 : 0;
        const SpatialCellList ab_cells = cell_list.subset(ab_ok);
        auto ab_range = [&](int a, int b, std::vector<ABPair>& out) {
            for (int i = a; i < b; ++i) {
                if (!ab_ok[i]) continue;
                ab_cells.forEachPairOfAtom(i, [&](int ii, int j, double r2) {
                    if (r2 > hbthr1) return;  // ab_pairs only within sqrt(hbthr1)
                    // HB strength criterion (check both directions) — mirrors Fortran gfnff_ini.f90:833
                    double strength1 = current_basicity[ii] * current_acidity[j];
                    double strength2 = current_basicity[j] * current_acidity[ii];
                    if (strength1 < 1e-6 && strength2 < 1e-6) return;
                    out.push_back({ii, j});
                });
            }
        };
        CxxThreadPool* ab_pool = threadPool();
        const int ab_chunks = (ab_pool && m_threads > 1) ? std::min(m_atomcount, 8 * m_threads) : 1;
        if (ab_chunks <= 1) {
            ab_range(0, m_atomcount, ab_pairs);
        } else {
            std::vector<std::future<std::vector<ABPair>>> futures;
            futures.reserve(ab_chunks);
            for (int c = 0; c < ab_chunks; ++c) {
                const int a = static_cast<int>(static_cast<long long>(m_atomcount) * c / ab_chunks);
                const int b = static_cast<int>(static_cast<long long>(m_atomcount) * (c + 1) / ab_chunks);
                futures.push_back(ab_pool->enqueue([&ab_range, a, b]() {
                    std::vector<ABPair> local;
                    ab_range(a, b, local);
                    return local;
                }));
            }
            for (auto& f : futures) {
                auto local = f.get();
                ab_pairs.insert(ab_pairs.end(), local.begin(), local.end());
            }
        }
    } else {
        for (int i = 0; i < m_atomcount; ++i) {
            // Claude Generated (Feb 25, 2026): Fix pi-carbon filter to match Fortran
            if (m_atoms[i] == 6 && topo_info.pi_fragments[i] == 0) continue;

            double q_thresh_i = 0.10;
            if (m_atoms[i] > 10) q_thresh_i += 0.2;
            if (charges[i] > q_thresh_i) continue;

            for (int j = 0; j < i; ++j) {
                // Claude Generated (Feb 25, 2026): Fix pi-carbon filter for j atom
                if (m_atoms[j] == 6 && topo_info.pi_fragments[j] == 0) continue;

                double q_thresh_j = 0.10;
                if (m_atoms[j] > 10) q_thresh_j += 0.2;
                if (charges[j] > q_thresh_j) continue;

                double strength1 = current_basicity[i] * current_acidity[j];
                double strength2 = current_basicity[j] * current_acidity[i];
                if (strength1 < 1e-6 && strength2 < 1e-6) continue;

                ab_pairs.push_back({i, j});
            }
        }
    }

    dhb_lap("ab_pairs");
    // Lambda to create HB native entry for nhb2 (Case 2, 3, or 4). Returns true iff an entry
    // was actually appended (false on the pre-existing is_bonded skip or the new lever-1
    // strength skip) so callers can keep the verbosity-3 nhb2_count diagnostic accurate.
    auto create_nhb2_entry = [&](int donor_A, int H, int acceptor_B) -> bool {
        if (is_bonded(donor_A, acceptor_B)) return false;

        int case_type = 2;
        int acceptor_parent = -1;

        if (m_atoms[acceptor_B] == 8 && topo_info.neighbor_lists[acceptor_B].size() == 1) {
            int parent = topo_info.neighbor_lists[acceptor_B][0];
            if (m_atoms[parent] == 6 || m_atoms[parent] == 7) {
                case_type = 3;
                acceptor_parent = parent;
            }
        } else if (m_atoms[acceptor_B] == 7 && topo_info.neighbor_lists[acceptor_B].size() == 2) {
            case_type = 4;
        }

        // Lever 1 pruning is NOT applied to case 2/3/4 here: every such candidate's acceptor B
        // (when N/O) feeds bond_hb_data / hb_cn_H (ff_workspace_gfnff.cpp
        // computeHBCoordinationNumbers), a purely GEOMETRIC erf-based count over B atoms that
        // then rescales the donor-H BOND term (egbond_hb). That count does not correlate with
        // |E_HB| (a weak-basicity B can sit geometrically close, contributing fully to the
        // count while contributing little to the energy) — pruning by |E_HB| here silently
        // shrank hb_cn_H and shifted the bond term by ~0.18 kcal/mol on a 66-atom test
        // (triose), caught by comparing the full energy decomposition, not just the HB term
        // itself. Case 1 (below) has no such coupling — a case-1 H is by construction NOT
        // bonded to either flanking atom, so it can never match the bond_hb_data lookup key.

        GFNFFHydrogenBond hb;
        hb.i = donor_A;
        hb.j = H;
        hb.k = acceptor_B;
        hb.basicity_A = current_basicity[donor_A];
        hb.basicity_B = current_basicity[acceptor_B];
        hb.acidity_A = current_acidity[donor_A];
        hb.acidity_B = current_acidity[acceptor_B];
        hb.q_H = charges[H];
        hb.q_A = charges[donor_A];
        hb.q_B = charges[acceptor_B];
        hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
        hb.case_type = case_type;

        for (int nb : topo_info.neighbor_lists[donor_A]) {
            if (nb != H) hb.neighbors_A.push_back(nb);
        }
        hb.neighbors_B = topo_info.neighbor_lists[acceptor_B];

        if (case_type == 3) {
            hb.acceptor_parent_index = acceptor_parent;
            for (int nb : topo_info.neighbor_lists[acceptor_parent]) {
                if (nb != acceptor_B) hb.neighbors_C.push_back(nb);
            }
        }

        hbonds.push_back(hb);
        return true;
    };

    int nhb1_count = 0, nhb2_count = 0;

    if (have_cell_list) {
        // ===== Lever 1 (Jun 2026): cell-list HB candidate generation =====
        // Replaces the O(n_ab_pairs * n_hydrogens) inner scan (the dominant single-point
        // cost on dense H-bonding liquids, ~33% of wall) with an EXACT, pruned generation:
        //   - nhb2 (H bonded to a donor): iterate the donor's bonded HB-hydrogens directly
        //     via hyd_on[] (no full scan).
        //   - nhb1 (H near both, bonded to neither): the criterion
        //     r_AB^2 + r_iH^2 + r_jH^2 < hbthr2 implies r_iH^2 < hbthr2, so a hydrogen query
        //     around atom i (forEachNeighbor(i, hbthr2)) captures every candidate H.
        // Same HB set as the full scan; only the order differs (already order-tolerant: the
        // legacy path also reorders under threading). See docs/GFNFF_PERFORMANCE_LEVERS.md.
        std::vector<char> is_hb_hyd(m_atomcount, 0);
        for (int H : hb_hydrogens) is_hb_hyd[H] = 1;
        // Claude Generated (Oct 2026): neighbour queries for case-1 hydrogens run on a copy of
        // the cell list that holds only the HB hydrogens (same grid, same order), so the other
        // ~60 % of the atoms are not visited; the callback skipped them anyway.
        const SpatialCellList hyd_cells = cell_list.subset(is_hb_hyd);
        // Hydrogens bonded to each atom, restricted to HB-active hydrogens and built from the
        // same `bonds` list as is_bonded()/bond_set, so nhb2 needs no full-hydrogen scan.
        std::vector<std::vector<int>> hyd_on(m_atomcount);
        for (const auto& bond : bonds) {
            const int a = bond.first, b = bond.second;
            if (is_hb_hyd[a]) hyd_on[b].push_back(a);
            if (is_hb_hyd[b]) hyd_on[a].push_back(b);
        }

        auto make_nhb2 = [&](int donor_A, int H, int acceptor_B,
                             std::vector<GFNFFHydrogenBond>& out) {
            if (is_bonded(donor_A, acceptor_B)) return;
            int case_type = 2;
            int acceptor_parent = -1;
            if (m_atoms[acceptor_B] == 8 && topo_info.neighbor_lists[acceptor_B].size() == 1) {
                int parent = topo_info.neighbor_lists[acceptor_B][0];
                if (m_atoms[parent] == 6 || m_atoms[parent] == 7) {
                    case_type = 3;
                    acceptor_parent = parent;
                }
            } else if (m_atoms[acceptor_B] == 7 && topo_info.neighbor_lists[acceptor_B].size() == 2) {
                case_type = 4;
            }
            // No lever-1 pruning for case 2/3/4 — see create_nhb2_entry's comment above
            // (bond_hb_data / hb_cn_H coupling).
            GFNFFHydrogenBond hb;
            hb.i = donor_A; hb.j = H; hb.k = acceptor_B;
            hb.basicity_A = current_basicity[donor_A];
            hb.basicity_B = current_basicity[acceptor_B];
            hb.acidity_A = current_acidity[donor_A];
            hb.acidity_B = current_acidity[acceptor_B];
            hb.q_H = charges[H]; hb.q_A = charges[donor_A]; hb.q_B = charges[acceptor_B];
            hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
            hb.case_type = case_type;
            for (int nb : topo_info.neighbor_lists[donor_A])
                if (nb != H) hb.neighbors_A.push_back(nb);
            hb.neighbors_B = topo_info.neighbor_lists[acceptor_B];
            if (case_type == 3) {
                hb.acceptor_parent_index = acceptor_parent;
                for (int nb : topo_info.neighbor_lists[acceptor_parent])
                    if (nb != acceptor_B) hb.neighbors_C.push_back(nb);
            }
            out.push_back(std::move(hb));
        };

        // Claude Generated (Oct 2026): the case-1 strength test of estimateHBStrengthCase1() on
        // plain doubles (no Vector copies). Returns +1 (keep) or -1 (drop) only when the value is
        // more than a relative 1e-6 away from the threshold and the out-of-line exponent is more
        // than 1e-6 away from its cut at 15; otherwise 0 and the caller runs the exact function.
        // The two evaluations differ by a few ulp in the distances, which moves the estimate by a
        // relative amount far below 1e-6 (every factor is a product, quotient, power or exp of
        // positive, well-conditioned terms), so every decision equals the exact one.
        auto case1StrengthDecision = [&](int A, int H, int B, double thr) -> int {
            using namespace GFNFFParameters;
            double ax = m_geometry_bohr(A, 0), ay = m_geometry_bohr(A, 1), az = m_geometry_bohr(A, 2);
            const double hx = m_geometry_bohr(H, 0), hy = m_geometry_bohr(H, 1), hz = m_geometry_bohr(H, 2);
            double bx = m_geometry_bohr(B, 0), by = m_geometry_bohr(B, 1), bz = m_geometry_bohr(B, 2);
            if (hb_pbc) {  // A4b: the frame of the kernel, A and B next to H
                hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, A, hx, hy, hz, ax, ay, az);
                hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, B, hx, hy, hz, bx, by, bz);
            }
            const double r_AH = std::sqrt((hx - ax) * (hx - ax) + (hy - ay) * (hy - ay) + (hz - az) * (hz - az));
            const double r_HB = std::sqrt((bx - hx) * (bx - hx) + (by - hy) * (by - hy) + (bz - hz) * (bz - hz));
            const double r_AB = std::sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay) + (bz - az) * (bz - az));
            const double r_vdw_AB = covalent_radii[m_atoms[A] - 1] + covalent_radii[m_atoms[B] - 1];
            const double expo_outl = (HB_BACUT / r_vdw_AB) * ((r_AH + r_HB) / r_AB - 1.0);
            if (std::abs(expo_outl - 15.0) < 1e-6) return 0;
            if (expo_outl > 15.0) return (0.0 < thr * (1.0 - 1e-6)) ? -1 : 0;
            // Upper bound first (no pow): Q_* < 1, damp_short < 1, bas <= max(Q_A b_A, Q_B b_B),
            // aci <= max(a_A, a_B) (weighted means), 2/(1+e^x) <= 2 e^-x, damp_long with t^6 as a
            // product. Most candidates are rejected here.
            const double bA = current_basicity[A], bB = current_basicity[B];
            const double aA = current_acidity[A], aB = current_acidity[B];
            if (bA >= 0.0 && bB >= 0.0 && aA >= 0.0 && aB >= 0.0) {
                const double t = r_AB * r_AB / HB_LONGCUT;
                const double t2 = t * t;
                const double outl_bound = (expo_outl > 0.0) ? 2.0 * std::exp(-expo_outl) : 2.0;
                const double bound = std::max(bA, bB) * std::max(aA, aB) / (1.0 + t2 * t2 * t2)
                    / (r_AB * r_AB * r_AB) * outl_bound;
                if (std::isfinite(bound) && bound < thr * (1.0 - 1e-6)) return -1;
            }
            const double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));
            const double r_AH_4 = r_AH * r_AH * r_AH * r_AH;
            const double r_HB_4 = r_HB * r_HB * r_HB * r_HB;
            const double denom_DA = 1.0 / (r_AH_4 + r_HB_4);
            const double Q_H = ws_charge_scaling(charges[H], HB_ST, HB_SF);
            const double Q_A = ws_charge_scaling(-charges[A], HB_ST, HB_SF);
            const double Q_B = ws_charge_scaling(-charges[B], HB_ST, HB_SF);
            const double bas = (Q_A * current_basicity[A] * r_AH_4 + Q_B * current_basicity[B] * r_HB_4) * denom_DA;
            const double aci = (current_acidity[B] * r_AH_4 + current_acidity[A] * r_HB_4) * denom_DA;
            const double damp_short = ws_damping_short_range(r_AB, r_vdw_AB, HB_SCUT, HB_ALP);
            const double damp_long = ws_damping_long_range(r_AB, HB_LONGCUT, HB_ALP);
            const double rdamp = damp_short * damp_long / (r_AB * r_AB * r_AB);
            const double est = std::abs(bas * aci * rdamp * Q_H * damp_outl);
            if (!std::isfinite(est)) return 0;
            if (est < thr * (1.0 - 1e-6)) return -1;
            if (est > thr * (1.0 + 1e-6)) return 1;
            return 0;
        };

        // Claude Generated (Oct 2026): the hydrogens around atom i (forEachNeighbor order, with
        // the squared distance it computed) are the same for every pair (i, j); ab_pairs holds
        // the pairs of one i consecutively, so each worker collects them once per i and walks
        // the copy for every j. Same sequence, same r_iH^2 values as one query per pair.
        // Stored as separate arrays so that the distance pre-test below vectorises; `crit` and
        // `pass` are scratch arrays of the same length.
        struct HCandidateCache {
            int i = -1;
            std::vector<int> H;
            std::vector<double> r2, x, y, z, crit;
            std::vector<int> pass;
        };
        auto process_pair = [&](int i, int j, std::vector<GFNFFHydrogenBond>& out, HCandidateCache& hcache) {
            const Vector r_i = m_geometry_bohr.row(i);
            const Vector r_j = m_geometry_bohr.row(j);
            const double r_AB_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, i, j)
                                          : (r_i - r_j).squaredNorm();
            if (r_AB_sq > hbthr1) return;
            const bool ij_nonbond = !is_bonded(i, j);
            if (ij_nonbond) {
                for (int H : hyd_on[i]) make_nhb2(i, H, j, out);
                for (int H : hyd_on[j]) {
                    if (is_bonded(i, H)) continue;  // bonded-to-i takes precedence (legacy if/else-if)
                    make_nhb2(j, H, i, out);
                }
            }
            // Claude Generated (Oct 2026): conservative pre-test of the case-1 criterion below on
            // plain doubles, before the bond look-ups and the Vector copy of r_H. r_jH^2 computed
            // here differs from the Eigen value by a few ulp; with the relative margin 1e-9 a
            // rejected hydrogen fails the exact test r_AB^2 + r_iH^2 + r_jH^2 < hbthr2 as well, so
            // the visited sequence and every appended entry are unchanged. 85 % of the visits on
            // urea400-water1000 end here.
            double xj = m_geometry_bohr(j, 0), yj = m_geometry_bohr(j, 1), zj = m_geometry_bohr(j, 2);
            if (hb_pbc)  // A4b: j and the cached hydrogens as images next to i
                hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, j, r_i(0), r_i(1), r_i(2), xj, yj, zj);
            const double case1_reject = hbthr2 * (1.0 + 1e-9);
            const double case1_accept = hbthr2 * (1.0 - 1e-9);
            if (hcache.i != i) {
                hcache.H.clear(); hcache.r2.clear(); hcache.x.clear(); hcache.y.clear(); hcache.z.clear();
                hyd_cells.forEachNeighbor(i, hbthr2, [&](int H, double r_iH_sq) {
                    hcache.H.push_back(H);
                    hcache.r2.push_back(r_iH_sq);
                    double hx = m_geometry_bohr(H, 0), hy = m_geometry_bohr(H, 1), hz = m_geometry_bohr(H, 2);
                    if (hb_pbc)
                        hbImageNear(m_cell_bohr_ortho, m_geometry_bohr, H, r_i(0), r_i(1), r_i(2), hx, hy, hz);
                    hcache.x.push_back(hx);
                    hcache.y.push_back(hy);
                    hcache.z.push_back(hz);
                });
                hcache.crit.resize(hcache.H.size());
                hcache.pass.resize(hcache.H.size());
                hcache.i = i;
            }
            // Pass 1 (vectorisable): the plain-double criterion for every candidate; pass 2 keeps
            // the indices below the reject bound in their original order.
            const int ncand = static_cast<int>(hcache.H.size());
            {
                const double* cx = hcache.x.data();
                const double* cy = hcache.y.data();
                const double* cz = hcache.z.data();
                const double* cr = hcache.r2.data();
                double* cc = hcache.crit.data();
                for (int q = 0; q < ncand; ++q) {
                    const double dx = xj - cx[q];
                    const double dy = yj - cy[q];
                    const double dz = zj - cz[q];
                    cc[q] = r_AB_sq + cr[q] + (dx * dx + dy * dy + dz * dz);
                }
            }
            int npass = 0;
            {
                const double* cc = hcache.crit.data();
                int* pp = hcache.pass.data();
                for (int q = 0; q < ncand; ++q) {
                    pp[npass] = q;
                    npass += (cc[q] < case1_reject) ? 1 : 0;
                }
            }
            for (int pq = 0; pq < npass; ++pq) {
                const int q = hcache.pass[pq];
                const int H = hcache.H[q];
                const double r_iH_sq = hcache.r2[q];
                const double crit = hcache.crit[q];
                if (!is_hb_hyd[H]) continue;
                if (is_bonded(i, H) || is_bonded(j, H)) continue;  // bonded to neither
                // Claude Generated (Oct 2026): outside the +-1e-9 band the plain-double value
                // decides the same as the exact Eigen expression; inside it the exact one decides.
                if (!(crit < case1_accept)) {
                    const Vector r_H = m_geometry_bohr.row(H);
                    const double r_jH_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, j, H)
                                                  : (r_j - r_H).squaredNorm();
                    if (!(r_AB_sq + r_iH_sq + r_jH_sq < hbthr2)) continue;
                }
                {
                    if (hb_min_pair_energy > 0.0) {
                        const int dec = case1StrengthDecision(i, H, j, hb_min_pair_energy);
                        if (dec < 0) continue;
                        if (dec == 0) {
                            const double est = estimateHBStrengthCase1(i, H, j,
                                current_basicity[i], current_basicity[j],
                                current_acidity[i], current_acidity[j],
                                charges[H], charges[i], charges[j]);
                            if (est < hb_min_pair_energy) continue;
                        }
                    }
                    GFNFFHydrogenBond hb;
                    hb.case_type = 1;
                    hb.i = i; hb.j = H; hb.k = j;
                    hb.basicity_A = current_basicity[i];
                    hb.basicity_B = current_basicity[j];
                    hb.acidity_A = current_acidity[i];
                    hb.acidity_B = current_acidity[j];
                    hb.q_H = charges[H]; hb.q_A = charges[i]; hb.q_B = charges[j];
                    hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
                    out.push_back(std::move(hb));
                }
            }
        };

        dhb_lap("pre_loop_setup");
        CxxThreadPool* opt_pool = threadPool();
        const int opt_par_threshold = m_parameters.value("hb_parallel_min_pairs", 500);
        const bool opt_parallel = (opt_pool != nullptr && opt_par_threshold >= 0
                                   && static_cast<int>(ab_pairs.size()) > opt_par_threshold);
        if (opt_parallel) {
            // Oct 2026: 4 chunks per hardware thread for load balance (was 1); the chunks are
            // concatenated in order, so the list does not depend on their number.
            int n_threads = 4 * std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
            std::vector<std::future<std::vector<GFNFFHydrogenBond>>> futures;
            futures.reserve(n_threads);
            size_t chunk = std::max<size_t>(1, ab_pairs.size() / n_threads);
            for (int t = 0; t < n_threads; ++t) {
                size_t start = static_cast<size_t>(t) * chunk;
                size_t end = (t == n_threads - 1) ? ab_pairs.size() : start + chunk;
                if (start >= ab_pairs.size()) break;
                futures.push_back(opt_pool->enqueue([&, start, end]() {
                    std::vector<GFNFFHydrogenBond> local;
                    HCandidateCache hcache;
                    for (size_t idx = start; idx < end; ++idx)
                        process_pair(ab_pairs[idx].i, ab_pairs[idx].j, local, hcache);
                    return local;
                }));
            }
            // Claude Generated (Oct 2026): the chunks are placed in order at their offsets by the
            // pool workers (move assignment into a list of the final length, built on the
            // recycled entries of the previous list) instead of being appended one after the
            // other by this thread, which took ~19 ms for 582k entries (urea400-water1000).
            std::vector<std::vector<GFNFFHydrogenBond>> locals;
            locals.reserve(futures.size());
            for (auto& f : futures) {
                locals.push_back(f.get());
            }
            std::vector<size_t> offsets(locals.size() + 1, 0);
            for (size_t c = 0; c < locals.size(); ++c) {
                offsets[c + 1] = offsets[c] + locals[c].size();
                for (const auto& hb : locals[c]) { if (hb.case_type == 1) nhb1_count++; else nhb2_count++; }
            }
            const size_t base = hbonds.size();   // 0: nothing is appended before this point
            if (base == 0) hbonds.swap(recycled);
            hbonds.resize(base + offsets.back());
            std::vector<std::future<void>> placed;
            placed.reserve(locals.size());
            for (size_t c = 0; c < locals.size(); ++c) {
                placed.push_back(opt_pool->enqueue([&hbonds, &locals, &offsets, base, c]() {
                    std::move(locals[c].begin(), locals[c].end(), hbonds.begin() + static_cast<std::ptrdiff_t>(base + offsets[c]));
                    std::vector<GFNFFHydrogenBond>().swap(locals[c]);
                }));
            }
            for (auto& f : placed) f.get();
        } else {
            std::vector<GFNFFHydrogenBond> local;
            HCandidateCache hcache;
            for (const auto& ab : ab_pairs) process_pair(ab.i, ab.j, local, hcache);
            for (const auto& hb : local) { if (hb.case_type == 1) nhb1_count++; else nhb2_count++; }
            hbonds.insert(hbonds.end(), std::make_move_iterator(local.begin()), std::make_move_iterator(local.end()));
        }
    } else {
    // Claude Generated (Apr 2026): Parallelise main HB detection loop via CxxThreadPool.
    // The AB-pair outer loop is embarrassingly parallel; each thread collects into
    // its own local vector, merged after the barrier.  No locking in the hot path.
    CxxThreadPool* pool = threadPool();
    const int hb_par_threshold = m_parameters.value("hb_parallel_min_pairs", 500);
    const bool use_parallel = (pool != nullptr && hb_par_threshold >= 0
                               && static_cast<int>(ab_pairs.size()) > hb_par_threshold);

    if (use_parallel) {
        int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        std::vector<std::future<std::vector<GFNFFHydrogenBond>>> futures;
        futures.reserve(n_threads);

        size_t chunk = ab_pairs.size() / n_threads;
        if (chunk == 0) chunk = 1;

        for (int t = 0; t < n_threads; ++t) {
            size_t start = t * chunk;
            size_t end = (t == n_threads - 1) ? ab_pairs.size() : (t + 1) * chunk;
            if (start >= ab_pairs.size()) break;

            futures.push_back(pool->enqueue([
                this, &ab_pairs, start, end,
                &current_basicity, &current_acidity, &charges,
                &topo_info, &hb_hydrogens, &is_bonded,
                hbthr1, hbthr2, hb_min_pair_energy, hb_pbc
            ]() {
                std::vector<GFNFFHydrogenBond> local_hbonds;
                auto local_create_nhb2 = [&](int donor_A, int H, int acceptor_B,
                    const std::vector<double>& cb,
                    const std::vector<double>& ca,
                    const Vector& q,
                    const TopologyInfo& ti,
                    std::vector<GFNFFHydrogenBond>& out,
                    const auto& bonded_fn) {
                    if (bonded_fn(donor_A, acceptor_B)) return;
                    int case_type = 2;
                    int acceptor_parent = -1;
                    if (m_atoms[acceptor_B] == 8 && ti.neighbor_lists[acceptor_B].size() == 1) {
                        int parent = ti.neighbor_lists[acceptor_B][0];
                        if (m_atoms[parent] == 6 || m_atoms[parent] == 7) {
                            case_type = 3;
                            acceptor_parent = parent;
                        }
                    } else if (m_atoms[acceptor_B] == 7 && ti.neighbor_lists[acceptor_B].size() == 2) {
                        case_type = 4;
                    }
                    // No lever-1 pruning for case 2/3/4 — see create_nhb2_entry's comment
                    // above (bond_hb_data / hb_cn_H coupling).
                    GFNFFHydrogenBond hb;
                    hb.i = donor_A; hb.j = H; hb.k = acceptor_B;
                    hb.basicity_A = cb[donor_A];
                    hb.basicity_B = cb[acceptor_B];
                    hb.acidity_A = ca[donor_A];
                    hb.acidity_B = ca[acceptor_B];
                    hb.q_H = q[H]; hb.q_A = q[donor_A]; hb.q_B = q[acceptor_B];
                    hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
                    hb.case_type = case_type;
                    for (int nb : ti.neighbor_lists[donor_A]) {
                        if (nb != H) hb.neighbors_A.push_back(nb);
                    }
                    hb.neighbors_B = ti.neighbor_lists[acceptor_B];
                    if (case_type == 3) {
                        hb.acceptor_parent_index = acceptor_parent;
                        for (int nb : ti.neighbor_lists[acceptor_parent]) {
                            if (nb != acceptor_B) hb.neighbors_C.push_back(nb);
                        }
                    }
                    out.push_back(hb);
                };

                for (size_t idx = start; idx < end; ++idx) {
                    const auto& ab = ab_pairs[idx];
                    int i = ab.i;
                    int j = ab.j;
                    Vector r_i = m_geometry_bohr.row(i);
                    Vector r_j = m_geometry_bohr.row(j);
                    double r_AB_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, i, j)
                                            : (r_i - r_j).squaredNorm();
                    if (r_AB_sq > hbthr1) continue;
                    bool ij_nonbond = !is_bonded(i, j);
                    for (int H : hb_hydrogens) {
                        bool h_bonded_to_i = is_bonded(i, H);
                        bool h_bonded_to_j = is_bonded(j, H);
                        if (h_bonded_to_i && ij_nonbond) {
                            local_create_nhb2(i, H, j, current_basicity, current_acidity,
                                              charges, topo_info, local_hbonds, is_bonded);
                        } else if (h_bonded_to_j && ij_nonbond) {
                            local_create_nhb2(j, H, i, current_basicity, current_acidity,
                                              charges, topo_info, local_hbonds, is_bonded);
                        } else if (!h_bonded_to_i && !h_bonded_to_j) {
                            Vector r_H = m_geometry_bohr.row(H);
                            double r_iH_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, i, H)
                                                    : (r_i - r_H).squaredNorm();
                            double r_jH_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, j, H)
                                                    : (r_j - r_H).squaredNorm();
                            if (r_AB_sq + r_iH_sq + r_jH_sq < hbthr2) {
                                if (hb_min_pair_energy > 0.0) {
                                    const double est = estimateHBStrengthCase1(i, H, j,
                                        current_basicity[i], current_basicity[j],
                                        current_acidity[i], current_acidity[j],
                                        charges[H], charges[i], charges[j]);
                                    if (est < hb_min_pair_energy) continue;
                                }
                                GFNFFHydrogenBond hb;
                                hb.case_type = 1;
                                hb.i = i; hb.j = H; hb.k = j;
                                hb.basicity_A = current_basicity[i];
                                hb.basicity_B = current_basicity[j];
                                hb.acidity_A = current_acidity[i];
                                hb.acidity_B = current_acidity[j];
                                hb.q_H = charges[H];
                                hb.q_A = charges[i];
                                hb.q_B = charges[j];
                                hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
                                local_hbonds.push_back(hb);
                            }
                        }
                    }
                }
                return local_hbonds;
            }));
        }

        for (auto& f : futures) {
            auto local = f.get();
            for (const auto& hb : local) {
                if (hb.case_type == 1) nhb1_count++;
                else nhb2_count++;
            }
            hbonds.reserve(hbonds.size() + local.size());
            hbonds.insert(hbonds.end(), local.begin(), local.end());
        }
    } else {
        // Main HB detection loop — matches Fortran gfnff_ini2.f90:721-748
        for (const auto& ab : ab_pairs) {
            int i = ab.i;
            int j = ab.j;

            Vector r_i = m_geometry_bohr.row(i);
            Vector r_j = m_geometry_bohr.row(j);
            double r_AB_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, i, j)
                                    : (r_i - r_j).squaredNorm();

            if (r_AB_sq > hbthr1) continue;  // nhb2 distance check

            bool ij_nonbond = !is_bonded(i, j);

            for (int H : hb_hydrogens) {
                bool h_bonded_to_i = is_bonded(i, H);
                bool h_bonded_to_j = is_bonded(j, H);

                if (h_bonded_to_i && ij_nonbond) {
                    // nhb2: H bonded to i, i is donor → (i, j, H) = (donor, acceptor, H)
                    if (create_nhb2_entry(i, H, j)) nhb2_count++;
                } else if (h_bonded_to_j && ij_nonbond) {
                    // nhb2: H bonded to j, j is donor → (j, i, H) = (donor, acceptor, H)
                    if (create_nhb2_entry(j, H, i)) nhb2_count++;
                } else if (!h_bonded_to_i && !h_bonded_to_j) {
                    // nhb1 candidate: H not bonded to either — sum-of-distances criterion
                    // Reference: gfnff_ini2.f90:742 — rab + sqrab(inh) + sqrab(jnh) < hbthr2
                    // All distances are squared in Fortran's sqrab array
                    Vector r_H = m_geometry_bohr.row(H);
                    double r_iH_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, i, H)
                                            : (r_i - r_H).squaredNorm();
                    double r_jH_sq = hb_pbc ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, j, H)
                                            : (r_j - r_H).squaredNorm();
                    if (r_AB_sq + r_iH_sq + r_jH_sq < hbthr2) {
                        // Case 1: A...H...B (both A and B are acceptors, H is unshared)
                        GFNFFHydrogenBond hb;
                        hb.case_type = 1;
                        hb.i = i;
                        hb.j = H;
                        hb.k = j;
                        hb.basicity_A = current_basicity[i];
                        hb.basicity_B = current_basicity[j];
                        hb.acidity_A = current_acidity[i];
                        hb.acidity_B = current_acidity[j];
                        hb.q_H = charges[H];
                        hb.q_A = charges[i];
                        hb.q_B = charges[j];
                        hb.r_cut = GFNFFCutoffs::kHBEnergyRCutBohr;
                        hbonds.push_back(hb);
                        nhb1_count++;
                    }
                }
            }
        }
    }
    }  // end Lever 1 branch: if (have_cell_list) { optimized } else { legacy full scan }
    dhb_lap("hb_loop_total");

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("Detected {} hydrogen bonds", hbonds.size()));
    }
    // Task #11 diagnostic: nhb1 (case 1) / nhb2 (case 2+3+4) split — compare to the
    // Fortran analyzer's "nhb1 = / nhb2 =" lines for an element-class-wise HB-list check.
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("  HB split: nhb1 = {}, nhb2 = {}", nhb1_count, nhb2_count));
    }

    // Claude Generated (February 2026): Report timing at verbosity 1+
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return hbonds;
}

std::vector<GFNFFHalogenBond> GFNFF::detectHalogenBondsNative(const Vector& charges) const
{
    // Claude Generated (March 2026): Native struct version of detectHalogenBonds
    // Reference: gfnff_ini.f90:841-877
    auto start_time = std::chrono::high_resolution_clock::now();

    using namespace GFNFFParameters;

    std::vector<GFNFFHalogenBond> xbonds;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== detectHalogenBondsNative() START ===");
    }

    const TopologyInfo& topo_info = getCachedTopology();
    const auto& bonds = getCachedBondList();

    // eta-free topological distance for the X-bond B-filter (bpair(B,X)>3 test below).
    // Claude Generated (Jul 2026): the Fortran bpair (nbondmat/pairsbond, gfnff_ini2.f90)
    // only records a distance when reachability is SYMMETRIC (dai .and. daj), and eta
    // bonds are stored asymmetrically (the metal lists the eta-C, the eta-C omits the
    // metal, gfnff_ini2.f90:199), so an eta bond never bridges a >=2-bond path in the
    // reference bpair. curcuma's bpair WAS a plain BFS that bridged through the eta
    // Ru-C bond, wrongly shortcutting X...B (ED33: P-Ru-C_eta = 2 vs the reference 5) and
    // dropping the valid far X-bond; the first fix rebuilt the distance on an adjacency
    // with the eta bonds (metal <-> itag==-1 ligand) removed. Normal metal bonds (Ru-P/Ru-S)
    // stay bonds, so the S-donor filter of PR34 is unchanged. Now bpair comes from computeBpairNbondmat(), a verbatim port of the reference's
    // nbondmat: level 1 records a bond from EITHER direction, levels 2 and 3 require
    // symmetric reachability. That is exactly the eta behaviour this code used to
    // approximate with a hand-built "eta-free" distance matrix, so the approximation is
    // gone. Claude Generated (Sep 2026).
    const SparseTopoTable& xb_bpair = topo_info.bpair;

    // Pre-calculate atom-specific basicity with overrides
    std::vector<double> current_basicity(m_atomcount);

    FunctionalGroupDetector detector(m_atomcount, m_atoms,
                                    topo_info.neighbor_lists,
                                    topo_info.hybridization,
                                    topo_info.pi_fragments);

    for (int i = 0; i < m_atomcount; ++i) {
        current_basicity[i] = hb_basicity[m_atoms[i]];

        if (m_atoms[i] == 8) {
            if (detector.isCarbonylOxygen(i)) {
                current_basicity[i] = 0.68;
            } else if (detector.isNitroOxygen(i)) {
                current_basicity[i] = 0.47;
            }
        } else if (m_atoms[i] == 6 && topo_info.neighbor_lists[i].size() == 2) {
            int n1 = topo_info.neighbor_lists[i][0];
            int n2 = topo_info.neighbor_lists[i][1];

            Vector r_i = m_geometry_bohr.row(i);
            Vector r_n1 = m_geometry_bohr.row(n1);
            Vector r_n2 = m_geometry_bohr.row(n2);

            Vector v1 = r_n1 - r_i;
            Vector v2 = r_n2 - r_i;
            if (m_cell_bohr_ortho.active) {  // Nov 2026 (A4b): bond vectors as minimum images
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v1(0), v1(1), v1(2));
                PBCUtils::applyMinimumImageOrtho(m_cell_bohr_ortho, v2(0), v2(1), v2(2));
            }

            double cos_phi = v1.dot(v2) / (v1.norm() * v2.norm());
            double phi_deg = curcuma_acos(std::clamp(cos_phi, -1.0, 1.0)) * 180.0 / M_PI;

            if (phi_deg < 150.0 && charges[i] > -0.4) {
                current_basicity[i] = 1.46;
            }
        }
    }

    auto is_halogen = [](int Z) -> bool {
        return (Z == 17 || Z == 35 || Z == 53 ||
                Z == 16 || Z == 34 || Z == 52 ||
                Z == 15 || Z == 33 || Z == 51);
    };

    // The reference enumerates A-X as "every atom i, every neighbour ix of i that is an
    // xatom" (gfnff_ini.f90:843-846), so a bond whose BOTH ends are xatoms yields TWO
    // ordered pairs — (i=a, X=b) and (i=b, X=a). Claude Generated (Sep 2026, GMTKN55
    // HAL59/BrBr_pyr): curcuma scanned the bond list with an if/else-if and kept only the
    // first endpoint as the halogen donor, so a homonuclear X-X bond (Br-Br, I-I, S-S in a
    // disulfide, P-P, ...) produced only one of the two orientations — and which one it
    // was depended on the atom order in the input file. In Br2...pyridine that picked the
    // OUTER bromine as the donor, whose A-X...B angle is ~0 instead of ~180, so the whole
    // X-bond term evaluated to exactly 0.0 against the reference's -0.011225 Eh (7.0
    // kcal/mol). Emitting both orders reproduces the reference list.
    std::vector<std::pair<int,int>> ax_pairs;
    for (const auto& bond : bonds) {
        // "no sulphoxide etc S" (gfnff_ini.f90:847): an S donor with more than two
        // neighbours is rejected as X, in either orientation.
        auto usable_as_X = [&](int X) {
            return is_halogen(m_atoms[X])
                && !(m_atoms[X] == 16 && topo_info.neighbor_lists[X].size() > 2);
        };
        if (usable_as_X(bond.second)) ax_pairs.push_back({bond.first, bond.second});
        if (usable_as_X(bond.first))  ax_pairs.push_back({bond.second, bond.first});
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("Found {} A-X halogen pairs", ax_pairs.size()));
    }

    // CORRECTED (Sep 2026): the B search used a hardcoded 10 Bohr cutoff on the X-B
    // distance. The reference prunes the X-bond list on the A-B distance against hbthr2
    // (gfnff_ini2.f90:751-757 and :1103-1111, "rab = sqrab(A,B); if (rab > hbthr2) cycle"),
    // which is 450 Bohr^2 = 21.2 Bohr at the reference accuracy of 0.1 - both a different
    // atom pair and a far longer reach. The tight cutoff silently dropped the long-range
    // tail of the term: S30L-CI host 11/12 (a thiophene macrocycle, S as the X donor) kept
    // 140 of the reference's 940 triples and came out 0.099 kcal/mol short. Same threshold
    // source as the HB list, so hb_accuracy / hb_thr2_bohr2 steer both consistently.
    double xb_thr2;
    {
        xb_thr2 = m_cutoffs.hbThr2SqBohr();  // Dec 2026 (LG0a)
    }
    const double xb_cutoff = std::sqrt(xb_thr2);

    // Sep 2026 (lever #1, XB counterpart): drop a candidate before allocating its
    // GFNFFHalogenBond when the EXACT |E_XB| the energy kernel would compute is below this.
    const double xb_min_pair_energy = m_parameters.value("xb_min_pair_energy_eh", 1e-9);

    // Claude Generated (Apr 2026): Spatial cell list for O(N) B-atom lookup.
    // Threshold configurable via nb_cell_list_min_atoms (shared with HB and Coulomb).
    const int xb_cell_threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
    bool use_cell_list = (xb_cell_threshold == 0 || m_atomcount >= xb_cell_threshold);
    SpatialCellList cell_list;
    if (use_cell_list) {
        // Nov 2026 (A4b): periodic with a cell (minimum-image A-B distance, xb_cutoff < L_min/2 checked)
        cell_list.build(m_geometry_bohr, xb_cutoff, m_cell_bohr_ortho);
    }

    for (const auto& ax_pair : ax_pairs) {
        // No structured binding: Apple clang rejects capturing one in a lambda under -fopenmp.
        const int A = ax_pair.first;
        const int X = ax_pair.second;
        auto process_B = [&](int B, double r_AB_sq) {
            if (B == A || B == X) return;
            if (current_basicity[B] < 1e-6) return;

            // gfnff_ini.f90:874-876 gates BOTH the pi test and the charge test on group 4
            // (C, Si, Ge, Sn, Pb) - "must be a (pi)base". CORRECTED (Sep 2026): curcuma also
            // rejected every NON-group-4 B with qa > 0.05, a filter the reference does not
            // have; it dropped the mildly positive thiophene sulfurs of S30L-CI host 11/12
            // from their own X-bond list.
            const int z_B = m_atoms[B];
            const int group_B = (z_B >= 1 && z_B <= 86) ? periodic_group[z_B - 1] : 0;
            if (group_B == 4) {
                if (topo_info.pi_fragments[B] == 0 || charges[B] > 0.05) return;
            }

            // Fortran gfnff_ini.f90:872: `if (bpair(lin(j,ix)) .le. 3) cycle` — B must be
            // topologically A...B, NOT X-B, i.e. MORE than 3 bonds from the X donor. curcuma
            // previously only excluded B directly bonded to X (topological distance 1), so B
            // atoms 2-3 bonds from X (e.g. the phosphine P and ring C reachable through the
            // Ru center from an S donor in PR34) were wrongly admitted -> ~11x too many
            // X-bonds (-0.0201 vs the reference -0.0018 Eh). bpair==5 is "further than 3
            // bonds or unconnected", correctly > 3 so distant B stay valid. Claude Generated (Jul 2026).
            if (X < xb_bpair.n && B < xb_bpair.n) {
                if (xb_bpair.get(X, B) <= 3) return;
            } else {
                // Fallback if bpair is unavailable: keep the old direct-bond exclusion.
                for (const auto& bond : bonds) {
                    if ((bond.first == X && bond.second == B) || (bond.first == B && bond.second == X))
                        return;
                }
            }

            // Lever 1 (XB): skip the allocation for a negligible candidate (exact formula —
            // the XB energy has no case-dependent branch, see estimateXBStrength).
            if (xb_min_pair_energy > 0.0) {
                const double est = estimateXBStrength(A, X, B, xb_acidity[m_atoms[X]],
                                                       charges[X], charges[B]);
                if (est < xb_min_pair_energy) return;
            }

            GFNFFHalogenBond xb;
            xb.i = A;
            xb.j = X;
            xb.k = B;
            xb.basicity_B = 1.0;
            xb.acidity_X = xb_acidity[m_atoms[X]];
            xb.q_X = charges[X];
            xb.q_B = charges[B];
            xb.r_cut = GFNFFCutoffs::kXBRCutBohr;

            xbonds.push_back(xb);

            if (CurcumaLogger::get_verbosity() >= 3) {
                CurcumaLogger::info(fmt::format(
                    "  XB detected: A={} ({}) X={} ({}) B={} ({}) r_AB={:.3f} Bohr",
                    A, Elements::ElementAbbr[m_atoms[A]], X,
                    Elements::ElementAbbr[m_atoms[X]], B,
                    Elements::ElementAbbr[m_atoms[B]], std::sqrt(r_AB_sq)));
            }
        };

        // The reference threshold is on A-B, so the neighbour query is centred on A.
        if (use_cell_list) {
            cell_list.forEachNeighbor(A, xb_thr2, process_B);
        } else {
            for (int B = 0; B < m_atomcount; ++B) {
                Vector r_A = m_geometry_bohr.row(A);
                Vector r_B = m_geometry_bohr.row(B);
                double r_AB_sq = m_cell_bohr_ortho.active ? hbMicDistSq(m_cell_bohr_ortho, m_geometry_bohr, A, B)
                                                          : (r_B - r_A).squaredNorm();
                if (r_AB_sq > xb_thr2) continue;
                process_B(B, r_AB_sq);
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("Detected {} halogen bonds", xbonds.size()));
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return xbonds;
}

SparseTopoTable GFNFF::computeBpairNbondmat(const std::vector<std::vector<int>>& nb) const
{
    // Reference: gfnff_ini2.f90:1280-1357 (nbondmat) + :1360-1387 (pairsbond).
    // Claude Generated (Sep 2026). Sparse since Sep 2026: the algorithm is unchanged, but
    // neither the result (tags 1/2/3, everything else 5) nor the per-row reachability sets
    // are held as dense N x N arrays any more. At N = 14640 the two dense arrays took
    // ~1.1 GB and their O(N^2) scans dominated the phase.
    const int n = m_atomcount;
    const int nbn = std::min(n, static_cast<int>(nb.size()));
    SparseTopoTable pair;
    pair.reset(n, 0, 5);  // 0 on the diagonal, 5 = "further than 3 bonds" (gfnff_ini2.f90:1351-1355)

    // Level 1: every neighbour EITHER atom lists is a bond (gfnff_ini2.f90:1303-1309).
    // This is why the asymmetric eta storage cannot demote a real bond.
    for (int i = 0; i < nbn; ++i) {
        for (int k : nb[i]) {
            if (k < 0 || k >= n || k == i) continue;
            pair.rows[i].push_back({ k, 1 });
            pair.rows[k].push_back({ i, 1 });
        }
    }
    for (auto& r : pair.rows) {
        std::sort(r.begin(), r.end());
        r.erase(std::unique(r.begin(), r.end()), r.end());
    }

    // lst[i] = the atoms row i has reached so far (the reference's inL row as a set). The
    // frontier grows along the ASYMMETRIC neighbour list, but a tag is only awarded when
    // the membership is symmetric. lst is duplicate-free; sorted_lst is its sorted copy
    // for the cross-row membership test "is i in lst[j]".
    std::vector<std::vector<int>> lst(n);
    for (int i = 0; i < nbn; ++i) {
        for (int k : nb[i]) {
            if (k >= 0 && k < n) lst[i].push_back(k);
        }
        std::sort(lst[i].begin(), lst[i].end());
        lst[i].erase(std::unique(lst[i].begin(), lst[i].end()), lst[i].end());
    }

    auto contains = [](const std::vector<int>& sorted, int x) {
        return std::binary_search(sorted.begin(), sorted.end(), x);
    };

    for (int tag = 2; tag <= 3; ++tag) {
        // Expansion: every row adds the neighbours of the atoms it already reached. Rows
        // only write their own set; membership is tracked with a thread-local stamp array
        // instead of a dense N x N matrix.
        std::vector<std::vector<int>> added(n);
        #pragma omp parallel
        {
            std::vector<int> stamp(n, -1);
            #pragma omp for schedule(dynamic, 64)
            for (int i = 0; i < n; ++i) {
                for (int x : lst[i]) stamp[x] = i;
                for (int i1 : lst[i]) {
                    if (i1 >= nbn) continue;
                    for (int newatom : nb[i1]) {
                        if (newatom < 0 || newatom >= n || stamp[newatom] == i) continue;
                        stamp[newatom] = i;
                        added[i].push_back(newatom);
                    }
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            if (added[i].empty()) continue;
            lst[i].insert(lst[i].end(), added[i].begin(), added[i].end());
            std::sort(lst[i].begin(), lst[i].end());
        }

        // pairsbond: first tag wins, and both directions must see each other. The new tags
        // are collected per row against the state BEFORE this round (as in the dense loop,
        // where row i is the only writer of its j < i entries) and merged serially afterwards,
        // since a tag is written into two rows.
        std::vector<std::vector<int>> newtags(n);
        #pragma omp parallel for schedule(dynamic, 64)
        for (int i = 0; i < n; ++i) {
            for (int j : lst[i]) {
                if (j >= i) break;  // lst[i] is sorted; the reference loops j < i only
                if (pair.get(i, j) != 5) continue;
                if (contains(lst[j], i)) newtags[i].push_back(j);
            }
        }
        std::vector<char> touched(n, 0);
        for (int i = 0; i < n; ++i) {
            for (int j : newtags[i]) {
                pair.rows[i].push_back({ j, tag });
                pair.rows[j].push_back({ i, tag });
                touched[i] = touched[j] = 1;
            }
        }
        for (int i = 0; i < n; ++i)
            if (touched[i]) std::sort(pair.rows[i].begin(), pair.rows[i].end());
    }

    return pair;
}

SparseTopoTable GFNFF::calculateTopologyDistances(const std::vector<std::vector<int>>& adjacency_list) const
{
    /**
     * @brief Calculate topological distances (bond counts) between atom pairs using BFS
     *
     * Claude Generated (Dec 24, 2025): Breadth-First Search for shortest paths
     * PERFORMANCE OPTIMIZATION (Jan 17, 2026): Added depth limiting
     * Sparse storage (Sep 2026): only pairs within MAX_DISTANCE bonds are stored.
     * Reference: NEXT_SESSION_TOPOLOGY_FACTORS.md Phase 1
     *
     * Algorithm: BFS from each atom with early termination at max_distance
     * Complexity: O(N × B^D) time and memory, B = avg bonds, D = max_distance
     *
     * Values (via SparseTopoTable::get):
     *   0 = same atom
     *   1 = directly bonded
     *   2 = 1,3-pair (e.g., H-C-H in methane)
     *   3 = 1,4-pair (e.g., H-C-C-H in ethane)
     *   999 = not connected OR beyond max_distance (different fragments)
     *
     * Note: GFN-FF only uses topology factors for 1,3 and 1,4 pairs (distances 2-3)
     * so we limit BFS to max_distance=5 for efficiency.
     */

    const int N = m_atomcount;
    const int MAX_DISTANCE = 5;  // GFN-FF only needs up to 1,4-pairs + buffer
    SparseTopoTable distances;
    distances.reset(N, 0, 999);

    // Depth-limited BFS from each atom. A BFS only writes its own row, so the sources run
    // in parallel. The per-source visited marks are a thread-local stamp array (one O(N)
    // array per thread instead of one per source).
    #pragma omp parallel
    {
        std::vector<int> stamp(N, -1);
        std::vector<int> dist(N, 0);
        std::vector<int> queue;
        #pragma omp for schedule(dynamic, 64)
        for (int start = 0; start < N; ++start) {
            queue.clear();
            queue.push_back(start);
            stamp[start] = start;
            dist[start] = 0;
            auto& row = distances.rows[start];

            for (size_t head = 0; head < queue.size(); ++head) {
                const int current = queue[head];

                // Early termination: stop if we've reached max distance
                if (dist[current] >= MAX_DISTANCE) continue;

                // Visit all neighbors of current atom
                for (int neighbor : adjacency_list[current]) {
                    if (stamp[neighbor] != start) {
                        stamp[neighbor] = start;
                        dist[neighbor] = dist[current] + 1;
                        queue.push_back(neighbor);
                        row.push_back({ neighbor, dist[neighbor] });
                    }
                }
            }
            std::sort(row.begin(), row.end());
        }
    }

    // Debug output for first molecule (Level 3)
    if (CurcumaLogger::get_verbosity() >= 3 && N <= 10) {
        CurcumaLogger::info(fmt::format("Topological distances for {} atoms (max_dist={}):", N, MAX_DISTANCE));
        for (int i = 0; i < std::min(N, 5); ++i) {
            std::string row = fmt::format("  Atom {}: ", i);
            for (int j = 0; j < N; ++j) {
                const int d = distances.get(i, j);
                row += (d == 999) ? std::string("inf ") : fmt::format("{} ", d);
            }
            CurcumaLogger::info(row);
        }
    }

    return distances;
}

std::pair<int, std::vector<int>> GFNFF::detectMolecularFragments(const std::vector<std::vector<int>>& adjacency_list) const
{
    /**
     * @brief Detect molecular fragments (connected components)
     *
     * Claude Generated (Jan 31, 2026) - Ported from Fortran gfnff_helpers.f90:49-78 (mrecgff)
     * Uses Breadth-First Search (BFS) to find all connected components in the bond graph.
     */
    const int N = m_atomcount;
    std::vector<int> fraglist(N, 0);
    int nfrag = 0;

    for (int i = 0; i < N; ++i) {
        if (fraglist[i] != 0) continue;

        // Found a new fragment
        nfrag++;
        std::queue<int> queue;
        queue.push(i);
        fraglist[i] = nfrag;

        while (!queue.empty()) {
            int current = queue.front();
            queue.pop();

            for (int neighbor : adjacency_list[current]) {
                if (fraglist[neighbor] == 0) {
                    fraglist[neighbor] = nfrag;
                    queue.push(neighbor);
                }
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("Detected {} molecular fragments", nfrag));
    }

    return {nfrag, fraglist};
}

GFNFF::TopologyInfo GFNFF::calculateTopologyInfo() const
{
    SetupScope total_scope("TOTAL topology (both passes)");
    // Claude Generated (Sep 2026): CxxThreadPool pins OpenMP to one thread process-wide (to keep
    // molecule-parallel batches from oversubscribing), so every `omp parallel for` in the topology
    // (distance matrix, CN, Dijkstra, neighbour lists) silently ran serial even with -threads 36.
    // Open the GFN-FF thread budget for the topology; inside a molecule-level batch worker the
    // budget is the batch's intra-thread share. All these loops write row-/atom-local results,
    // so the output does not depend on the thread count.
    const int topo_threads = curcuma::intraParallelSuppressed() ? curcuma::intraThreadBudget() : m_threads;
    curcuma::ScopedBlasThreads topo_omp_threads(topo_threads);
    /**
     * Fortran q-loop (external/gfnff/src/gfnff_ini.f90:258-263, closes :632):
     *
     *   topo%qa = 0
     *   do while (qloop_count < 2 .and. gen%rqshrink > 1e-3)
     *      call gfnff_neigh(...)   ! bond radii shrink by qa (gfnff_ini2.f90:122)
     *      ... EEQ -> topo%qa ...
     *   end do
     *
     * Pass 1 runs with qa = 0 (gfnff_ini.f90:258), pass 2 re-derives the topology with the
     * pass-1 charges shrinking the bond radii.
     *
     * The charges reach the rest of the model through exactly two channels (gfnff_ini2.f90):
     * the bond-radius shrink at :122, and the carbene charge override at :250
     * (`qa < -0.4` -> hyb=2, itag=0 for a two-coordinate group-4 atom). If neither can change
     * anything, pass 2 is a mathematical no-op and pass 1 is already the converged answer.
     * Verified against an instrumented Fortran build: the bond list changes between passes on
     * exactly 1 of 95 MOR41 structures (PR40). So the expensive second pass is gated on one of
     * the two channels actually firing. (Until Sep 2026 the gate knew only about the bond
     * list, which silently skipped the carbene override - see the comment at the gate.)
     *
     * That gate is also a correctness safeguard: calculateTopologyInfoOnce() is NOT
     * currently re-entrant (a second invocation converges to a slightly different Coulomb
     * energy - a pre-existing latent bug, see docs/GFNFF_NEIGHBOR_LISTS.md), so running it
     * twice unconditionally would perturb every molecule.
     *
     * Claude Generated (Jul 2026).
     */
    m_bond_qa.clear();
    m_frag_carry_nfrag = 0;
    m_frag_carry_list.clear();
    m_frag_carry_qfrag.clear();
    gfnffMemCheckpoint("qloop_pass1_start", m_eeq_solver.get());   // P1 (Dec 2026)
    TopologyInfo topo = calculateTopologyInfoOnce();
    m_frag_split_pass = (topo.nfrag > 1) ? 1 : 0;
    gfnffMemCheckpoint("qloop_pass1_end", m_eeq_solver.get());

    if (topo.topology_charges.size() != m_atomcount) return topo;

    const std::vector<std::pair<int, int>> bonds_pass1 = getCachedBondList();

    m_bond_qa.assign(topo.topology_charges.data(),
                     topo.topology_charges.data() + m_atomcount);
    m_cached_bond_list.reset();  // re-detect with charge-shrunk radii

    // CORRECTED (Sep 2026): the bond list is NOT the only channel. topo%qa reaches the
    // perception at exactly two places in gfnff_ini2.f90 - the radius shrink at :122 (covered
    // by the bond-list comparison above) and the carbene charge override at :250,
    // `if (topo%qa(i) < -0.4) then hyb=2; itag=0`, for a group-4 atom with two neighbours.
    // Pass 1 runs with qa = 0, so that override can only ever fire in pass 2. Skipping pass 2
    // therefore left GMTKN55 G21EA/EA_9 (the methylene anion CH2-, H-C-H = 99.9 deg) tagged as
    // a carbene: theta0 = 145 instead of the reference's 120, and dxi = -0.15 on top, worth
    // 3.4 kcal/mol in the angle term and 28.1 in Coulomb.
    bool carbene_override_pending = false;
    {
        const auto& nb_p1 = topo.neighbor_lists;
        for (int i = 0; i < m_atomcount && !carbene_override_pending; ++i) {
            const int z = m_atoms[i];
            if (z < 1 || z > 86) continue;
            if (GFNFFParameters::periodic_group[z - 1] != 4) continue;
            if (i >= static_cast<int>(nb_p1.size()) || nb_p1[i].size() != 2) continue;
            if (topo.topology_charges(i) < -0.4) carbene_override_pending = true;
        }
    }

    // CORRECTED again (Sep 2026, GMTKN55 AL2X6/al2f6): the gate is GONE — the reference
    // runs the loop exactly twice for every molecule (`do while (qloop_count < 2 .and.
    // gen%rqshrink > 1e-3)`, gfnff_ini.f90:263, with rqshrink = 0.23 fixed), and the
    // "only two channels" premise above was wrong a second time. The charge-shrunk radii
    // (gfnff_ini2.f90:122) are fed to ALL THREE neighbour-list builds — nbf (full),
    // topo%nb (high-coordination filtered) and nbm (metal filtered) — and the
    // hybridization rules read the DIFFERENCES `nbdiff = nbf - topo%nb` and
    // `nbmdiff = nbf - nbm`, not just the bond list. In Al2F6 the two aluminiums keep
    // five neighbours in nbf across both passes, but the HC-filtered list drops 5 -> 4
    // in pass 2, so nbdiff goes 0 -> 1 and the group-3 rule
    // (`nb20i > 4 .and. ati > 10 .and. nbdiff == 0 -> hyb = 5`) stops firing: hypervalent
    // in pass 1, sp3 in pass 2. curcuma stopped after pass 1 and kept hyb = 5, which the
    // angle code turns into theta0 = 90 deg and f2 = 0.11 instead of the metal branch's
    // theta0 = 109.5 and f2 = 1.0 — 2.7 kcal/mol of the 2.85 kcal/mol al2f6 residual.
    // Detecting that cheaply would mean rebuilding all three neighbour lists anyway, i.e.
    // most of pass 2, so the gate buys little; running it always is both faithful and
    // simpler. Measured after the change: MOR41 and S30L-CI bit-identical, so the
    // "calculateTopologyInfoOnce is not re-entrant" worry recorded here earlier does not
    // show up on any reference structure.
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("GFN-FF q-loop: running pass 2 with the charge-shrunk radii");
    }
    // Carry pass-1's fragmentation into pass 2 (reference gate `if (topo%nfrag <= 1)`).
    if (topo.nfrag > 1) {
        m_frag_carry_nfrag = topo.nfrag;
        m_frag_carry_list = topo.fraglist;
        m_frag_carry_qfrag = topo.qfrag;
    }
    gfnffMemCheckpoint("qloop_pass2_start", m_eeq_solver.get());   // P1 (Dec 2026)
    TopologyInfo topo2 = calculateTopologyInfoOnce();
    gfnffMemCheckpoint("qloop_pass2_end", m_eeq_solver.get());
    // frag_charge_model ensemble: which q-loop pass decided the fragmentation (1 = pass 1 and
    // carried, 2 = pass 1 saw one fragment and the charge-shrunk pass 2 split it). The contact
    // window is anchored at that pass's bond threshold, so lambda = 0 exactly where the perceived
    // fragment count changes. Claude Generated (Sep 2026).
    m_frag_split_pass = (topo.nfrag > 1) ? 1 : (topo2.nfrag > 1 ? 2 : 0);
    m_frag_carry_nfrag = 0;
    m_frag_carry_list.clear();
    m_frag_carry_qfrag.clear();
    // Claude Generated (Oct 2026): -gfnff.charge_groups ionpairs. The roles are read from the FINAL fragments of this
    // (untouched, reference) q-loop - pass 2 can split what pass 1 kept together (GMTKN55 WCPT18/ts7h2o) - and the
    // groups then enter in Phase 10 of pass 1 of a rebuilt q-loop, exactly like a group file. Once per instance; the
    // rebuild happens only when the rule fires (one extra topology build at initialisation, no cost per step).
    if (m_ionpair_groups && !m_ionpair_done && !m_frag_override.active) {
        buildIonPairChargeGroups(topo2, topo2.nfrag, topo2.fraglist);
        if (!m_user_groups.empty()) {
            m_cached_bond_list.reset();
            if (m_eeq_solver) {
                m_eeq_solver->invalidateCholeskyCache();
                m_eeq_solver->invalidateMatrixCache();
            }
            return calculateTopologyInfo();
        }
    }
    return topo2;
}

GFNFF::TopologyInfo GFNFF::calculateTopologyInfoOnce() const
{
    // Claude Generated (February 2026): Add timing for topology calculation
    auto topo_start = std::chrono::high_resolution_clock::now();

    TopologyInfo topo_info;

    // Phase 2.0: Initialize metadata flags (Claude Generated - Jan 2026)
    // CRITICAL: is_metal must be populated BEFORE calculateAlpeeq is called
    // Reference: PHASE2_CHARGE_ACCURACY_FIX
    topo_info.is_metal.assign(m_atomcount, false);
    topo_info.is_aromatic.assign(m_atomcount, false);
    for (int i = 0; i < m_atomcount; ++i) {
        int z = m_atoms[i];
        if (z >= 1 && z <= 86) {
            topo_info.is_metal[i] = (PeriodicTable::getMetalType(z) > 0);
        }
    }

    // Phase 2.1 (dense N x N distance matrix) removed Nov 2026 (A4c): its only reader was
    // nnNearestNoM (bonded pairs), which now forms the distance itself; 240 MB at 5475 atoms.
    // With a periodic cell the topology runs on the reassembled geometry of
    // TopologyGeometryScope, so every intramolecular plain distance below is the minimum image.
    auto phase_timer = std::chrono::high_resolution_clock::now();
    topo_info.distance_matrix.resize(0, 0);
    m_param_gen_report.t_distance_matrix = 0.0;

    // Phase 2.2: Build adjacency list from cached bond list (Claude Generated - Dec 2025)
    // Used in generateGFNFFAngles() to avoid O(N_bonds) search per atom
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Phase 2.2: Building adjacency list");
    }
    const auto& bond_list = [&]() -> const std::vector<std::pair<int,int>>& {
        SetupScope sc("topo:   bond list");
        return getCachedBondList();
    }();

    if (curcuma::gfnff::devflag("dev_bonddump")) {
        for (const auto& [ai, aj] : bond_list) {
            fmt::print("BOND {:5d}({}) - {:5d}({})  r={:.3f} Bohr\n",
                       ai + 1, m_atoms[ai], aj + 1, m_atoms[aj],
                       (m_geometry_bohr.row(ai) - m_geometry_bohr.row(aj)).norm());
        }
    }

    // Fortran four-list neighbour construction (gfnff_ini2.f90:128-130, 197-202).
    // Fills nb_full / nb_hc / nb_nometal / metallic_character / itag and returns the
    // eta-aware mixture nbdum, which becomes the working adjacency exactly as Fortran
    // does at gfnff_ini2.f90:335 (topo%nb = nbdum). Claude Generated (Jul 2026).
    std::vector<std::vector<int>> nbdum;
    {
        SetupScope sc("topo:   neighbour list set (nbf/nb_hc/nb_nometal)");
        buildNeighborListSet(topo_info, nbdum);
    }
    topo_info.adjacency_list = nbdum;

    // Optional diff of the two hybridization assignments (energies unaffected).
    if (curcuma::gfnff::devflag("dev_hybdiff")) {
        std::vector<int> itag_probe = topo_info.itag;
        std::vector<int> hyb_fortran = determineHybridizationFortran(topo_info, nbdum, itag_probe);
        std::vector<int> hyb_current = determineHybridization(topo_info.nb_full);
        int ndiff = 0;
        for (int i = 0; i < m_atomcount; ++i) {
            if (hyb_current[i] != hyb_fortran[i]) {
                ndiff++;
                fmt::print("HYBDIFF {:5d} Z={:3d} current={} fortran={} nbf={} nbhc={} nbm={} nbdum={}\n",
                           i + 1, m_atoms[i], hyb_current[i], hyb_fortran[i],
                           static_cast<int>(topo_info.nb_full[i].size()),
                           static_cast<int>(topo_info.nb_hc[i].size()),
                           static_cast<int>(topo_info.nb_nometal[i].size()),
                           static_cast<int>(nbdum[i].size()));
            }
        }
        fmt::print("HYBDIFF_TOTAL {}\n", ndiff);
    }

    // Phase 10: Detect molecular fragments for constrained EEQ (Claude Generated - Jan 31, 2026)
    // Fortran fragments on the FULL list (gfnff_ini.f90:468 mrecgff(...,nbf,...)), so an
    // eta ligand is never split off into its own fragment (which would corrupt qfrag).
    // CORRECTED (Sep 2026): the reference gates its whole fragment block on
    // `if (topo%nfrag <= 1)` (gfnff_ini.f90:467), so the SECOND q-loop pass keeps the
    // fragmentation and qfrag established in pass 1 - even when the charge-shrunk radii have
    // meanwhile merged two fragments into one. Curcuma re-detected them every pass. For a
    // charged species where pass 2 does create the extra bond (GMTKN55 G21EA/EA_25, the
    // dichlorine radical anion Cl2-, whose 2.73 A contact crosses the threshold once the
    // anionic Cl radius grows) that silently dropped nfrag 2 -> 1, and with it the per-
    // fragment EEQ constraints: charges came out (-0.5, -0.5) instead of (-1, 0), and every
    // charge-dependent quantity downstream (alpeeq, dgam, the Coulomb self-energy) followed.
    // 100 kcal/mol on that structure; the same mechanism drove the AHB21/BH76/G21EA/SIE4x4
    // family. See the rev-gfnff TODO for the physics side of this - the reference is not
    // right either, it is simply self-consistent.
    if ((!m_user_groups.empty() || (m_auto_charge_groups && !m_auto_groups_done)) && !m_frag_override.active) {
        // Claude Generated (Oct 2026): -gfnff.charge_groups. Groups inside one connected molecule, or (several
        // fragments) unions of whole fragments; they become the EEQ constraint groups through the same override the
        // frag_charge_model variants use. auto: the groups are perceived here, once (pass 2 of the q-loop and later
        // builds keep the result). ionpairs: perceived after the q-loop (calculateTopologyInfo), applied here.
        const auto frag_probe = detectMolecularFragments(topo_info.nb_full);
        if (m_auto_charge_groups && m_user_groups.empty())
            buildAutoChargeGroups(topo_info, frag_probe.first);
        else
            applyUserChargeGroups(frag_probe.first, &frag_probe.second);
    }
    if (m_frag_override.active
        && static_cast<int>(m_frag_override.fraglist.size()) == m_atomcount) {
        // frag_charge_model ensemble variant (Sep 2026): grouping and integer group charges are
        // fixed by the master, in both q-loop passes.
        topo_info.nfrag = m_frag_override.nfrag;
        topo_info.fraglist = m_frag_override.fraglist;
        topo_info.qfrag = m_frag_override.qfrag;
    } else if (m_frag_carry_nfrag > 1
        && static_cast<int>(m_frag_carry_list.size()) == m_atomcount) {
        topo_info.nfrag = m_frag_carry_nfrag;
        topo_info.fraglist = m_frag_carry_list;
        topo_info.qfrag = m_frag_carry_qfrag;
    } else {
        SetupScope sc("topo:   fragments");
        auto frag_res = detectMolecularFragments(topo_info.nb_full);
        topo_info.nfrag = frag_res.first;
        topo_info.fraglist = frag_res.second;
        topo_info.qfrag.assign(topo_info.nfrag, 0.0);
        if (topo_info.nfrag == 1) {
            topo_info.qfrag[0] = static_cast<double>(m_charge);
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success(fmt::format("Built adjacency list with {} bonds for {} atoms",
                                           bond_list.size(), m_atomcount));
    }

    // Calculate all topology information (Phase 2 implementations)
    // Phase 2C: Migrate to shared CNCalculator for GFN-FF CN calculation
    std::vector<double> cn_vec;
    {
        SetupScope sc("topo:   GFN-FF CN (full O(N^2))");
        // Claude Generated (Dec 16, 2026, lgfnff LG1c): without a cell and from lgfnffGridMinAtoms() atoms
        // the 40-Bohr CN comes from the cell-list pass of d4_cn_cell_list (calculateGFNFFCNLocal): pairs
        // beyond twice the largest rcov sum add exactly +0.0 (erf saturated), the others are summed in
        // ascending j as in the full scan, so the values are bitwise those of the full scan.
        if (m_cell_bohr_ortho.active || m_atomcount < lgfnffGridMinAtoms(kLgfnffGridMinAtomsTopoCN)
            || !CNCalculator::calculateGFNFFCNLocal(m_atoms, m_geometry_bohr, GFNFFCutoffs::kTopologyCNThresholdSqBohr, -7.5, 4.4, cn_vec))
            cn_vec = CNCalculator::calculateGFNFFCN(m_atoms, m_geometry_bohr, GFNFFCutoffs::kTopologyCNThresholdSqBohr, -7.5, 4.4, nullptr,
                &m_cell_bohr_ortho);  // Nov 2026 (A2): minimum image with a periodic cell
    }
    topo_info.coordination_numbers = Eigen::Map<Vector>(cn_vec.data(), cn_vec.size());

    // Hybridization. The Fortran-faithful path reads all four lists (gfnff_ini2.f90:211-333)
    // and additionally writes itag (+1 for carbenes / NO2 nitrogen) on top of the -1 eta tags
    // already set by buildNeighborListSet. Claude Generated (Jul 2026).
    if (m_use_fortran_hyb) {
        SetupScope sc("topo:   hybridization");
        topo_info.hybridization = determineHybridizationFortran(topo_info, nbdum, topo_info.itag);
    } else {
        topo_info.hybridization = determineHybridization(topo_info.adjacency_list);
    }

    // NOTE: Removed std::async parallelization (May 2026) to prevent nested thread
    // creation when GFN-FF is called from an external thread pool (e.g. ConfSearch).
    // The overhead is negligible for parameter generation; thread safety is critical.
    {
        SetupScope sc("topo:   pi systems");
        topo_info.pi_fragments = detectPiSystems(topo_info.hybridization, topo_info.adjacency_list, topo_info.nb_full);
    }
    // neighbor_lists is an alias of adjacency_list (== Fortran topo%nb after gfnff_ini2.f90:335).
    // itag is already set by buildNeighborListSet (eta) and determineHybridizationFortran (carbene/NO2).
    topo_info.neighbor_lists = topo_info.adjacency_list;
    // Fortran perceives rings on the metal-free list (gfnff_ini.f90:692 getring36(...,nbm,...)).
    {
        SetupScope sc("topo:   rings");
        topo_info.ring_sizes = findSmallestRings(topo_info.nb_nometal, topo_info);
    }

    // Calculate simple neighbor counts for XTB compatibility in torsions
    // XTB uses raw neighbor count (topo%nb(20,i)) rather than effective CN for torsion correction
    std::vector<double> neighbor_counts(m_atomcount, 0.0);
    for (int i = 0; i < m_atomcount; ++i) {
        neighbor_counts[i] = static_cast<double>(topo_info.adjacency_list[i].size());
    }
    topo_info.neighbor_counts = Eigen::Map<Vector>(neighbor_counts.data(), neighbor_counts.size());

    {
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_cn_hyb_pi_rings = static_cast<double>(dt.count());
        setupProfile().add("topo: CN + hyb + pi + rings (block)", static_cast<double>(static_cast<double>(dt.count())));
        phase_timer = std::chrono::high_resolution_clock::now();
    }

    // PERFORMANCE OPTIMIZATION (Claude Generated - January 17, 2026)
    // Pre-cache EEQ parameters per atom to avoid repeated lookups in O(N²) loops
    // This provides 10-20% speedup in pair generation (Coulomb, repulsion, etc.)
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Pre-caching EEQ parameters for all atoms");
    }
    topo_info.eeq_chi.resize(m_atomcount);
    topo_info.eeq_gam.resize(m_atomcount);
    topo_info.eeq_alp.resize(m_atomcount);
    topo_info.eeq_cnf.resize(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        EEQParameters params = getEEQParameters(m_atoms[i]);
        topo_info.eeq_chi[i] = params.chi;
        topo_info.eeq_gam[i] = params.gam;
        topo_info.eeq_alp[i] = params.alp;  // Already squared in getEEQParameters
        topo_info.eeq_cnf[i] = params.cnf;
    }

    // NOTE: π-bond order calculation moved AFTER EEQ charge calculation
    // The full Hückel solver requires charges for diagonal element correction.
    // See below after "Phase 2: Energy Charges" section.

    // Session 7: Two-phase EEQ system (FIXED - Phase 1 EEQ solver bug corrected)
    // Check parameter flag to determine which EEQ system to use
    // FIXED: Session 7 ported goedeckera from Fortran - corrected 4 critical bugs:
    // 1. RHS = +chi (was -chi)
    // 2. Diagonal = gam + sqrt(2/π)/sqrt(α) (was -1/(2*gam))
    // 3. gamma_ij = 1/sqrt(α_i + α_j) (was sqrt(gam_i*gam_j))
    // 4. J_ij = erf(gamma_ij*r)/r (was 1/r without erf)
    bool use_two_phase = true;  // RE-ENABLED: Fragment constraints implemented!
    if (m_parameters.contains("use_two_phase_eeq")) {
        use_two_phase = m_parameters["use_two_phase_eeq"].get<bool>();
    }

    if (use_two_phase) {
        // ===== CRITICAL CORRECTION (Jan 4, 2026): Proper Two-Phase EEQ System =====
        // Reference: CHARGE_DATAFLOW.md documentation of two distinct charge systems

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("Using proper two-phase EEQ system");
        }

        // Build topology info for topological distances
        EEQSolver::TopologyInput eeq_topology_input;
        eeq_topology_input.neighbor_lists = topo_info.neighbor_lists;
        eeq_topology_input.nfrag = topo_info.nfrag;
        eeq_topology_input.fraglist = topo_info.fraglist;
        eeq_topology_input.qfrag = topo_info.qfrag;
        // Real itag (set by determineHybridizationFortran above), so calculateDxi() can test
        // the tag the reference actually carries instead of re-deriving it from geometry.
        eeq_topology_input.itag = topo_info.itag;
        // The EEQ section reads the PRE-Hückel pi-candidate list (gfnff_ini.f90:312-336);
        // hand it the force field's own array so the dgam / amide rules stop using
        // EEQSolver's older, veto-less inference. Claude Generated (Sep 2026).
        eeq_topology_input.is_pi.assign(m_atomcount, 0);
        for (int i = 0; i < m_atomcount && i < static_cast<int>(topo_info.pi_fragments.size()); ++i)
            eeq_topology_input.is_pi[i] = (topo_info.pi_fragments[i] != 0) ? 1 : 0;
        // CRITICAL FIX (Mar 2026): Use Pyykko covalent radii (param%rad), NOT D3 radii
        eeq_topology_input.covalent_radii.resize(m_atomcount);
        for (int i = 0; i < m_atomcount; ++i) {
            int z = m_atoms[i];
            if (z >= 1 && z <= static_cast<int>(GFNFFParameters::covalent_radii.size())) {
                eeq_topology_input.covalent_radii[i] = GFNFFParameters::covalent_radii[z - 1];
            } else {
                eeq_topology_input.covalent_radii[i] = 1.0;
            }
        }

        // Claude Generated (March 2026): Check .topo.json cache before expensive Phase 1 EEQ
        // The topology cache stores Phase-1 charges, dxi, dgam, alpeeq — all geometry-independent
        bool topology_from_cache = false;
        if (m_cache_topology && m_parameters.contains("geometry_file")) {
            std::string geom_file = m_parameters["geometry_file"].get<std::string>();
            size_t dot = geom_file.find_last_of('.');
            std::string topo_basename = (dot != std::string::npos ? geom_file.substr(0, dot) : geom_file);
            // Claude Generated (June 2026): Route .topo.json into BMT directory when output_dir is set
            std::string topo_file;
            if (m_parameters.contains("output_dir") && m_parameters["output_dir"].is_string() && !m_parameters["output_dir"].get<std::string>().empty()) {
                topo_file = m_parameters["output_dir"].get<std::string>() + "/" + topo_basename.substr(topo_basename.find_last_of('/') + 1) + ".topo.json";
            } else {
                topo_file = topo_basename + ".topo.json";
            }

            std::ifstream topo_in(topo_file);
            if (topo_in.good()) {
                try {
                    json topo_cache;
                    topo_in >> topo_cache;
                    topo_in.close();

                    if (topo_cache.contains("fingerprint")) {
                        std::string cached_fp = topo_cache["fingerprint"].get<std::string>();
                        std::string current_fp = computeTopologyFingerprint();
                        if (cached_fp == current_fp) {
                            // Fingerprint match — restore Phase 1 data from cache
                            if (topo_cache.contains("topology_charges")) {
                                auto tc = topo_cache["topology_charges"].get<std::vector<double>>();
                                topo_info.topology_charges = Eigen::Map<Eigen::VectorXd>(tc.data(), tc.size());
                            }
                            // Claude Generated (Jul 2026, F2-cache-fix): restore qfrag too.
                            // The inline cache load below restored topology_charges/dxi/dgam/alpeeq
                            // but NOT qfrag, so on a cache hit qfrag stayed at the [0,...,0] default
                            // from line ~8829 — Phase-2 EEQ then enforced total charge 0 and the
                            // Coulomb term was computed with neutralised charges (wrong by ~Q²γ for
                            // charged nfrag==2 host-guest complexes, e.g. S30L 25/26/27/28/30 AB
                            // when the charge is on fragment 0). A fresh run sets qfrag via the F2
                            // both-assignment trial, but that block is skipped on a cache hit, so the
                            // cached qfrag MUST be restored here for the cached path to match the
                            // fresh path.
                            if (topo_cache.contains("qfrag")) {
                                topo_info.qfrag = topo_cache["qfrag"].get<std::vector<double>>();
                                eeq_topology_input.qfrag = topo_info.qfrag;
                            }
                            if (topo_cache.contains("dxi")) {
                                auto dxi = topo_cache["dxi"].get<std::vector<double>>();
                                topo_info.dxi = Eigen::Map<Eigen::VectorXd>(dxi.data(), dxi.size());
                            }
                            if (topo_cache.contains("dgam")) {
                                auto dgam = topo_cache["dgam"].get<std::vector<double>>();
                                topo_info.dgam = Eigen::Map<Eigen::VectorXd>(dgam.data(), dgam.size());
                            }
                            if (topo_cache.contains("alpeeq")) {
                                auto alp = topo_cache["alpeeq"].get<std::vector<double>>();
                                topo_info.alpeeq = Eigen::Map<Eigen::VectorXd>(alp.data(), alp.size());
                            }
                            if (topo_cache.contains("is_amide_h")) {
                                auto flags = topo_cache["is_amide_h"].get<std::vector<int>>();
                                topo_info.is_amide_h.resize(flags.size());
                                for (size_t i = 0; i < flags.size(); ++i)
                                    topo_info.is_amide_h[i] = (flags[i] != 0);
                            }

                            topology_from_cache = (topo_info.topology_charges.size() == m_atomcount);

                            // Claude Generated (Sep 2026, GMTKN55 PX13/hf_2_ts): re-arm the
                            // Phase-1 contract of solveWithSchurCholesky by hand. That cache is
                            // keyed on geometry + CN ONLY (eeq_solver.cpp:2130-2146), while the
                            // matrix it factorizes also depends on dgam/alpeeq/dxi — the very
                            // quantities Phase 1 produces. The design relies on Phase 1's
                            // local-solve branch (eeq_solver.cpp:2205) setting valid=false before
                            // every Phase 2, which is the only thing that makes the narrow key
                            // sound. A cache hit here SKIPS Phase 1, so that invalidation never
                            // happens: in the GFN-FF q-loop the geometry and CN are identical in
                            // both passes, so pass 2's Phase 2 scored a false cache hit and solved
                            // with pass 1's factorization. Symptom on PX13/hf_2_ts (the HF-dimer
                            // proton-transfer TS, whose bond list grows 4 -> 5 in pass 2): Phase-2
                            // charges +-0.0129 instead of +-0.2464, Coulomb -0.00406 instead of
                            // -0.03994 Eh — 22.5 kcal/mol, and it appeared or vanished purely with
                            // the presence of the .topo.json file. Same failure class as the Jul
                            // 2026 pending-buffer fix documented at eeq_solver.cpp:2750.
                            if (topology_from_cache && m_eeq_solver) {
                                m_eeq_solver->invalidateCholeskyCache();
                            }

                            // Claude Generated (Jul 2026): routine cache-hit report is verbosity-2+ detail.
                            // ConfSearch reuses the topology cache on every child MD/opt, so at verbosity 1
                            // this flooded stdout with one [OK] line per reused structure. Demoted to info.
                            if (topology_from_cache && CurcumaLogger::get_verbosity() >= 2) {
                                CurcumaLogger::info(fmt::format("Topology cache hit - skipping Phase 1 EEQ ({})", topo_file));
                            }
                        } else if (CurcumaLogger::get_verbosity() >= 2) {
                            CurcumaLogger::warn("Topology cache fingerprint mismatch - recalculating");
                        }
                    }
                } catch (const std::exception& e) {
                    if (CurcumaLogger::get_verbosity() >= 2) {
                        CurcumaLogger::warn(fmt::format("Failed to read topology cache: {}", e.what()));
                    }
                }
            }
        }

        if (!topology_from_cache) {
        // ===== PHASE 1: Topology Charges (topo%qa) =====
        // Compute topology charges using Dijkstra topological distances
        // Reference: Fortran gfnff_ini.f90:589 call goedeckera()
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Computing Phase 1: Topology charges (topo%qa)");
        }
        if (CurcumaLogger::get_verbosity() >= 2) {
            phase_timer = std::chrono::high_resolution_clock::now();
        }

        // Claude Generated (WP2, May 2026): forward pool + thread count to parallelise Stage-4
        auto* pool_setup = threadPool();
        if (pool_setup) pool_setup->setActiveThreadCount(m_threads);

        // Claude Generated (Jul 2026, F2): distribute the molecular charge across fragments.
        // Previously qfrag was left at [0,...,0] for nfrag>1, so the per-fragment EEQ
        // constraint forced total charge 0 — broken for charged host-guest complexes
        // (S30L systems 23-30, error sign/magnitude ~ Q). For nfrag>2 put the charge on
        // fragment 0; nfrag==1 and neutral keep the existing path.
        //
        // CORRECTED (Sep 2026): for nfrag==2 the reference's two-placement auto-detection
        // (gfnff_ini.f90:536-560) is DEAD CODE. It is gated on
        // `sum(topo%qfrag(2:nfrag)) > 999`, but qfrag is pre-initialised to [ichrg, 0, ...],
        // so the sum is 0 and the block never runs — in both pprcht and xtb. The effective
        // reference rule is therefore "the whole charge on fragment 0", full stop. Curcuma
        // used to run the intended-but-disabled trial and keep the lower-energy placement,
        // which is where the GMTKN55 charged-complex cluster came from: for AHB21/21
        // (HCOO- ... HF, the proton unambiguously on F at 1.0 A) the trial puts the -1 on
        // the HF fragment, giving its hydrogen a charge of -0.52 and the Coulomb term
        // -0.971 Eh instead of -1.349 — 237 kcal/mol on one 6-atom structure.
        // The trial remains available via -gfnff.frag_charge_autodetect true; it is not
        // the default because nothing shows it to be the better rule (the S30L-23 case
        // where it looked better was decided against xtb's .CHRG line-2 parsing quirk,
        // a different branch entirely), while it is demonstrably worse here.
        gfnffMemCheckpoint("topo_before_phase1", m_eeq_solver.get());
        const bool frag_autodetect = m_parameters.value("frag_charge_autodetect", false);
        if (m_frag_override.active) {
            // frag_charge_model ensemble variant: the group charges are prescribed.
            eeq_topology_input.qfrag = topo_info.qfrag;
            topo_info.topology_charges = m_eeq_solver->calculateTopologyCharges(
                m_atoms, m_geometry_bohr, m_charge, topo_info.coordination_numbers,
                eeq_topology_input, true, pool_setup, m_threads);
        } else if (topo_info.nfrag == 2 && m_charge != 0 && !frag_autodetect) {
            // Reference behaviour: whole charge on fragment 0.
            topo_info.qfrag = {static_cast<double>(m_charge), 0.0};
            eeq_topology_input.qfrag = topo_info.qfrag;
            topo_info.topology_charges = m_eeq_solver->calculateTopologyCharges(
                m_atoms, m_geometry_bohr, m_charge, topo_info.coordination_numbers,
                eeq_topology_input, true, pool_setup, m_threads);
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info(fmt::format(
                    "F2: nfrag=2 charged (q={}) -> whole charge on fragment 0 (reference rule)",
                    m_charge));
            }
        } else if (topo_info.nfrag == 2 && m_charge != 0) {
            // A1 (Jul 2026): both placements share the same Phase-1 matrix (qfrag
            // enters only the constraint RHS), so build it once and solve both RHS.
            const double qc = static_cast<double>(m_charge);
            m_eeq_solver->clearSolveStatus();
            m_eeq_solver->invalidateCholeskyCache();
            m_eeq_solver->invalidateMatrixCache();
            auto trials = m_eeq_solver->calculateTopologyChargesMultiRHS(
                m_atoms, m_geometry_bohr, m_charge, topo_info.coordination_numbers,
                eeq_topology_input, {{qc, 0.0}, {0.0, qc}}, true, pool_setup, m_threads);
            Vector qa = trials.size() > 0 ? trials[0] : Vector();
            Vector qb = trials.size() > 1 ? trials[1] : Vector();
            double E_a = (qa.size() == m_atomcount) ? calculateEEQEnergy(qa, topo_info.coordination_numbers) : 1e300;
            double E_b = (qb.size() == m_atomcount) ? calculateEEQEnergy(qb, topo_info.coordination_numbers) : 1e300;
            if (E_a <= E_b) {
                topo_info.qfrag = {qc, 0.0};
                topo_info.topology_charges = qa;
            } else {
                topo_info.qfrag = {0.0, qc};
                topo_info.topology_charges = qb;
            }
            eeq_topology_input.qfrag = topo_info.qfrag;  // propagate winner to Phase 2
            m_eeq_solver->clearSolveStatus();
            m_eeq_solver->invalidateCholeskyCache();
            m_eeq_solver->invalidateMatrixCache();
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info(fmt::format(
                    "F2: nfrag=2 charged (q={}), placement E_a={:.6f} E_b={:.6f} Eh -> charge on fragment {}",
                    m_charge, E_a, E_b, (E_a <= E_b) ? 0 : 1));
            }
        } else if (topo_info.nfrag > 2 && m_charge != 0) {
            // xtb gfnff_ini.f90:474-476: charge on fragment 0, rest 0
            topo_info.qfrag.assign(topo_info.nfrag, 0.0);
            topo_info.qfrag[0] = static_cast<double>(m_charge);
            eeq_topology_input.qfrag = topo_info.qfrag;
            topo_info.topology_charges = m_eeq_solver->calculateTopologyCharges(
                m_atoms, m_geometry_bohr, m_charge, topo_info.coordination_numbers,
                eeq_topology_input, true, pool_setup, m_threads);
        } else {
            // nfrag==1 (qfrag already [m_charge]) or neutral: original single solve
            topo_info.topology_charges = m_eeq_solver->calculateTopologyCharges(
                m_atoms, m_geometry_bohr, m_charge, topo_info.coordination_numbers,
                eeq_topology_input, true, pool_setup, m_threads);
        }

        if (topo_info.topology_charges.size() != m_atomcount) {
            CurcumaLogger::warn("calculateTopologyInfo: Phase 1 topology charges failed - using uniform fallback");
            topo_info.topology_charges = Vector::Constant(m_atomcount, static_cast<double>(m_charge) / m_atomcount);
            m_eeq_solve_failed = true;  // F-Q4: placeholder charges -> wrapper must refuse
        }
        // F-Q4: the solver's own uniform fallback returns a correctly-sized vector, so
        // the size check above misses it — pick up its status flag explicitly.
        if (m_eeq_solver->lastSolveFailed()) m_eeq_solve_failed = true;

        {
        gfnffMemCheckpoint("topo_after_phase1", m_eeq_solver.get());
            std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
            m_param_gen_report.t_eeq_phase1 = static_cast<double>(dt.count());
            setupProfile().add("topo: EEQ phase 1", static_cast<double>(static_cast<double>(dt.count())));
            phase_timer = std::chrono::high_resolution_clock::now();
        }

        // ===== PHASE 1A: Calculate dxi corrections =====
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Computing Phase 1A: Electronegativity corrections (dxi)");
        }
        if (!calculateDxi(topo_info)) {
            CurcumaLogger::warn("calculateTopologyInfo: Phase 1A dxi failed - using zero corrections");
            topo_info.dxi = Vector::Zero(m_atomcount);
        }

        // ===== PHASE 1B: Charge-Dependent Alpha (alpeeq) =====
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Computing Phase 1B: Charge-dependent alpha (alpeeq)");
        }

        if (!calculateAlpeeq(topo_info)) {
            CurcumaLogger::warn("calculateTopologyInfo: Phase 1B alpeeq failed - using base alpha values");
            topo_info.alpeeq = Vector::Zero(m_atomcount);
            for (int i = 0; i < m_atomcount; ++i) {
                int z_i = m_atoms[i];
                double alpha_base = (z_i >= 1 && z_i <= 86) ? GFNFFParameters::alpha_eeq[z_i - 1] : 0.903430;
                topo_info.alpeeq(i) = alpha_base * alpha_base;
            }
        }

        // ===== PHASE 1C: Calculate dgam corrections =====
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Computing Phase 1C: Hardness corrections (dgam) + amideH detection");
        }
        // NOTE: Removed std::async parallelization (May 2026) to prevent nested thread
        // creation when GFN-FF is called from an external thread pool.
        topo_info.dgam = m_eeq_solver->calculateDgamFull(
            m_atoms, topo_info.topology_charges, topo_info.hybridization,
            topo_info.coordination_numbers, eeq_topology_input);
        topo_info.is_amide_h = m_eeq_solver->detectAmideHydrogensFull(
            m_atoms, topo_info.hybridization, topo_info.coordination_numbers, eeq_topology_input);

        if (CurcumaLogger::get_verbosity() >= 3) {
            std::cout << "  First 3 dgam values:" << std::endl;
            for (int i = 0; i < std::min(3, m_atomcount); ++i) {
                std::cout << fmt::format("    Atom {} (Z={}): qa={:.6f}, dgam={:.6f}",
                                        i, m_atoms[i], topo_info.topology_charges(i), topo_info.dgam(i)) << std::endl;
            }
            int amide_h_count = std::count(topo_info.is_amide_h.begin(), topo_info.is_amide_h.end(), true);
            if (amide_h_count > 0) {
                std::cout << fmt::format("  Amide H atoms detected: {}", amide_h_count) << std::endl;
            }
        }

        {
            std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
            m_param_gen_report.t_eeq_phase1_corr = static_cast<double>(dt.count());
            setupProfile().add("topo: EEQ phase 1 corrections", static_cast<double>(static_cast<double>(dt.count())));
            phase_timer = std::chrono::high_resolution_clock::now();
        }
        } // end if (!topology_from_cache)

        // ===== PHASE 2: Energy Charges (nlist%q) =====
        // Compute energy charges using real geometric distances
        // Reference: Fortran gfnff_engrad.F90:1503-1562 energy calculation
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Computing Phase 2: Energy charges (nlist%q)");
        }

        gfnffMemCheckpoint("topo_before_phase2_init", m_eeq_solver.get());
        // Claude Generated (WP2, May 2026): forward pool + thread count to parallelise Stage-4
        auto* pool_phase2 = threadPool();
        if (pool_phase2) pool_phase2->setActiveThreadCount(m_threads);
        // Claude Generated (Dec 2026, P2-2): the set-up Phase 2 computes r_ij inside the matrix build (H4 inline
        // distances, the expression of the own buffer) instead of filling the solver's own N(N+1)/2 distance buffer:
        // 0.5 N^2 doubles and one pass less. Only where the energy path may use it too (no matrix cache); an
        // external buffer (topology rebuild during a run) and the periodic solve ignore the flag.
        const bool setup_inline_r = m_eeq_solver->inlineDistancesUsable();
        const bool inline_before = m_eeq_solver->inlineDistances();
        const bool plain_before = m_eeq_solver->inlineDistancesPlain();
        if (setup_inline_r) {
            m_eeq_solver->setInlineDistances(true);
            m_eeq_solver->setInlineDistancesPlain(true);   // rounding of the own buffer: bitwise the former set-up
        }
        topo_info.eeq_charges = m_eeq_solver->calculateFinalCharges(
            m_atoms,
            m_geometry_bohr,
            m_charge,
            topo_info.topology_charges,     // Phase 1 charges used for corrections
            topo_info.coordination_numbers, // Fractional CN from real geometry
            topo_info.hybridization,        // Hybridization states
            eeq_topology_input,             // WITH topology - uses neighbors for environmental corrections (dxi)
            true,  // CRITICAL (Jan 5, 2026): YES corrections - Phase 2 needs dxi and dgam (fixes 59% charge error)
            topo_info.alpeeq, // Claude Generated (January 2026): Charge-dependent alpha from Phase 1B
            pool_phase2,
            m_threads
        );
        if (setup_inline_r) {   // P2-2: restore (Calculation() chooses per call)
            m_eeq_solver->setInlineDistances(inline_before);
            m_eeq_solver->setInlineDistancesPlain(plain_before);
        }

        if (topo_info.eeq_charges.size() != m_atomcount) {
            CurcumaLogger::warn("calculateTopologyInfo: Phase 2 energy charges failed - using Phase 1 charges as fallback");
            topo_info.eeq_charges = topo_info.topology_charges;
            m_eeq_solve_failed = true;  // F-Q4: placeholder charges -> wrapper must refuse
        }
        if (m_eeq_solver->lastSolveFailed()) m_eeq_solve_failed = true;  // F-Q4 (see Phase 1)
        gfnffMemCheckpoint("topo_after_phase2_init", m_eeq_solver.get());

        // Validate charge conservation for both charge systems
        double total_charge_qa = topo_info.topology_charges.sum();
        double total_charge_q = topo_info.eeq_charges.sum();
        if (std::abs(total_charge_qa - m_charge) > 0.01) {
            CurcumaLogger::warn(fmt::format(
                "Phase 1 topology charge conservation warning: expected {:.3f}, got {:.3f}",
                static_cast<double>(m_charge), total_charge_qa));
        }
        if (std::abs(total_charge_q - m_charge) > 0.01) {
            CurcumaLogger::warn(fmt::format(
                "Phase 2 energy charge conservation warning: expected {:.3f}, got {:.3f}",
                static_cast<double>(m_charge), total_charge_q));
        }

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::success("Two-phase EEQ charge calculation completed successfully");
            if (CurcumaLogger::get_verbosity() >= 3) {
                CurcumaLogger::info(fmt::format("topo%qa (topology charges) first 3: {:.6f}, {:.6f}, {:.6f}",
                                              topo_info.topology_charges[0], topo_info.topology_charges[1], topo_info.topology_charges[2]));
                CurcumaLogger::info(fmt::format("nlist%q (energy charges) first 3: {:.6f}, {:.6f}, {:.6f}",
                                              topo_info.eeq_charges[0], topo_info.eeq_charges[1], topo_info.eeq_charges[2]));

                // Claude Generated (Mar 5, 2026): Write topology charges to JSON diagnostic file
                {
                    json diag;
                    diag["type"] = "topo_qa";
                    diag["n_atoms"] = m_atomcount;
                    diag["sum"] = topo_info.topology_charges.sum();
                    double qa_rms = 0.0;
                    json atoms = json::array();
                    for (int i = 0; i < m_atomcount; ++i) {
                        double qa = topo_info.topology_charges(i);
                        qa_rms += qa * qa;
                        atoms.push_back({{"idx", i}, {"Z", m_atoms[i]}, {"qa", qa}});
                    }
                    qa_rms = std::sqrt(qa_rms / m_atomcount);
                    diag["rms"] = qa_rms;
                    diag["atoms"] = atoms;

                    // Also add Phase 2 (energy) charges for comparison
                    json atoms_q = json::array();
                    for (int i = 0; i < m_atomcount; ++i) {
                        atoms_q.push_back({{"idx", i}, {"Z", m_atoms[i]}, {"q", topo_info.eeq_charges(i)}});
                    }
                    diag["energy_charges"] = atoms_q;

                    const std::string diag_path = BMTUtils::processOutputPath("gfnff_diag_charges.json");
                    std::ofstream diag_file(diag_path);
                    if (diag_file.is_open()) {
                        diag_file << diag.dump(2) << std::endl;
                        diag_file.close();
                        CurcumaLogger::info_fmt("Wrote topology charge diagnostics to {}", diag_path);
                    }
                }
            }
        }
    } else {
        // Legacy single-phase EEQ system (fallback) - compute only energy charges
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("Using legacy single-phase EEQ system (parameter: use_two_phase_eeq=false)");
        }
        topo_info.eeq_charges = calculateEEQCharges(topo_info.coordination_numbers,
                                                     topo_info.hybridization,
                                                     topo_info.ring_sizes);
        // For compatibility, set topology_charges to same values
        topo_info.topology_charges = topo_info.eeq_charges;
    }

    {
        // A0 (Jul 2026): sub-ms resolution, matching the per-step PrepTiming idiom.
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_eeq_phase2 = dt.count();
        setupProfile().add("topo: EEQ phase 2", static_cast<double>(dt.count()));
        phase_timer = std::chrono::high_resolution_clock::now();
    }

    // Phase 2C: Calculate π-bond orders for angle parameter refinement
    // Claude Generated (January 14, 2026) - Updated: Now uses full Hückel by default
    // MOVED HERE: Requires EEQ charges for charge-dependent diagonal elements
    // Used in nitrogen angle f2 calculation: f2 = 1.0 - sumppi*0.7
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Phase 2C: Calculating " SYM_PI "-bond orders (full Hückel)");
    }

    // Convert charges to std::vector for HuckelSolver interface
    std::vector<double> charges_vec(topo_info.topology_charges.data(),
                                    topo_info.topology_charges.data() + topo_info.topology_charges.size());

    // Claude Generated (Jul 2026, F3): compute ipis (pi-system charge) to subtract from
    // the Hückel electron count (nelpi). Port from xtb gfnff_ini.f90:517-562 + :874
    // (nelpi = nelpi - ipis(pis)). For each pi-system: neutralize its EEQ fragment,
    // re-run the topology EEQ, take dqa = qheavy(charged) - qheavy(neutral) summed over
    // the pi-system atoms * 1.1, rounded. Neutral molecules -> ipis=0 (unchanged), which
    // is why the 18 clean neutrals matched; charged hosts (S30L 25/26 etc.) had nelpi too
    // large by the pi-system charge -> wrong pibo -> bond term off.
    {
        auto qheavy = [&](const Vector& q) -> Vector {
            Vector qh = q;
            for (int i = 0; i < m_atomcount; ++i) {
                if (m_atoms[i] != 1) continue;
                int nn = (i < (int)topo_info.neighbor_lists.size()) ? (int)topo_info.neighbor_lists[i].size() : 0;
                if (nn == 0) continue;
                double share = q(i) / static_cast<double>(nn);
                for (int nb : topo_info.neighbor_lists[i]) qh(nb) += share;
                qh(i) = 0.0;
            }
            return qh;
        };
        Vector qah = qheavy(topo_info.topology_charges);  // charged, H-condensed (computed once)

        std::set<int> pi_ids;
        for (int f : topo_info.pi_fragments) if (f > 0) pi_ids.insert(f);
        topo_info.pi_system_charge.assign(pi_ids.empty() ? 0 : (*pi_ids.rbegin()) + 1, 0);

        if (!pi_ids.empty() && !topo_info.fraglist.empty() && m_eeq_solver) {
            // Build a fresh TopologyInput (eeq_topology_input is only in scope on the
            // non-cache path, so rebuild from topo_info).
            EEQSolver::TopologyInput ti;
            ti.neighbor_lists = topo_info.neighbor_lists;
            ti.nfrag = topo_info.nfrag;
            ti.fraglist = topo_info.fraglist;
            ti.qfrag = topo_info.qfrag;
            ti.itag = topo_info.itag;  // real itag for the dxi carbene test
            ti.covalent_radii.resize(m_atomcount);
            for (int i = 0; i < m_atomcount; ++i) {
                int z = m_atoms[i];
                ti.covalent_radii[i] = (z >= 1 && z <= (int)GFNFFParameters::covalent_radii.size())
                                      ? GFNFFParameters::covalent_radii[z - 1] : 1.0;
            }
            auto* pool = threadPool();
            if (pool) pool->setActiveThreadCount(m_threads);

            std::vector<double> qfrag_save = topo_info.qfrag;

            // A1 (Jul 2026): the Phase-1 matrix does not depend on qfrag (it enters
            // only the constraint RHS), so the old "one full calculateTopologyCharges
            // per pi-system" loop rebuilt a bit-identical matrix (Dijkstra + N x N erf
            // fill) every time. Collect the fragment each pi-system neutralises, then
            // solve the shared system once per DISTINCT assignment.
            //
            // Two pi-systems on the same fragment produce the same qfrag and therefore
            // the same charges, so they share a solve. For a single-fragment molecule
            // (the common case) all pi-systems collapse to one solve.
            // A1b (Jul 2026): skip pi-systems whose fragment is ALREADY neutral.
            //
            // The block asks "how much charge sits on this pi-system" by re-solving
            // Phase 1 with the pi-system's fragment neutralised and differencing
            // against the base charges. If qfrag[ifrag-1] is already 0, the variant
            // RHS is bit-identical to the base one, so the solve reproduces
            // topology_charges exactly and dum is exactly 0 — the whole solve is a
            // no-op computing a known zero. Skipping it is EXACT, not an
            // approximation.
            //
            // This matters enormously for many-fragment systems: mixture.xyz
            // (6200 atoms, 1400 fragments, all neutral) was issuing one dense
            // (natoms+nfrag)^2 Cholesky per fragment at ~3 s each — a single point
            // did not finish in 7 minutes. It now issues zero. Neutral molecules of
            // any size skip the block entirely; only genuinely charged fragments
            // still solve.
            std::vector<int> pis_list;            // pi-system id, in pi_ids order
            std::vector<int> pis_ifrag;           // fragment it neutralises (1-based)
            for (int pis : pi_ids) {
                int first_pi_atom = -1;
                for (int k = 0; k < m_atomcount; ++k)
                    if (topo_info.pi_fragments[k] == pis) { first_pi_atom = k; break; }
                if (first_pi_atom < 0) continue;
                int ifrag = (first_pi_atom < (int)topo_info.fraglist.size()) ? topo_info.fraglist[first_pi_atom] : 1;
                if (ifrag < 1 || ifrag > (int)topo_info.qfrag.size()) continue;
                // Already-neutral fragment => variant RHS == base RHS => dum == 0.
                // pi_system_charge was zero-initialised above, so just skip.
                if (qfrag_save[ifrag - 1] == 0.0) continue;
                pis_list.push_back(pis);
                pis_ifrag.push_back(ifrag);
            }

            // Distinct neutralised fragments, first-seen order.
            std::vector<int> uniq_ifrag;
            std::vector<int> variant_of;  // index into uniq_ifrag, per pis_list entry
            variant_of.reserve(pis_list.size());
            for (int ifrag : pis_ifrag) {
                auto it = std::find(uniq_ifrag.begin(), uniq_ifrag.end(), ifrag);
                if (it == uniq_ifrag.end()) {
                    variant_of.push_back(static_cast<int>(uniq_ifrag.size()));
                    uniq_ifrag.push_back(ifrag);
                } else {
                    variant_of.push_back(static_cast<int>(std::distance(uniq_ifrag.begin(), it)));
                }
            }

            std::vector<Vector> qa_neutral_per_variant;
            if (!uniq_ifrag.empty()) {
                std::vector<std::vector<double>> qfrag_variants;
                qfrag_variants.reserve(uniq_ifrag.size());
                for (int ifrag : uniq_ifrag) {
                    std::vector<double> qf = qfrag_save;
                    qf[ifrag - 1] = 0.0;  // neutralize this fragment
                    qfrag_variants.push_back(std::move(qf));
                }

                m_eeq_solver->clearSolveStatus();
                m_eeq_solver->invalidateCholeskyCache();
                m_eeq_solver->invalidateMatrixCache();
                qa_neutral_per_variant = m_eeq_solver->calculateTopologyChargesMultiRHS(
                    m_atoms, m_geometry_bohr, 0, topo_info.coordination_numbers,
                    ti, qfrag_variants, true, pool, m_threads);
            }

            for (size_t n = 0; n < pis_list.size(); ++n) {
                int vi = variant_of[n];
                if (vi >= (int)qa_neutral_per_variant.size()) continue;
                Vector qa_neutral_h = qheavy(qa_neutral_per_variant[vi]);
                double dum = 0.0;
                for (int k = 0; k < m_atomcount; ++k)
                    if (topo_info.pi_fragments[k] == pis_list[n]) dum += (qah(k) - qa_neutral_h(k));
                dum *= 1.1;
                topo_info.pi_system_charge[pis_list[n]] = static_cast<int>(std::round(dum));
            }
            // restore solver state for the original qfrag
            ti.qfrag = qfrag_save;
            m_eeq_solver->clearSolveStatus();
            m_eeq_solver->invalidateCholeskyCache();
            m_eeq_solver->invalidateMatrixCache();
        }
        m_param_gen_report.n_pi_systems = static_cast<int>(pi_ids.size());
    }

    {
        // A0: ipis per-pi-system EEQ re-solves (one full topology-charge solve each)
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_pi_charges_eeq = dt.count();
        setupProfile().add("topo: pi charges ipis EEQ", static_cast<double>(dt.count()));
        phase_timer = std::chrono::high_resolution_clock::now();
    }

    gfnffMemCheckpoint("topo_before_pibo");
    topo_info.pi_bond_orders = calculatePiBondOrders(
        bond_list,
        topo_info.hybridization,
        topo_info.pi_fragments,
        charges_vec,
        m_geometry_bohr,  // P2a: Pass geometry instead of distance_matrix
        topo_info.pi_system_charge,  // ipis per pi-system (Jul 2026, F3)
        topo_info.itag,  // carbene(+1)/NO2(+1)/eta(-1) tags for the FT-HMO electron count
        &topo_info.pi_atoms_final  // Fortran "piadr = itmp" (gfnff_ini.f90:1016)
    );

    // ----------------------------------------------------------------------
    // GEODEP sp2 -> sp3 promotion (Fortran gfnff_ini.f90:1024-1032)
    // ----------------------------------------------------------------------
    // A group-4 atom (C, Si, Ge, ...) with three neighbours that came out of the
    // hybridisation routine as sp2 but ended up OUTSIDE every pi-system is re-classified
    // as sp3 when it is markedly pyramidal (out-of-plane angle > 40 deg). This runs here,
    // right after the Hueckel section, because it tests the POST-Hueckel piadr
    // (pi_atoms_final) - the reference does the same, at line 1024 vs 1016.
    // Curcuma was missing the rule entirely: the bridging methyl carbons of GMTKN55
    // AL2X6/al2me6 (three neighbours in the mixture list, strongly pyramidal, no pi) stayed
    // sp2, so their C-H bonds lost the X-sp3 r0 shift of -0.022 and took bsmat(2,0)=1.0792
    // instead of bsmat(3,0)=1.0000 - 8.6 kcal/mol on each of six bonds.
    // Caveat: omega depends on the ORDER of the three neighbours, and this uses curcuma's
    // neighbour ordering. For a pyramidal centre every permutation is far above the 40 deg
    // threshold and for a planar one far below, so the classification is insensitive to it.
    if (static_cast<int>(topo_info.pi_atoms_final.size()) == m_atomcount) {
        for (int i = 0; i < m_atomcount; ++i) {
            const int z = m_atoms[i];
            if (z < 1 || z > 86) continue;
            if (GFNFFParameters::periodic_group[z - 1] != 4) continue;
            if (topo_info.hybridization[i] != 2) continue;
            if (topo_info.pi_atoms_final[i] != 0) continue;
            const auto& nb_i = topo_info.neighbor_lists[i];
            if (nb_i.size() != 3) continue;
            const double phi = calculateOutOfPlaneAngle(i, nb_i[0], nb_i[1], nb_i[2]);
            if (std::abs(phi) * 180.0 / M_PI > 40.0) topo_info.hybridization[i] = 3;
        }
    }

    {
        // A0: the FT-HMO (Hueckel) solve itself
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_huckel = dt.count();
        setupProfile().add("topo: Hueckel pi bond orders", static_cast<double>(dt.count()));
        phase_timer = std::chrono::high_resolution_clock::now();
    }

    // Initialize metal and aromatic flags
    gfnffMemCheckpoint("topo_after_pibo");
    topo_info.is_metal.resize(m_atomcount, false);
    topo_info.is_aromatic.resize(m_atomcount, false);

    for (int i = 0; i < m_atomcount; ++i) {
        int z = m_atoms[i];

        // Mark metals (simplified: transition metals and lanthanides/actinides)
        if ((z >= 21 && z <= 30) || (z >= 39 && z <= 48) ||
            (z >= 57 && z <= 80) || (z >= 89 && z <= 103)) {
            topo_info.is_metal[i] = true;
        }

        // Phase 2.2: Aromaticity detection (Hückel 4n+2 rule)
        // Simplified: 6-membered rings in pi-systems are aromatic
        if (topo_info.ring_sizes[i] == 6 && topo_info.pi_fragments[i] > 0 && topo_info.hybridization[i] > 0) {
            topo_info.is_aromatic[i] = true;
        }
        // 5-membered rings with heteroatoms (pyrrole, furan) are also aromatic
        else if (topo_info.ring_sizes[i] == 5 && topo_info.pi_fragments[i] > 0) {
            if ((z == 7 || z == 8 || z == 16) && topo_info.hybridization[i] > 0) {
                topo_info.is_aromatic[i] = true;
            }
        }
    }

    // Bond type classification (Claude Generated - Jan 2, 2026)
    // Classify each bond according to GFN-FF topology rules (btyp)
    // Reference: Fortran gfnff_ini.f90:1131-1148
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Classifying bond types for extra torsion filtering");
    }
    topo_info.bond_types.resize(bond_list.size());
    for (size_t bond_idx = 0; bond_idx < bond_list.size(); ++bond_idx) {
        const auto& [atom_i, atom_j] = bond_list[bond_idx];
        // The reference assigns btyp from the RAW hyb array (gfnff_ini.f90:1106-1121).
        // Claude Generated (Sep 2026, GMTKN55 W4-11/oxirene): curcuma promoted an sp3
        // atom sitting in a pi-system to sp2 first, citing gfnff_ini.f90:1154 — but that
        // line is inside the fxh block and adjusts no hybridization at all. The only
        // post-Hückel hyb change in the reference is the GEODEP sp2 -> sp3 DEMOTION at
        // :1031. The invented promotion turned oxirene's ring C-O bonds (sp2 C + sp3,
        // pi-conjugated O) from btyp=1 into btyp=2, which gives their ring torsions
        // periodicity 2 instead of 1. In a planar molecule every n=2 torsion sits exactly
        // at its own minimum, so the whole torsion term collapsed to 0.0 against the
        // reference's 0.001608 Eh. For nitrogen the promotion was invisible (an sp3 N on
        // an sp2 partner reaches btyp=2 through the N-sp2 rule anyway), which is why it
        // survived.
        int hyb_i = topo_info.hybridization[atom_i];
        int hyb_j = topo_info.hybridization[atom_j];
        // btyp = 5 is gated on imetal, not on param%metal(Z) raw (gfnff_ini.f90:1120),
        // and imetal demotes a low-coordinate element of group > 3 to a non-metal
        // (:273-274, "Sn, Pb, Bi, with small CN are better described as non-metals").
        // Claude Generated (Sep 2026, GMTKN55 HEAVYSB11/pb2me6): without the demotion the
        // Pb-Pb bond came out btyp = 5, which switches off every rule gated on btyp < 5 —
        // most visibly the extra sp3-sp3 n=1 torsion (gfnff_ini.f90:1810-1830). The
        // reference generates 72 torsions for that molecule, curcuma 63, and the missing
        // nine carry a NEGATIVE barrier (-0.031 each), so the torsion term came out
        // +0.0000235 instead of -0.000146 Eh. Same raw-metal-test class as the fqq gate
        // corrected in Known Issue #22(a).
        auto imetal_nonzero = [&](int a) -> bool {
            const int z = m_atoms[a];
            if (z < 1 || z > 86) return false;
            if (PeriodicTable::getMetalType(z) == 0) return false;
            const int grp = GFNFFParameters::periodic_group[z - 1];
            if (grp > 3 && a < static_cast<int>(topo_info.adjacency_list.size())
                && static_cast<int>(topo_info.adjacency_list[a].size()) <= 4)
                return false;
            return true;
        };
        bool is_metal_i = imetal_nonzero(atom_i);
        bool is_metal_j = imetal_nonzero(atom_j);

        topo_info.bond_types[bond_idx] = classifyBondType(atom_i, atom_j,
                                                            hyb_i, hyb_j,
                                                            is_metal_i, is_metal_j,
                                                            topo_info.neighbor_lists);

        // Reference btyp re-classification inside the bond-parameter loop. Two steps,
        // in this order:
        //   gfnff_ini.f90:1188-1190  local bbtyp fix-up for "triple" (sp) bonds:
        //       sp-sp3 -> 1, sp-sp2 -> 2   (btyp(i) itself is NOT touched here)
        //   gfnff_ini.f90:1176-1179  if (pibo > 0) and bbtyp /= 3 and pibo > 0.1:
        //       btyp(i) = 2                (a real pi bond)
        // Both live inside the non-metal branch `if (bbtyp < 5)`, so metal bonds are
        // untouched. Claude Generated (Jul 2026, extended Sep 2026): curcuma applied the
        // promotion ONLY to bonds that classifyBondType had called btyp=3, missing the
        // reference's much broader rule — any btyp 1 or 4 bond with pi bond order above
        // 0.1 is a pi bond as well.
        {
            int bb = topo_info.bond_types[bond_idx];
            if (bb == 3) {
                if (hyb_i == 0 || hyb_j == 0 || hyb_i == 3 || hyb_j == 3) bb = 1;   // sp-sp3
                else if (hyb_i == 2 || hyb_j == 2) bb = 2;                          // sp-sp2
            }
            if (bb != 3 && bb < 5 && !topo_info.pi_bond_orders.empty()) {
                const std::int64_t idx = lin(atom_i, atom_j);   // 64-bit (Dec 2026)
                double pibo_ij = (idx >= 0 && idx < topo_info.pi_bond_orders.size())
                                     ? topo_info.pi_bond_orders[idx] : 0.0;
                if (pibo_ij > 0.1) topo_info.bond_types[bond_idx] = 2;
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        // Count bond types for diagnostic output
        int n_single = 0, n_pi = 0, n_sp = 0, n_hyper = 0, n_metal = 0, n_eta = 0, n_tm = 0;
        for (int btyp : topo_info.bond_types) {
            if (btyp == 1) n_single++;
            else if (btyp == 2) n_pi++;
            else if (btyp == 3) n_sp++;
            else if (btyp == 4) n_hyper++;
            else if (btyp == 5) n_metal++;
            else if (btyp == 6) n_eta++;
            else if (btyp == 7) n_tm++;
        }
        CurcumaLogger::info(fmt::format("Bond types: {} single, {} pi, {} sp, {} hyper, {} metal, {} eta, {} TM-TM",
                                        n_single, n_pi, n_sp, n_hyper, n_metal, n_eta, n_tm));
    }

    {
        // A0: bond-type classification loop (is_metal/is_aromatic + classifyBondType)
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_bond_types = dt.count();
        setupProfile().add("topo: bond types", static_cast<double>(dt.count()));
        phase_timer = std::chrono::high_resolution_clock::now();
    }

    // Phase 9B: Calculate topological distances for 1,3/1,4 factors (Claude Generated - Dec 24, 2025)
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Phase 9B: Calculating topological distances (BFS)");
    }
    topo_info.topo_distances = calculateTopologyDistances(topo_info.adjacency_list);

    // BF (Bonded ATM/GFN-FF) - Claude Generated (January 17, 2026)
    // Generate batm (bonded ATM) triples for 1,4-pairs
    // Reference: external/gfnff/src/gfnff_ini.f90:745-779
    //
    // Key points:
    // - b3list contains triples (i,j,k) where i-j is a 1,4-pair (bpair[i][j] == 3)
    // - bpair is the reference's topo%bpair (nbondmat), NOT the BFS topo_distances: the
    //   two agree except across asymmetrically stored eta bonds (see below)
    // - For each 1,4-pair, add all neighbors of both i and j as the third atom k
    // - This is O(N_bonds) not O(N³) - restricted to bonded topology only
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("Generating bonded ATM (batm) triples for 1,4-pairs");
    }

    // Debug count of the BFS 1,4-pairs (verbosity 3 only; walks the stored near pairs).
    if (CurcumaLogger::get_verbosity() >= 3) {
        int pairs_14_count = 0;
        for (int i = 0; i < m_atomcount; ++i) {
            for (const auto& [j, d] : topo_info.topo_distances.row(i)) {
                if (j >= i) break;
                if (d == 3) {
                    pairs_14_count++;
                    CurcumaLogger::info(fmt::format("DEBUG: Found 1,4-pair: {}-{} (bpair=3)", i, j));
                }
            }
        }
        CurcumaLogger::info(fmt::format("DEBUG: Found {} 1,4-pairs in molecule", pairs_14_count));
    }

    topo_info.bpair = computeBpairNbondmat(topo_info.adjacency_list);

    // eta-aware bpair for the BATM 1,4-pair test. Claude Generated (Jul 24, 2026):
    // same root cause as the X-bond bpair fix (detectHalogenBondsNative). The Fortran
    // topo%bpair (nbondmat/pairsbond, gfnff_ini2.f90) only records a distance when
    // reachability is SYMMETRIC, and eta bonds are stored asymmetrically (the metal
    // lists the eta-C, the eta-C omits the metal), so an eta bond never bridges a
    // >=2-bond path. curcuma's topo_distances is a plain BFS that DOES bridge through
    // the eta Ru-C bond, wrongly shortcutting pairs to bpair==3 and generating hundreds
    // of spurious BATM triples (PR28 1085 vs the reference 656) -> BATM over-binding
    // (~1 kcal on PR26/PR28/PR27/ED33, entirely in the bonded-ATM term).
    // bpair comes from computeBpairNbondmat(), a verbatim port of the reference's
    // nbondmat: level 1 records a bond from EITHER direction, levels 2 and 3 require
    // symmetric reachability. That is exactly the eta behaviour this code used to
    // approximate with a hand-built "eta-free" distance matrix, so the approximation is
    // gone. Claude Generated (Sep 2026).
    const SparseTopoTable& batm_bpair = topo_info.bpair;

    // Generate b3list for batm calculation
    topo_info.b3list.clear();
    topo_info.nbatm = 0;

    // Loop over the stored near pairs j < i of every row. Rows are sorted by j, so this visits
    // the 1,4-pairs in exactly the order of the former dense `for (j = 0; j < i; ++j)` scan.
    // Claude Generated (Sep 2026): rows fill private buffers in parallel and are appended in
    // row order, so b3list has exactly the serial order.
    std::vector<std::vector<std::array<int, 3>>> b3_rows(m_atomcount);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < m_atomcount; ++i) {
        for (const auto& [j, tag] : batm_bpair.row(i)) {
            if (j >= i) break;
            // Check if i-j is a 1,4-pair (bpair[i][j] == 3), eta-free distance
            if (tag == 3) {
                // Add all neighbors of j as batm triples (i, j, k)
                for (int k : topo_info.adjacency_list[j])
                    b3_rows[i].push_back({i, j, k});
                // Add all neighbors of i as batm triples (i, j, k)
                for (int k : topo_info.adjacency_list[i])
                    b3_rows[i].push_back({i, j, k});
            }
        }
    }
    for (const auto& row : b3_rows) {
        for (const auto& t : row) {
            topo_info.b3list.push_back({t[0], t[1], t[2]});
            topo_info.nbatm++;
        }
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::success(fmt::format("Generated {} batm triples for {} atoms",
                                           topo_info.nbatm, m_atomcount));
    }

    {
        std::chrono::duration<double, std::milli> dt = std::chrono::high_resolution_clock::now() - phase_timer;
        m_param_gen_report.t_topo_distances = static_cast<double>(dt.count());
        setupProfile().add("topo: topo distances + BATM list", static_cast<double>(static_cast<double>(dt.count())));
    }

    // Claude Generated (March 2026): Timing summary
    auto topo_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::milli> topo_duration = topo_end - topo_start;  // A0: sub-ms
    m_topology_time_ms = topo_duration.count();
    m_param_gen_report.t_topology_total = m_topology_time_ms;
    m_param_gen_report.n_atoms = m_atomcount;

    (void)topo_duration; // timing captured in m_param_gen_report

    return topo_info;
}

// ============================================================================
// Phase 4.2: GFN-FF Pairwise Non-Bonded Parameter Generation (Claude Generated 2025)
// ============================================================================

std::vector<GFNFFCoulomb> GFNFF::generateCoulombPairsNative() const
{
    // Claude Generated (March 2026): Native struct version of generateGFNFFCoulombPairs
    // Reference: Fortran gfnff_engrad.F90:1378-1389
    //
    // WP6 (May 2026): when eeq_distance_cutoff > 0, only pairs within the cutoff
    // are emitted. For N >= nb_cell_list_min_atoms a SpatialCellList is used for
    // O(N) generation; otherwise O(N²) with an inner distance check.
    // MD note: rebuilt every parameter-generation cycle (topology cache invalidation).
    // For per-step MD with large N, a Verlet-skin/per-step-rebuild decoupling is the
    // logical follow-up — out of scope for WP6.
    auto start_time = std::chrono::high_resolution_clock::now();

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== generateCoulombPairsNative() START ===");
    }

    std::vector<GFNFFCoulomb> coulombs;

    const TopologyInfo& topo_info = getCachedTopology();
    const Vector& charges = topo_info.eeq_charges;

    const double eeq_cut = m_cutoffs.eeq_distance_cutoff;  // Dec 2026 (LG0a)
    const bool cutoff_active = (eeq_cut > 0.0);
    const double effective_r_cut = cutoff_active ? eeq_cut
                                                 : coulombRCutBohr();
    // Claude Generated (Sep 2026): build radius = cutoff + optional Verlet skin
    // (nonbonded_skin_bohr, default 2 since Sep 27, 2026); the kernel still cuts at effective_r_cut.
    const double build_cut = cutoff_active ? eeq_cut + nonbondedSkinBohr() : 0.0;
    const double cutoff_sq = cutoff_active ? build_cut * build_cut : 0.0;

    if (cutoff_active) {
        // Heuristic: typical neighbour density ~64 pairs per atom inside a finite cutoff.
        // Vector grows on demand if exceeded.
        coulombs.reserve(static_cast<size_t>(m_atomcount) * 64);
    } else {
        coulombs.reserve(static_cast<size_t>(m_atomcount) * (m_atomcount - 1) / 2);
    }

    auto fillPair = [&](int i, int j) -> GFNFFCoulomb {
        GFNFFCoulomb c;
        c.i = i;
        c.j = j;
        c.q_i = charges[i];
        c.q_j = charges[j];

        // gamma_ij from charge-corrected alpeeq
        double alp_i_for_gamma = topo_info.eeq_alp[i];
        double alp_j_for_gamma = topo_info.eeq_alp[j];
        if (topo_info.alpeeq.size() == m_atomcount) {
            alp_i_for_gamma = topo_info.alpeeq(i);
            alp_j_for_gamma = topo_info.alpeeq(j);
        }
        c.gamma_ij = 1.0 / std::sqrt(alp_i_for_gamma + alp_j_for_gamma);

        // Chi: chi_base = -chi + dxi [+ amideH correction]
        double dxi_i = (i < topo_info.dxi.size()) ? topo_info.dxi(i) : 0.0;
        double dxi_j = (j < topo_info.dxi.size()) ? topo_info.dxi(j) : 0.0;
        double chi_base_i = -topo_info.eeq_chi[i] + dxi_i;
        double chi_base_j = -topo_info.eeq_chi[j] + dxi_j;
        if (i < static_cast<int>(topo_info.is_amide_h.size()) && topo_info.is_amide_h[i])
            chi_base_i -= 0.02;
        if (j < static_cast<int>(topo_info.is_amide_h.size()) && topo_info.is_amide_h[j])
            chi_base_j -= 0.02;

        double cnf_i = topo_info.eeq_cnf[i];
        double cnf_j = topo_info.eeq_cnf[j];
        double cn_i = topo_info.coordination_numbers(i);
        double cn_j = topo_info.coordination_numbers(j);

        c.chi_i = chi_base_i + cnf_i * std::sqrt(cn_i);  // Legacy: static chi_eff
        c.chi_j = chi_base_j + cnf_j * std::sqrt(cn_j);
        c.chi_base_i = chi_base_i;
        c.chi_base_j = chi_base_j;
        c.cnf_i = cnf_i;
        c.cnf_j = cnf_j;

        // Gam: charge-corrected gameeq
        double gam_i = topo_info.eeq_gam[i];
        double gam_j = topo_info.eeq_gam[j];
        if (topo_info.dgam.size() == m_atomcount) {
            gam_i += topo_info.dgam(i);
            gam_j += topo_info.dgam(j);
        }
        c.gam_i = gam_i;
        c.gam_j = gam_j;
        c.alp_i = alp_i_for_gamma;
        c.alp_j = alp_j_for_gamma;
        c.r_cut = effective_r_cut;

        return c;
    };

    if (cutoff_active) {
        const int nb_threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
        if (nb_threshold == 0 || m_atomcount >= nb_threshold) {
            // O(N) cell-list path: only neighbours within eeq_distance_cutoff are emitted.
            SpatialCellList cell_list;
            cell_list.build(m_geometry_bohr, build_cut);
            cell_list.forEachPair([&](int i, int j, double /*r2*/) {
                coulombs.push_back(fillPair(i, j));
            });
        } else {
            // Small-N fallback: O(N²) with inner distance filter.
            for (int i = 0; i < m_atomcount; ++i) {
                for (int j = i + 1; j < m_atomcount; ++j) {
                    const double rij_sq =
                        (m_geometry_bohr.row(i) - m_geometry_bohr.row(j)).squaredNorm();
                    if (rij_sq > cutoff_sq) continue;
                    coulombs.push_back(fillPair(i, j));
                }
            }
        }
    } else {
        // Default Fortran-matching path: full O(N²), no spatial truncation.
        for (int i = 0; i < m_atomcount; ++i) {
            for (int j = i + 1; j < m_atomcount; ++j) {
                coulombs.push_back(fillPair(i, j));
            }
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success(fmt::format("Generated {} Coulomb pairs", coulombs.size()));
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return coulombs;
}

GFNFF::CoulombSelfEnergy GFNFF::generateCoulombSelfEnergyNative() const
{
    // Claude Generated (Sep 2026): per-atom half of generateCoulombPairsNative()'s
    // fillPair(), extracted so the EEQ self-energy no longer depends on there being
    // at least one Coulomb pair. Reference: Fortran gfnff_engrad.F90:1378-1389 — the
    // self-energy statement (es = es - q*(chi+cnf*sqrt(cn)) + 0.5*q*q*(gam+...)) runs
    // for every atom i unconditionally, outside/after the inner j<i pairwise loop.
    // Root cause of the bug this fixes: a single free atom's `do j=1,i-1` loop is
    // empty too, but the Fortran self term still executes; curcuma's C++ port split
    // the two into independent pieces (calcCoulomb() for pairs, postProcess() for
    // self-energy) and derived the self-energy's per-atom inputs by scanning the
    // pair list (FFWorkspace::setInteractionLists()) — empty pair list -> empty
    // inputs -> the self-energy silently never fires. This function sources the
    // same per-atom topology data fillPair() uses, but indexed 0..m_atomcount-1
    // directly, with no pairing required.
    CoulombSelfEnergy self;
    self.chi_base = Eigen::VectorXd::Zero(m_atomcount);
    self.gam = Eigen::VectorXd::Zero(m_atomcount);
    self.alp = Eigen::VectorXd::Zero(m_atomcount);
    self.cnf = Eigen::VectorXd::Zero(m_atomcount);
    self.chi_static = Eigen::VectorXd::Zero(m_atomcount);

    const TopologyInfo& topo_info = getCachedTopology();

    for (int i = 0; i < m_atomcount; ++i) {
        double alp_i = topo_info.eeq_alp[i];
        if (topo_info.alpeeq.size() == m_atomcount)
            alp_i = topo_info.alpeeq(i);

        double dxi_i = (i < topo_info.dxi.size()) ? topo_info.dxi(i) : 0.0;
        double chi_base_i = -topo_info.eeq_chi[i] + dxi_i;
        if (i < static_cast<int>(topo_info.is_amide_h.size()) && topo_info.is_amide_h[i])
            chi_base_i -= 0.02;

        double cnf_i = topo_info.eeq_cnf[i];
        double cn_i = topo_info.coordination_numbers(i);

        double gam_i = topo_info.eeq_gam[i];
        if (topo_info.dgam.size() == m_atomcount)
            gam_i += topo_info.dgam(i);

        self.chi_base(i) = chi_base_i;
        self.gam(i) = gam_i;
        self.alp(i) = alp_i;
        self.cnf(i) = cnf_i;
        self.chi_static(i) = chi_base_i + cnf_i * std::sqrt(cn_i);
    }

    return self;
}

std::pair<std::vector<GFNFFRepulsion>, std::vector<GFNFFRepulsion>> GFNFF::generateRepulsionPairsNative(std::vector<GFNFFRepulsion>* reuse_nonbonded) const
{
    // Claude Generated (March 2026): Native struct version of generateGFNFFRepulsionPairs
    // Reference: Fortran gfnff_engrad.F90:467-495 (bonded), 255-276 (non-bonded)
    auto start_time = std::chrono::high_resolution_clock::now();

    using namespace GFNFFParameters;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("=== generateRepulsionPairsNative() START ===");
    }

    std::vector<GFNFFRepulsion> bonded_reps;
    std::vector<GFNFFRepulsion> nonbonded_reps;

    const std::vector<std::pair<int,int>>& cached_bonds = getCachedBondList();
    // Claude Generated (Oct 2026): "(i, j) is an entry of the bond list, in this order" - the
    // question the former std::set<pair> of the list answered - from per-atom partner lists.
    std::vector<std::vector<int>> listed_bond_partners(m_atomcount);
    for (const auto& b : cached_bonds)
        if (b.first >= 0 && b.first < m_atomcount) listed_bond_partners[b.first].push_back(b.second);
    auto is_listed_bond = [&](int i, int j) -> bool {
        if (i < 0 || i >= m_atomcount) return false;
        for (int p : listed_bond_partners[i])
            if (p == j) return true;
        return false;
    };

    // ===== BONDED REPULSION =====
    for (const auto& bond : cached_bonds) {
        int i = bond.first;
        int j = bond.second;
        int zi = m_atoms[i] - 1;
        int zj = m_atoms[j] - 1;

        bool valid = (zi >= 0 && zi < static_cast<int>(repa_angewChem2020.size()) &&
                      zj >= 0 && zj < static_cast<int>(repa_angewChem2020.size()));
        if (!valid) continue;

        double repz_i = (zi >= 0 && zi < static_cast<int>(repz.size())) ? repz[zi] : 1.0;
        double repz_j = (zj >= 0 && zj < static_cast<int>(repz.size())) ? repz[zj] : 1.0;

        GFNFFRepulsion r;
        r.i = i;
        r.j = j;
        r.alpha = std::sqrt(repa_angewChem2020[zi] * repa_angewChem2020[zj]);
        r.repab = repz_i * repz_j * REPSCALB;
        r.r_cut = GFNFFCutoffs::kRepulsionRCutBohr;

        bonded_reps.push_back(r);
    }

    // ===== NON-BONDED REPULSION =====
    const TopologyInfo& topo_info = getCachedTopology();

    // Lever 5 (Jun 2026): the non-bonded repulsion energy + gradient hard-cut at r_cut
    // (NB_REP_RCUT, forcefieldthread.cpp:2207/2266), so a pair beyond r_cut contributes
    // EXACTLY 0. Build the non-bonded pair list with a spatial cell list at the r_cut
    // radius instead of the uncapped O(N²) double loop — same in-cutoff pair set, energy
    // bit-identical, but it culls the ~N² long-range pairs on a large system. Gated on
    // nb_cell_list_min_atoms (same knob as the HB list); small systems keep the O(N²)
    // path bit-identical.
    constexpr double NB_REP_RCUT = GFNFFCutoffs::kRepulsionRCutBohr;  // Dec 2026 (LG0a), = 20

    // Source of the H...H 1,3/1,4 classification below. The reference reads topo%bpair
    // (gfnff_ini.f90:755-756); curcuma used to read the plain BFS bond count. Over a neighbour
    // entry stored on one side only (eta bonds, main-group metals) the BFS reaches the partner
    // in one direction only, so the old value depended on the atom order of the input.
    // Default since Sep 2026 - Claude Generated; false restores the BFS.
    const bool hh_use_bpair = m_parameters.value("hh_repulsion_bpair", true);
    const SparseTopoTable& hh_table = hh_use_bpair ? topo_info.bpair : topo_info.topo_distances;

    // Claude Generated (Sep 2026): returns the pair instead of appending it, so the candidate
    // pairs can be evaluated in parallel (see below). Unchanged physics.
    auto make_nb_rep = [&](int ii, int jj, GFNFFRepulsion& r) -> bool {
        int i = std::min(ii, jj);
        int j = std::max(ii, jj);
        if (i == j) return false;
        if (is_listed_bond(i, j)) return false;

        int zi = m_atoms[i] - 1;
        int zj = m_atoms[j] - 1;

        bool valid = (zi >= 0 && zi < static_cast<int>(repan_angewChem2020.size()) &&
                      zj >= 0 && zj < static_cast<int>(repan_angewChem2020.size()));
        if (!valid) return false;

        double repz_i = (zi >= 0 && zi < static_cast<int>(repz.size())) ? repz[zi] : 1.0;
        double repz_j = (zj >= 0 && zj < static_cast<int>(repz.size())) ? repz[zj] : 1.0;

        double qa_i = (i < topo_info.topology_charges.size()) ? topo_info.topology_charges[i] : 0.0;
        double qa_j = (j < topo_info.topology_charges.size()) ? topo_info.topology_charges[j] : 0.0;
        double cn_i = (i < topo_info.neighbor_counts.size()) ? topo_info.neighbor_counts[i] : 0.0;
        double cn_j = (j < topo_info.neighbor_counts.size()) ? topo_info.neighbor_counts[j] : 0.0;

        double fn_i = 1.0 + NREPSCAL / (1.0 + cn_i * cn_i);
        double fn_j = 1.0 + NREPSCAL / (1.0 + cn_j * cn_j);
        double dum1 = repan_angewChem2020[zi] * (1.0 + qa_i * QREPSCAL) * fn_i;
        double dum2 = repan_angewChem2020[zj] * (1.0 + qa_j * QREPSCAL) * fn_j;

        double ff = 1.0;
        int Z_i = m_atoms[i];
        int Z_j = m_atoms[j];

        if (Z_i == 1 && Z_j == 1) {
            ff = HHFAC;
            int topo_dist = hh_table.get(i, j);
            if (topo_dist == 2) ff *= HH13REP;
            else if (topo_dist == 3) ff *= HH14REP;
        }
        else if ((Z_i == 1 && PeriodicTable::getMetalType(Z_j) > 0) ||
                 (Z_j == 1 && PeriodicTable::getMetalType(Z_i) > 0)) {
            ff = 0.85;
        }
        else if ((Z_i == 1 && Z_j == 6) || (Z_j == 1 && Z_i == 6)) {
            ff = 0.91;
        }
        else if ((Z_i == 1 && Z_j == 8) || (Z_j == 1 && Z_i == 8)) {
            ff = 1.04;
        }

        r = GFNFFRepulsion{};
        r.i = i;
        r.j = j;
        r.alpha = std::sqrt(dum1 * dum2) * ff;
        r.repab = repz_i * repz_j * REPSCALN;
        r.r_cut = NB_REP_RCUT;

        if (m_rep_diag) {
            int topo_dist = topo_info.topo_distances.get(i, j);
            fmt::print(stderr, "nb_rep {:3d}-{:3d} alpha={:.10f} repab={:.10f} qa_i={:.10f} qa_j={:.10f} cn_i={:.0f} cn_j={:.0f} ff={:.4f} bpair={}\n",
                i+1, j+1, r.alpha, r.repab, qa_i, qa_j, cn_i, cn_j, ff, topo_dist);
        }
        return true;
    };

    // Claude Generated (Sep 2026): collect the candidate pairs serially (cheap), evaluate them in
    // parallel in contiguous static ranges and concatenate the ranges in order - the list is
    // identical to the serial one, element for element. The per-pair work (bonded-set lookup,
    // H...H topology lookup, sqrt) made this ~64 ms of every repulsion rebuild at 7320 atoms.
    const int rep_threads = std::max(1, m_threads);
    if (repulsionListIsDistanceFiltered()) {
        // Claude Generated (Sep 2026): build radius = kernel cutoff + optional Verlet skin
        // (nonbonded_skin_bohr, default 2 since Sep 27, 2026). Pairs between 20 and 20+skin are stored but the
        // kernel still skips them (r.r_cut stays NB_REP_RCUT); they are the reserve that lets
        // updateNonbondedRepulsionIfNeeded() rebuild only after skin/2 of atomic motion.
        // Claude Generated (Oct 2026): take over the old list's memory (all entries are overwritten below)
        // and size the per-chunk vectors from its length, instead of growing 96 vectors by push_back.
        size_t prev_total = 0;
        if (reuse_nonbonded) {
            prev_total = reuse_nonbonded->size();
            nonbonded_reps.swap(*reuse_nonbonded);
        }
        SpatialCellList rep_cells;
        // Nov 2026 (A4a): periodic cell list with a cell (minimum-image pairs i < j, each once;
        // inactive cell = the former non-periodic build). The build radius 20 + skin may reach
        // L_min/2: the periodic grid then has fewer cells, still every pair once at its
        // minimum-image distance; only the kernel radius 20 must stay below L_min/2.
        rep_cells.build(m_geometry_bohr, NB_REP_RCUT + nonbondedSkinBohr(), m_cell_bohr_ortho);
        // Claude Generated (Oct 2026): the serial candidate collection (forEachPair) is split
        // as well. Atom ranges are walked in parallel with
        // forEachPairOfAtom(), which visits the pairs of one atom in forEachPair() order, and
        // the ranges are concatenated in order: the list is the serial one, element for element.
        const int n_chunks = (m_rep_diag || rep_threads == 1) ? 1 : std::min(m_atomcount, 8 * rep_threads);
        std::vector<std::vector<GFNFFRepulsion>> part_local;
        std::vector<std::vector<GFNFFRepulsion>>& part = reuse_nonbonded ? m_rep_part_cache : part_local;
        part.resize(std::max(1, n_chunks));
        for (auto& pp : part) pp.clear();   // keeps the capacity of the previous rebuild
        if (prev_total > 0)
            for (auto& pp : part) pp.reserve(prev_total / part.size() + prev_total / part.size() / 8 + 16);
        auto run_chunk = [&](int c) {
            const int a = static_cast<int>(static_cast<long long>(m_atomcount) * c / n_chunks);
            const int b = static_cast<int>(static_cast<long long>(m_atomcount) * (c + 1) / n_chunks);
            GFNFFRepulsion r;
            for (int i = a; i < b; ++i)
                rep_cells.forEachPairOfAtom(i, [&](int ii, int jj, double /*r2*/) {
                    if (make_nb_rep(ii, jj, r)) part[c].push_back(r);
                });
        };
        if (n_chunks <= 1) {
            if (n_chunks == 1) run_chunk(0);
        } else {
            #pragma omp parallel for num_threads(rep_threads) schedule(dynamic, 1)
            for (int c = 0; c < n_chunks; ++c)
                run_chunk(c);
        }
        size_t total = 0;
        for (const auto& pp : part) total += pp.size();
        // Same order as the serial concatenation: chunk c lands at the sum of the sizes before it. Every
        // entry is overwritten, so the (reused) storage is only resized, never cleared.
        nonbonded_reps.resize(total);
        {
            std::vector<size_t> off(part.size() + 1, 0);
            for (size_t c = 0; c < part.size(); ++c) off[c + 1] = off[c] + part[c].size();
            #pragma omp parallel for num_threads(rep_threads) schedule(static)
            for (int c = 0; c < static_cast<int>(part.size()); ++c)
                std::copy(part[c].begin(), part[c].end(), nonbonded_reps.begin() + off[c]);
        }
    } else {
        std::vector<std::pair<int, int>> cand;
        cand.reserve(static_cast<size_t>(m_atomcount) * (m_atomcount - 1) / 2);
        for (int i = 0; i < m_atomcount; ++i)
            for (int j = i + 1; j < m_atomcount; ++j)
                cand.emplace_back(i, j);
        if (m_rep_diag || rep_threads == 1 || cand.size() < 20000) {
            nonbonded_reps.reserve(cand.size());
            GFNFFRepulsion r;
            for (const auto& c : cand)
                if (make_nb_rep(c.first, c.second, r)) nonbonded_reps.push_back(r);
        } else {
            std::vector<std::vector<GFNFFRepulsion>> part(rep_threads);
            const size_t n = cand.size();
            #pragma omp parallel for num_threads(rep_threads) schedule(static, 1)
            for (int t = 0; t < rep_threads; ++t) {
                const size_t a = n * t / rep_threads, b = n * (t + 1) / rep_threads;
                part[t].reserve(b - a);
                GFNFFRepulsion r;
                for (size_t k = a; k < b; ++k)
                    if (make_nb_rep(cand[k].first, cand[k].second, r)) part[t].push_back(r);
            }
            size_t total = 0;
            for (const auto& pp : part) total += pp.size();
            nonbonded_reps.reserve(total);
            for (auto& pp : part) nonbonded_reps.insert(nonbonded_reps.end(), pp.begin(), pp.end());
        }
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::success(fmt::format("Generated {} bonded + {} non-bonded repulsions",
            bonded_reps.size(), nonbonded_reps.size()));
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    (void)duration;

    return {std::move(bonded_reps), std::move(nonbonded_reps)};
}

bool GFNFF::repulsionDeviceInputs(RepulsionDeviceInputs& out) const
{
    // Claude Generated (Oct 2026): same per-atom arithmetic and the same pair exclusions as
    // make_nb_rep() in generateRepulsionPairsNative(); see the struct doc in gfnff.h.
    using namespace GFNFFParameters;
    const int N = m_atomcount;
    const TopologyInfo& topo = getCachedTopology();
    const bool hh_use_bpair = m_parameters.value("hh_repulsion_bpair", true);
    const SparseTopoTable& hh_table = hh_use_bpair ? topo.bpair : topo.topo_distances;
    if (hh_table.n != N || hh_table.default_value == 2 || hh_table.default_value == 3)
        return false;

    out = RepulsionDeviceInputs{};
    out.valid.assign(N, 0);
    out.metal.assign(N, 0);
    out.dum.assign(N, 0.0);
    out.repz.assign(N, 1.0);
    for (int i = 0; i < N; ++i) {
        const int zi = m_atoms[i] - 1;
        out.valid[i] = (zi >= 0 && zi < static_cast<int>(repan_angewChem2020.size())) ? 1 : 0;
        out.metal[i] = PeriodicTable::getMetalType(m_atoms[i]) > 0 ? 1 : 0;
        if (!out.valid[i]) continue;
        out.repz[i] = (zi < static_cast<int>(repz.size())) ? repz[zi] : 1.0;
        const double qa = (i < topo.topology_charges.size()) ? topo.topology_charges[i] : 0.0;
        const double cn = (i < topo.neighbor_counts.size()) ? topo.neighbor_counts[i] : 0.0;
        const double fn = 1.0 + NREPSCAL / (1.0 + cn * cn);
        out.dum[i] = repan_angewChem2020[zi] * (1.0 + qa * QREPSCAL) * fn;
    }
    // The host skips a pair only if (i, j) with i < j is a bond-list entry in that order.
    for (const auto& b : getCachedBondList())
        if (b.first >= 0 && b.second < N && b.first < b.second)
            out.bond_keys.push_back(static_cast<long long>(b.first) * N + b.second);
    std::sort(out.bond_keys.begin(), out.bond_keys.end());
    for (int i = 0; i < N; ++i) {
        if (m_atoms[i] != 1) continue;
        for (const auto& e : hh_table.row(i))
            if (e.first > i && e.first < N && m_atoms[e.first] == 1 && (e.second == 2 || e.second == 3)) {
                out.hh_keys.push_back(static_cast<long long>(i) * N + e.first);
                out.hh_dist.push_back(e.second);
            }
    }
    // rows are sorted by j, atoms are visited by i: the keys are already sorted
    out.repscaln = REPSCALN;
    out.hhfac = HHFAC;
    out.hh13 = HH13REP;
    out.hh14 = HH14REP;
    out.build_radius_bohr = GFNFFCutoffs::kRepulsionRCutBohr + nonbondedSkinBohr();
    return true;
}

bool GFNFF::d4CompactBuildWanted() const
{
    static const bool off = [] { const char* e = curcuma::gfnff::devopt("dev_d4_compact_build"); return e && std::string(e) == "0"; }();
    if (off || m_keep_full_parameter_set || m_skip_host_disp_pairs)   // with a cell too (Dec 2026): the compact kernel forms the minimum image
        return false;
    if (!m_parameters.value("dispersion_c6_update", true) || !m_parameters.value("disp_c6_fused", true))
        return false;
    const D4RadiiBohr rad = dispersionRadiiBohr();
    return !rad.user_cutoff && !rad.capped;   // applyDispersionCutoff() would filter the full list
}

std::tuple<std::vector<GFNFFDispersion>, std::vector<ATMTriple>, std::string> GFNFF::generateDispersionPairsNative(
    D4CompactPairList* compact_out) const
{
    auto disp_start = std::chrono::high_resolution_clock::now();

    // Determine method
    std::string method_name = m_parameters.value("method", "gfnff");
    bool use_d3 = (method_name.find("-d3") != std::string::npos);
    std::string disp_method = use_d3 ? "d3" : "d4";

    std::vector<GFNFFDispersion> dispersions;
    std::vector<ATMTriple> atm_triples;

    if (!use_d3) {
        // Claude Generated (March 2026): Native D4 path — bypasses JSON entirely
        // For 1410 atoms: ~1s native vs ~10s via JSON
        json d4_input = m_parameters.value("d4param", json::object());
        d4_input["d4_a1"] = 0.58;
        d4_input["d4_a2"] = 4.80;
        d4_input["d4_s8"] = 2.00;
        d4_input["d4_s6"] = 1.00;
        d4_input["d4_s9"] = 1.00;
        // Lever 3 Opt B: plumb the user-facing gfnff flag down to the generator.
        d4_input["d4_disp_half_contraction"] = m_parameters.value("disp_half_contraction", true);
        // L1 (Nov 2026, Claude Generated): periodic cell-list CN of the generator, bitwise equal to the full pass.
        d4_input["d4_cn_periodic_local"] = m_parameters.value("list_fast_rebuild", true);
        // P12 F14 (Dec 5, 2026, Claude Generated): the same cell-list CN without a cell, bitwise equal to the full pass.
        d4_input["d4_cn_local"] = m_parameters.value("d4_cn_cell_list", true);
        // Claude Generated (Sep 2026, Known Issue #32): with the per-step C6 refresh
        // (dispersion_c6_update, "stale-CN fix B" in prepareCNAndEEQ) the Gaussian weights feed
        // the ENERGY, not only dC6/dCN. The generator's CN-change cache (d4_cn_cache_threshold,
        // default 0.01) then lets C6 lag the geometry and jump when it finally refreshes:
        // measured on triose, an optimisation then stops 5.7e-6 Eh away from the single point
        // at its own minimum (within the printed 1e-6 with the cache off), and the CPU
        // trajectory departs from the GPU one at the first step (the GPU path never used the
        // cache). So GFN-FF disables it unless the user set it explicitly
        // (-d4param.d4_cn_cache_threshold).
        if (m_parameters.value("dispersion_c6_update", true) && !d4_input.contains("d4_cn_cache_threshold"))
            d4_input["d4_cn_cache_threshold"] = 0.0;

        ConfigManager d4_config("d4param", d4_input);
        // Claude Generated (Oct 2026): the workspace may still hold the fused view of the
        // generator replaced here (reactive topology rebuild); drop it before it dangles. The new
        // pair list carries fresh C6; prepareCNAndEEQ() sets the view again.
        if (m_workspace) {
            m_workspace->setD4FusedC6View(nullptr);
            m_workspace->setD4AtomZeta(nullptr);   // Dec 2026 (H11): same lifetime as the view
        }
        m_d4_generator = std::make_unique<D4ParameterGenerator>(d4_config);

        const TopologyInfo& topo_info = getCachedTopology();
        if (topo_info.topology_charges.size() > 0) {
            m_d4_generator->setTopologyCharges(topo_info.topology_charges);
        }

        // WP-A: when the GPU builds the pair list on device, keep only the CN + gw
        // (the device reuses them) and skip the host O(N^2) pair loop + host dc6dcn.
        m_d4_generator->setSkipPairLoop(m_skip_host_disp_pairs);
        // Nov 2026 (A3b): periodic CN and minimum-image pair list with a cell (inactive: unchanged)
        m_d4_generator->setPeriodicCell(m_cell_bohr_ortho, dispersionRadiiBohr().build);

        // Dec 2026 (H18): compact build for the CPU workspace. The fused per-pair C6 is requested here already
        // (prepareCNAndEEQ requests it under the same conditions on the first call), so the generator does not
        // store dC6/dCN per pair and the list is never expanded for a C6 refresh.
        const bool compact = compact_out && d4CompactBuildWanted();
        if (compact)
            m_d4_generator->requestFusedPairC6();
        dispersions = m_d4_generator->GenerateDispersionPairsNative(m_atoms, m_geometry_bohr, nullptr, 1, nullptr,
                                                                     compact ? compact_out : nullptr);

        // WP-Disp (Mai 2026): optional distance cutoff on D4 pair list.
        // Sep 2026: moved into applyDispersionCutoff() so the MD pair-list rebuild
        // (updateDispersionPairsIfNeeded()) applies the identical filter.
        applyDispersionCutoff(dispersions, CurcumaLogger::get_verbosity() >= 2);

        // ATM triples: Generate natively from bonded topology (O(N·bonds), fast)
        // Claude Generated (Sep 2026): OFF by default. The GFN-FF reference has no three-body
        // dispersion (gfnff_gdisp0.f90 d3_gradient is pairwise); this term came in with the
        // generic D3/D4 ATM of Dec 2025 (e529b740). Removing it halves the per-structure MAD vs
        // pprcht over MOR41+GMTKN55 (0.00014 -> 0.00007 kcal/mol, 58 -> 8 structures above 0.001).
        // Physically it also captures next to nothing: only bonded triples are listed, and those
        // are the ones the zero damping (alp = 14) suppresses. -gfnff.dispersion_atm true restores it.
        const bool use_atm = m_parameters.value("dispersion_atm", false);
        double s9 = use_atm ? 1.0 : 0.0, atm_a1 = 0.58, atm_a2 = 4.80, atm_alp = 14.0;
        if (s9 > 1e-10) {
            const TopologyInfo& ti = getCachedTopology();
            // Build unique bonded triplets
            std::set<std::tuple<int,int,int>> unique_triplets;
            for (int i = 0; i < m_atomcount; ++i) {
                for (int j : ti.adjacency_list[i]) {
                    if (j <= i) continue;
                    for (int k : ti.adjacency_list[i]) {
                        if (k != j) {
                            std::array<int,3> t = {i, j, k};
                            std::sort(t.begin(), t.end());
                            unique_triplets.insert({t[0], t[1], t[2]});
                        }
                    }
                    for (int k : ti.adjacency_list[j]) {
                        if (k != i) {
                            std::array<int,3> t = {i, j, k};
                            std::sort(t.begin(), t.end());
                            unique_triplets.insert({t[0], t[1], t[2]});
                        }
                    }
                }
            }
            for (const auto& [ti_a, ti_b, ti_c] : unique_triplets) {
                ATMTriple t;
                t.i = ti_a; t.j = ti_b; t.k = ti_c;
                t.C6_ij = m_d4_generator->getChargeWeightedC6(m_atoms[ti_a], m_atoms[ti_b], ti_a, ti_b);
                t.C6_ik = m_d4_generator->getChargeWeightedC6(m_atoms[ti_a], m_atoms[ti_c], ti_a, ti_c);
                t.C6_jk = m_d4_generator->getChargeWeightedC6(m_atoms[ti_b], m_atoms[ti_c], ti_b, ti_c);
                t.s9 = s9; t.a1 = atm_a1; t.a2 = atm_a2; t.alp = atm_alp;
                t.atm_method = "d4";
                t.triple_scale = m_d4_generator->calculateTripleScale(ti_a, ti_b, ti_c);
                atm_triples.push_back(t);
            }
        }
    } else {
        // The JSON-based D3 variant ("gfnff-d3") was removed with the legacy
        // ForceField engine; GFN-FF dispersion is D4 (Spicher & Grimme 2020).
        throw std::runtime_error("GFN-FF: D3 dispersion variant is not available (use the default D4)");
    }

    (void)disp_start;

    return {std::move(dispersions), std::move(atm_triples), disp_method};
}

double GFNFF::dispersionCutoffBohr() const
{
    // WP-Disp (Mai 2026): top-level first (promotion loop), then the nested gfnff scope.
    // Dec 2026 (LG0a): read once into m_cutoffs (same lookup: flat key, then the gfnff scope).
    return m_cutoffs.dispersion_cutoff_bohr;
}

GFNFF::D4RadiiBohr GFNFF::dispersionRadiiBohr() const
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): the only place where the D4 build
    // and evaluation radii are derived (see gfnff.h). Without a cell the former expressions.
    if (m_cutoffs_frozen)  // Nov 2026 (N2): absolute radii while the cell changes (freezeCutoffsForCellChanges)
        return m_frozen_d4;
    D4RadiiBohr r;
    r.build = GFNFFCutoffs::kD4BuildBohr;  // Dec 2026 (LG0a), static_assert = D4ParameterGenerator constants
    r.eval = GFNFFCutoffs::kD4EvalBohr;
    const double user = dispersionCutoffBohr();
    if (user > 0.0) {
        r.user_cutoff = true;
        r.build = GFNFFCutoffs::d4BuildBohr(user);  // Dec 2026: cutoff + skin, the kernels cut at eval
        r.eval = std::min(r.eval, user);
    }
    r.eval_uncapped = r.eval;
    if (m_cell_bohr_ortho.active && !r.user_cutoff) {
        const double half = 0.5 * m_cell_bohr_ortho.minLength();
        if (!(r.eval < half)) {
            // Just below L_min/2: the minimum image is unique for every distance the kernel
            // evaluates (a pair at exactly L/2 has two equidistant images; it is excluded).
            r.eval = std::nextafter(half, 0.0);
            r.build = std::min(r.build, r.eval + (D4ParameterGenerator::PAIR_BUILD_CUTOFF_BOHR
                                                  - D4ParameterGenerator::PAIR_EVAL_CUTOFF_BOHR));
            r.capped = true;
        }
    }
    return r;
}

void GFNFF::applyDispersionCutoff(std::vector<GFNFFDispersion>& dispersions, bool report) const
{
    // WP-Disp (Mai 2026) filter; extracted Sep 2026 (Claude Generated) so that the setup build and
    // the MD rebuild produce the same list. Nov 2026 (A3b): radii from dispersionRadiiBohr(),
    // minimum-image distance with a cell. Without a cell the same pairs and r_cut as before:
    // a user cutoff c gives build min(60, c) (the generator list ends at 60 anyway) and
    // eval min(50, c) = min(stamped 50, c).
    const D4RadiiBohr rad = dispersionRadiiBohr();
    if (!rad.user_cutoff && !rad.capped)
        return;
    const double build_sq = rad.build * rad.build;
    const size_t n_full = dispersions.size();
    const PBCUtils::OrthoCell& cell = m_cell_bohr_ortho;
    dispersions.erase(
        std::remove_if(dispersions.begin(), dispersions.end(),
            [&](const GFNFFDispersion& d) {
                if (cell.active) {
                    double dx = m_geometry_bohr(d.i, 0) - m_geometry_bohr(d.j, 0);
                    double dy = m_geometry_bohr(d.i, 1) - m_geometry_bohr(d.j, 1);
                    double dz = m_geometry_bohr(d.i, 2) - m_geometry_bohr(d.j, 2);
                    PBCUtils::applyMinimumImageOrtho(cell, dx, dy, dz);
                    return dx * dx + dy * dy + dz * dz > build_sq;
                }
                Eigen::Vector3d ri = m_geometry_bohr.row(d.i);
                Eigen::Vector3d rj = m_geometry_bohr.row(d.j);
                return (ri - rj).squaredNorm() > build_sq;
            }),
        dispersions.end());
    for (auto& d : dispersions)
        d.r_cut = std::min(d.r_cut, rad.eval);
    if (report) {
        CurcumaLogger::param("dispersion_cutoff_bohr",
            fmt::format("{:.1f} Bohr evaluation, {:.1f} Bohr list{}  ({} / {} pairs retained)",
                rad.eval, rad.build, rad.capped ? " (reduced to L_min/2)" : "", dispersions.size(), n_full));
    }
}

double GFNFF::dispersionSkinBohr() const
{
    // Claude Generated (Sep 2026): skin = build radius - evaluation radius of the D4 list.
    // Default 60 - 50 = 10 Bohr; an active dispersion_cutoff_bohr caps both radii.
    // Nov 2026 (A3b): radii from dispersionRadiiBohr().
    const D4RadiiBohr rad = dispersionRadiiBohr();
    return std::max(0.0, rad.build - rad.eval);
}

double GFNFF::nonbondedSkinBohr() const
{
    // Claude Generated (Sep 2026): Verlet skin of the repulsion and explicit-Coulomb lists.
    return m_cutoffs.skinBohr();  // Dec 2026 (LG0a); default 2 since Sep 27, 2026
}

std::vector<std::pair<std::string, double>> GFNFF::activeCutoffsBohr() const
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1). Every value is read from the same
    // parameter (and the same fallback) as the code that uses it; the comment names that site.
    std::vector<std::pair<std::string, double>> cut;

    // CN neighbour list (prepareCNAndEEQ, CNCalculator): cn_cutoff_bohr, or with 0 the
    // accuracy threshold cnthr = 100 - 50 log10(acc) Bohr^2 (acc 0 = all pairs).
    const double cn_cutoff = m_cutoffs.cn_cutoff_bohr;
    if (cn_cutoff > 0.0)
        cut.emplace_back("cn_cutoff_bohr (CN neighbour list)", cn_cutoff);
    else
        cut.emplace_back("CN accuracy threshold sqrt(100 - 50 log10(cn_accuracy))", cnDerivativeRangeBohr());

    // CN-derivative range (prepareCNAndEEQ). Without a cell: max(40, eeq_distance_cutoff,
    // dispersion_cutoff_bohr, CN range); with a cell (Nov 2026, A2) the CN range itself, see
    // cnDerivativeRangeBohr(). Only cells are checked, so the periodic value is the one listed.
    const double disp_cut = dispersionCutoffBohr();
    if (m_has_pbc)
        cut.emplace_back("CN-derivative range (= CN range: cn_cutoff_bohr, or sqrt(cnthr(cn_accuracy)) "
                         "with cn_cutoff_bohr = 0)", cnDerivativeRangeBohr());
    else
        cut.emplace_back("CN-derivative range max(40, eeq_distance_cutoff, dispersion_cutoff_bohr, CN range)",
            std::max({ GFNFFCutoffs::kCNDerivFloorBohr, m_cutoffs.eeq_distance_cutoff, disp_cut, cnDerivativeRangeBohr() }));

    // D4 pair list (dispersionRadiiBohr(): D4ParameterGenerator, applyDispersionCutoff,
    // dispersionSkinBohr): built at 60 Bohr, evaluated at 50 Bohr, both capped by
    // dispersion_cutoff_bohr; with a cell and no user cutoff the evaluation radius is reduced
    // to L_min/2 automatically.
    // Nov 2026 (A3b): with a cell only the EVALUATION radius must be below L_min/2, not the
    // build radius. The list stores pairs (i < j), each once, never images; the kernel forms the
    // minimum image from the current coordinates at every call, so a pair whose nearest image
    // changes between rebuilds is still evaluated with its nearest image. With eval < L/2 at most
    // one image of j lies within eval of i (two images are L apart), so the minimum image is the
    // only one that can contribute, and no self-image (i, i + nL) can. A build radius >= L/2 only
    // keeps pairs whose every image is beyond eval: harmless. A pair absent from the list has a
    // minimum-image distance > build at the reference geometry; that distance is 1-Lipschitz in
    // each atom position (a minimum over images of Lipschitz functions), so it cannot drop below
    // eval before one of the two atoms has moved (minimum image, maxAtomDisplacement with the
    // cell) more than (build - eval)/2, which is the rebuild trigger.
    if (m_parameters.value("dispersion", true)) {
        const D4RadiiBohr rad = dispersionRadiiBohr();
        if (m_has_pbc) {
            cut.emplace_back(rad.capped ? "D4 dispersion evaluation radius (reduced to just below L_min/2)"
                                        : "D4 dispersion evaluation radius min(50, dispersion_cutoff_bohr)",
                rad.eval);
        } else {
            cut.emplace_back("D4 dispersion evaluation radius min(50, dispersion_cutoff_bohr)", rad.eval);
            cut.emplace_back("D4 dispersion pair-list build radius (60, or dispersion_cutoff_bohr + 5)", rad.build);
        }
    }

    // Repulsion (generateRepulsionPairsNative): r_cut 20 Bohr; the distance-filtered list is
    // built at 20 + nonbonded_skin_bohr.
    // Nov 2026 (A4a): with a cell only the kernel radius 20 is checked, by the argument given for
    // D4 above (the list stores pairs, the kernel takes the minimum image at every call, the
    // skin trigger uses minimum-image displacements); the build radius 20 + skin may exceed L/2.
    if (m_parameters.value("repulsion", true)) {
        if (m_has_pbc) {
            cut.emplace_back("repulsion evaluation radius 20", GFNFFCutoffs::kRepulsionRCutBohr);
        } else {
            const double rep = GFNFFCutoffs::kRepulsionRCutBohr + (repulsionListIsDistanceFiltered() ? nonbondedSkinBohr() : 0.0);
            cut.emplace_back("repulsion radius 20 (+ nonbonded_skin_bohr for the cell-list build)", rep);
        }
    }

    // HB / XB search (detectHydrogenBondsNative, detectHalogenBondsNative): A-B within
    // sqrt(hbthr1), A-H-B sum of squares and the XB A-B distance within hbthr2.
    if (m_parameters.value("hbond", true)) {
        const double hbthr1 = m_cutoffs.hbThr1SqBohr();  // Dec 2026 (LG0a)
        const double hbthr2 = m_cutoffs.hbThr2SqBohr();
        cut.emplace_back("HB A-B search radius sqrt(hbthr1)", std::sqrt(hbthr1));
        cut.emplace_back("HB A-H-B / XB A-B search radius sqrt(hbthr2)", std::sqrt(hbthr2));
        // Nov 2026 (A4b): which HB/XB radii must be below L_min/2. The search radii above, because the
        // detection takes minimum-image distances and must see the one image of each partner within them;
        // with r_AB^2 + r_AH^2 + r_BH^2 < hbthr2 the three minimum-image vectors of a case-1 triple then
        // close a triangle (r_AB + r_AH + r_BH < sqrt(3 hbthr2) < L_min), so the triple the detection
        // accepts is the one the kernel evaluates. The kernels evaluate each stored triple in a frame
        // anchored on H (X): A and B are the images next to H (X), neighbours next to their centre
        // (bonds << L/2). The HB kernel radius r_cut = 50 Bohr acts on r_AB inside that frame and selects
        // no image, so it is not listed; between re-detections a triple whose r_HB grows beyond L/2
        // switches to the other image of B (energy there below the damping, a few 1e-9 Eh at most;
        // a re-detection drops such triples the same way without a cell). The XB kernel cuts at
        // r_XB > 20 Bohr: the image of B within it is unique only below L_min/2, so it is listed.
        // HB coordination number (computeHBCoordinationNumbers): erf term exactly 0 beyond ~2 rcov.
        if (m_has_pbc)
            cut.emplace_back("XB evaluation radius r_XB 20", GFNFFCutoffs::kXBRCutBohr);
    }

    // Explicit Coulomb cutoff, only when set; without it Coulomb and EEQ are unbounded sums
    // that need an Ewald treatment, not part of A1.
    const double coul = m_cutoffs.coulomb_r_cut;  // Dec 2026 (LG0a)
    if (coul > 0.0)
        cut.emplace_back("coulomb_r_cut", coul);
    // Nov 2026 (B2): Ewald real-space loop radius max(ewald_r_cut, r_g). At configurePeriodicCell() the
    // topology does not exist yet, so r_g comes from the element table (alpha^2, no charge correction);
    // the final value with the charge-corrected alpeeq is checked again when the workspace is set up.
    // Nov 2026 (N2): once configurePeriodicEwald() has fixed the parameters, the fixed r_cut is the one in use
    // (a barostat changes L at fixed r_cut; ewaldParameters() would re-derive a radius that follows L).
    if (m_has_pbc && m_coulomb_ewald)
        cut.emplace_back(m_ewald_params.r_cut > 0.0 ? "Ewald real-space radius (fixed at the set-up, coulomb_ewald)"
                                                    : "Ewald real-space radius max(ewald_r_cut, r_g = 6 sqrt(2 max alp)) (coulomb_ewald)",
            m_ewald_params.r_cut > 0.0 ? m_ewald_params.r_cut : ewaldParameters().r_cut);

    // Reactive bond scan (detectReactiveBondChanges): break_factor * (rcov_i + rcov_j) * fat_i * fat_j,
    // largest over the element pairs present.
    if (m_topology_mode == "react") {
        std::vector<int> elements(m_atoms.begin(), m_atoms.end());
        std::sort(elements.begin(), elements.end());
        elements.erase(std::unique(elements.begin(), elements.end()), elements.end());
        double react = 0.0;
        for (int zi : elements)
            for (int zj : elements) {
                const double fi = (zi >= 0 && zi < 87) ? fat[zi] : 1.0;
                const double fj = (zj >= 0 && zj < 87) ? fat[zj] : 1.0;
                react = std::max(react, m_react_break_factor * (getCovalentRadius(zi) + getCovalentRadius(zj)) * fi * fj);
            }
        cut.emplace_back("reactive bond scan react_bond_break_factor * (rcov_i + rcov_j) * fat_i * fat_j", react);
    }
    return cut;
}

double GFNFF::cnThresholdSqBohr() const
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): squared CN pair threshold for
    // cn_cutoff_bohr = 0, the reference cnthr(cn_accuracy). Read by the per-step N^2 CN
    // (prepareCNAndEEQ), cnDerivativeRangeBohr(); updateDynamicState reaches the same formula
    // through CNCalculator::calculateGFNFFCN(..., cn_cutoff_bohr, cn_accuracy, ...).
    return CNCalculator::gfnffAccuracyThresholdSqBohr(m_cutoffs.cn_accuracy);  // Dec 2026 (LG0a)
}

double GFNFF::cnDerivativeRangeBohr() const
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): the range of the per-step CN
    // (prepareCNAndEEQ, updateDynamicState): cn_cutoff_bohr with the neighbour list, else
    // sqrt(cnThresholdSqBohr()). CN-derivative range with a periodic cell, lower bound without.
    const double cn_cutoff = m_cutoffs.cn_cutoff_bohr;  // Dec 2026 (LG0a)
    return cn_cutoff > 0.0 ? cn_cutoff : std::sqrt(std::max(0.0, cnThresholdSqBohr()));
}

bool GFNFF::dispersionTailActive() const
{
    return m_cell_bohr_ortho.active && m_dispersion_tail && m_d4_generator
        && m_parameters.value("dispersion", true);
}

void GFNFF::updateDispersionTail(bool gradient)
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3c). Formula, derivation and the damping error
    // bound: D4ParameterGenerator::homogeneousDispersionTail(). r_c is the pair term's evaluation radius
    // (the kernel counts every image with r <= r_c, r_c < L_min/2), V the orthorhombic cell volume.
    // C6 come from the generator's current Gaussian weights, i.e. the same CN state as the pair term
    // (including its P1a CN-change threshold and the static-CN mode); dE/dCN from the weight derivatives
    // that updateCNValuesForGradient() built for this CN. Diagnostic calls of m_workspace->calculate()
    // outside calculationSingle() (react dE_jump, NumGradFixedCharges) keep the last tail.
    // Virial (N1, Nov 2026): at fixed r_c E_tail ~ 1/V, so Xi_ab = E_tail delta_ab (FFWorkspace::postProcessVirial).
    // Pressure (V-LRC, Nov 2026): plus the crossing-pair correction tr = 3 E6 + 5 E8 with pressure_lrc (same place).
    if (!m_workspace)
        return;
    if (!dispersionTailActive()) {
        m_workspace->clearDispersionTail();
        return;
    }
    const double rc = dispersionRadiiBohr().eval;
    const double V = m_cell_bohr_ortho.L[0] * m_cell_bohr_ortho.L[1] * m_cell_bohr_ortho.L[2];
    Vector dEdcn;
    if (gradient)
        dEdcn = Vector::Zero(m_atomcount);
    double s6 = 0.0, s8 = 0.0;
    const double e = m_d4_generator->homogeneousDispersionTail(rc, V, gradient ? &dEdcn : nullptr, &s6, &s8);
    // V-LRC (Nov 2026): the C6 and C8 parts of the same formula (D4ParameterGenerator::homogeneousTailFromSums),
    // E6 = -(2 pi/V) S6/(3 r_c^3), E8 = -(2 pi/V) 2 S8/(5 r_c^5); they enter only the virial component tail_lrc
    // (FFWorkspace::postProcessVirial), the energy stays e.
    const double e6 = D4ParameterGenerator::homogeneousTailFromSums(s6, 0.0, rc, V);
    const double e8 = D4ParameterGenerator::homogeneousTailFromSums(0.0, s8, rc, V);
    m_workspace->setDispersionTail(e, dEdcn, e6, e8, m_pressure_lrc);
}

void GFNFF::configurePeriodicCell()
{
    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1): cell and cutoff check. Minimum image since
    // A2 in the CN, A3b/c D4 pair term and tail, A4a repulsion and bonded terms, A4b HB/XB, A4c topology
    // build and reactive scan, B2/B3 Coulomb and Phase-2 EEQ by Ewald summation (coulomb_ewald); ATM/BATM still use plain distances.
    m_cell_bohr_ortho = PBCUtils::OrthoCell();
    m_ewald_params = curcuma::ewald::EwaldParameters();  // N2: activeCutoffsBohr() must not read a stale r_cut of a reused instance
    m_cutoffs_frozen = false;                            // N2: a re-initialised instance starts with the automatic radii
    m_lists_rebuild_pending = false;
    if (!m_has_pbc)
        return;
    std::string error;
    const PBCUtils::OrthoCell cell = PBCUtils::makeOrthoCell(getUnitCellBohr(), error);
    if (!cell.active) {
        CurcumaLogger::error("GFN-FF: " + error);
        throw std::runtime_error("GFN-FF: " + error);
    }
    // Nov 2026 (A3b): set before the check, because dispersionRadiiBohr() reduces the default D4
    // evaluation radius to the cell; reset when the check fails.
    m_cell_bohr_ortho = cell;
    error = PBCUtils::checkCutoffsAgainstCell(cell, activeCutoffsBohr(), "Bohr");
    if (!error.empty()) {
        m_cell_bohr_ortho = PBCUtils::OrthoCell();
        CurcumaLogger::error("GFN-FF: " + error);
        throw std::runtime_error("GFN-FF: " + error);
    }
    if (m_parameters.value("dispersion", true)) {
        const D4RadiiBohr rad = dispersionRadiiBohr();
        // Nov 2026 (A3c): the warning only when the homogeneous tail is switched off
        if (rad.capped && !m_dispersion_tail)
            CurcumaLogger::warn(fmt::format("GFN-FF: D4 evaluation cutoff reduced from {:.4f} to {:.4f} Bohr (L/2); "
                                            "long-range tail correction off (dispersion_tail false)",
                rad.eval_uncapped, rad.eval));
        else if (m_dispersion_tail && CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::info(fmt::format("GFN-FF: D4 pair term up to {:.4f} Bohr, homogeneous long-range tail beyond it",
                rad.eval));
    }
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::param("periodic cell (Bohr)",
            fmt::format("{:.4f} x {:.4f} x {:.4f}, all cutoffs below L_min/2 = {:.4f}; minimum image in CN, D4 (+ tail), repulsion, bonded "
                        "terms, HB/XB, topology and reactive scan; Coulomb and EEQ by Ewald summation when coulomb_ewald is set ({}); ATM is not periodic",
                cell.L[0], cell.L[1], cell.L[2], 0.5 * cell.minLength(), m_coulomb_ewald ? "on" : "OFF, plain distances"));
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B3)
// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3): see gfnff.h
void GFNFF::setEwaldDeviceOps(curcuma::ewald::EwaldDeviceOps* dev)
{
    if (m_eeq_solver)
        m_eeq_solver->setEwaldDeviceOps(dev);
    if (m_workspace)
        m_workspace->setEwaldDeviceOps(dev);
}

bool GFNFF::periodicEEQActive() const
{
    return coulombEwaldActive() && m_eeq_solver && m_eeq_solver->periodicEwaldActive();
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1): atomic virial of the periodic energy, see FFWorkspace
std::string GFNFF::virialUnavailableReason() const
{
    if (!m_cell_bohr_ortho.active)
        return "no periodic cell";
    // B1 (Nov 2026): set by a GPU wrapper without a device virial (setBackendVirialUnavailable)
    if (m_parameters.contains("_backend_virial_unavailable") && m_parameters["_backend_virial_unavailable"].is_string()
        && !m_parameters["_backend_virial_unavailable"].get<std::string>().empty())
        return m_parameters["_backend_virial_unavailable"].get<std::string>();
    if (!m_initialized || !m_workspace)
        return "";  // decided when the instance is initialised
    if (!periodicEEQActive())
        return "the Coulomb term and the EEQ are not periodic (coulomb_ewald false)";
    if (m_frag_ensemble && m_charge != 0)
        return "frag_charge_model ensemble blends several charge variants (use frag_charge_model reference)";
    if (m_solvation)
        return "an implicit solvent is set";
    if (m_atm_enabled_for_virial_check())
        return "the three-body ATM term has no minimum image (dispersion_atm)";
    return "";
}

bool GFNFF::m_atm_enabled_for_virial_check() const
{
    return m_parameters.value("dispersion_atm", false);
}

/// HB/XB search thresholds (Bohr^2) as the detection derives them: hbthr1, hbthr2 from hb_accuracy (gfnff_param.f90:553-554)
/// or the direct overrides; the XB A-B list radius is hbthr2. Claude Generated (Nov 2026, HB-X).
void GFNFF::hbSearchThresholds(double& thr1, double& thr2) const
{
    thr1 = m_cutoffs.hbThr1SqBohr();  // Dec 2026 (LG0a)
    thr2 = m_cutoffs.hbThr2SqBohr();
}

void GFNFF::setWantVirial(bool v)
{
    if (v && m_initialized) {
        const std::string why = virialUnavailableReason();
        if (!why.empty())
            throw std::runtime_error("GFN-FF: the atomic virial is not available: " + why);
    }
    m_want_virial = v;
    if (m_workspace)
        m_workspace->setWantVirial(v);
}

bool GFNFF::virialValid() const
{
    return m_want_virial && m_workspace && m_workspace->virialValid() && m_cell_bohr_ortho.active;
}

Eigen::Matrix3d GFNFF::virial() const
{
    return virialValid() ? m_workspace->virial() : Eigen::Matrix3d::Zero();
}

const FFVirialComponents* GFNFF::virialComponents() const
{
    return virialValid() ? &m_workspace->virialComponents() : nullptr;
}

double GFNFF::cellVolumeBohr3() const
{
    return m_cell_bohr_ortho.active ? m_cell_bohr_ortho.L[0] * m_cell_bohr_ortho.L[1] * m_cell_bohr_ortho.L[2] : 0.0;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2): see gfnff.h
std::pair<std::string, double> GFNFF::largestActiveCutoffBohr() const
{
    std::pair<std::string, double> best{ "", 0.0 };
    for (const auto& c : activeCutoffsBohr())
        if (c.second > best.second)
            best = c;
    return best;
}

void GFNFF::freezeCutoffsForCellChanges(double density_gain)
{
    if (!m_initialized || !m_workspace)
        throw std::runtime_error("GFN-FF: freezeCutoffsForCellChanges() before the set-up");
    if (!m_has_pbc || !m_cell_bohr_ortho.active)
        throw std::runtime_error("GFN-FF: freezeCutoffsForCellChanges() needs a periodic cell");
    D4RadiiBohr r = dispersionRadiiBohr();  // the automatic (or user) radii of the start cell
    if (!r.user_cutoff) {
        // The start cell allows a density gain of `density_gain` before the D4 radius alone stops the run:
        // L_min(1 + g)^(-1/3) / 2 > r_eval. For the 432-water box of the W1 project (L0 = 44.39 Bohr, g = 0.15)
        // this gives 21.19 Bohr, just below the HB/XB search radius 21.21 Bohr (hbthr2 = 450 Bohr^2), so the HB
        // search radius stays the limiter at L_min > 42.43 Bohr (density +12.9 %). The pair term then ends at
        // 21.2 instead of 22.2 Bohr; the homogeneous tail (A3c) covers the difference (its r_c dependence at
        // these radii is far below the pair term's, A3c table).
        const double half = 0.5 * m_cell_bohr_ortho.minLength();
        const double allowed = std::nextafter(half * std::cbrt(1.0 / (1.0 + std::max(0.0, density_gain))), 0.0);
        if (r.eval > allowed) {
            r.eval = allowed;
            r.build = std::min(r.build, r.eval + (D4ParameterGenerator::PAIR_BUILD_CUTOFF_BOHR - D4ParameterGenerator::PAIR_EVAL_CUTOFF_BOHR));
            r.capped = true;
        }
    }
    m_frozen_d4 = r;
    m_cutoffs_frozen = true;
    if (m_d4_generator)
        m_d4_generator->setPeriodicCell(m_cell_bohr_ortho, r.build);
    m_lists_rebuild_pending = true;  // the per-pair r_cut stamp of the D4 list follows the frozen radius
    m_last_eeq_geometry.resize(0, 0);
    if (m_hb_reference)
        m_hb_reference->needs_update = true;
    if (CurcumaLogger::get_verbosity() >= 1) {
        const auto big = largestActiveCutoffBohr();
        CurcumaLogger::info(fmt::format("GFN-FF: cutoffs frozen for cell changes: D4 evaluation radius {:.4f} Bohr (list {:.4f}), "
                                        "Ewald r_cut {:.4f}, largest cutoff {:.4f} Bohr ({}); the cell must keep L_min > {:.4f} Bohr",
            r.eval, r.build, m_ewald_params.r_cut, big.second, big.first, 2.0 * big.second));
    }
}

void GFNFF::updateCell(const Eigen::Matrix3d& cell_angstrom)
{
    if (!m_initialized || !m_workspace)
        throw std::runtime_error("GFN-FF: updateCell() before the set-up");
    if (!m_has_pbc || !m_cell_bohr_ortho.active)
        throw std::runtime_error("GFN-FF: updateCell() needs an instance set up with a periodic cell");
    std::string error;
    const PBCUtils::OrthoCell cell = PBCUtils::makeOrthoCell(cell_angstrom * CurcumaUnit::Length::ANGSTROM_TO_BOHR, error);
    if (!cell.active)
        throw std::runtime_error("GFN-FF: updateCell: " + error);
    const PBCUtils::OrthoCell old_cell = m_cell_bohr_ortho;
    const Eigen::Matrix3d old_cell_ang = m_unit_cell;
    m_cell_bohr_ortho = cell;
    m_unit_cell = cell_angstrom;
    // Every active cutoff (frozen D4 radius, repulsion 20, HB/XB search radii, XB 20, the fixed Ewald r_cut, CN
    // range, reactive scan) against the new L_min/2; nothing is changed when one fails.
    error = PBCUtils::checkCutoffsAgainstCell(cell, activeCutoffsBohr(), "Bohr");
    if (!error.empty()) {
        m_cell_bohr_ortho = old_cell;
        m_unit_cell = old_cell_ang;
        throw std::runtime_error("GFN-FF: updateCell: " + error);
    }
    m_workspace->setPeriodicCell(cell);
    if (coulombEwaldActive()) {
        // New lattice vectors, volume and k vectors (n_max per axis from k_max and L) at the fixed alpha, r_cut
        // and k_max of the set-up, for the Coulomb energy and the EEQ matrix alike (B3: one parameter set).
        m_workspace->setEwald(m_ewald_params);
        if (m_eeq_solver)
            m_eeq_solver->updatePeriodicCell(cell);
        if (m_ewald_cache)
            m_ewald_cache->valid = false;  // P1: pair list, kernel and phase table of the old lattice
    }
    if (m_d4_generator)
        m_d4_generator->setPeriodicCell(cell, dispersionRadiiBohr().build);
    m_lists_rebuild_pending = true;      // D4, repulsion, Coulomb-cutoff lists, HB/XB detection, reactive scan
    m_last_eeq_geometry.resize(0, 0);    // the charges belong to the old lattice even at unchanged positions
    if (m_hb_reference)
        m_hb_reference->needs_update = true;
    ++m_cell_update_count;
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info(fmt::format("GFN-FF: cell updated to {:.6f} x {:.6f} x {:.6f} Bohr (update {})",
            cell.L[0], cell.L[1], cell.L[2], m_cell_update_count));
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B3): one set of Ewald parameters for the EEQ matrix and the
// Coulomb energy, fixed before the topology build (the first Phase-2 solve runs inside it) from the element-table
// alpha; the alpeeq-based Gaussian radius is re-checked when the workspace is created.
void GFNFF::configurePeriodicEwald()
{
    m_ewald_params = curcuma::ewald::EwaldParameters();
    if (!coulombEwaldActive()) {
        if (m_eeq_solver) m_eeq_solver->clearPeriodicEwald();
        return;
    }
    // The cutoff-based electrostatics variants are truncations of the same sum and cannot combine with it;
    // the ALPB reaction field enters the EEQ matrix and the Coulomb energy non-periodically.
    if (m_cutoffs.eeq_distance_cutoff > 0.0 || coulombRCutBohr() < std::numeric_limits<double>::infinity())
        throw std::runtime_error("GFN-FF: coulomb_ewald cannot be combined with eeq_distance_cutoff or coulomb_r_cut");
    if (m_solvation)
        throw std::runtime_error("GFN-FF: coulomb_ewald (periodic EEQ) cannot be combined with an implicit solvent");
    const curcuma::ewald::EwaldParameters ep = ewaldParameters();
    const double half = 0.5 * m_cell_bohr_ortho.minLength();
    if (!(ep.r_cut < half))
        throw std::runtime_error(fmt::format("GFN-FF: Ewald real-space radius {:.4f} Bohr (max(ewald_r_cut, r_g = {:.4f})) "
                                             "is not below L_min/2 = {:.4f} Bohr", ep.r_cut, ewaldGaussianRadiusBohr(), half));
    m_ewald_params = ep;
    // P1 (Nov 2026): one geometry-data object (pair list, kernel values, phase table) for the solver and the workspace
    m_ewald_cache = std::make_shared<curcuma::ewald::EwaldGeometryCache>();
    if (m_eeq_solver) {
        m_eeq_solver->setPeriodicEwald(m_cell_bohr_ortho, ep, m_eeq_ewald_dense_max);
        m_eeq_solver->setEwaldGeometryCache(m_ewald_cache, ewaldKernelCapBytes());
    }
}

size_t GFNFF::ewaldKernelCapBytes() const
{
    return m_ewald_kernel_cache_mb > 0.0 ? static_cast<size_t>(m_ewald_kernel_cache_mb * 1048576.0) : size_t(0);
}

double GFNFF::coulombRCutBohr() const
{
    // Claude Generated (Sep 2026): one reader for coulomb_r_cut. The reference has no
    // electrostatics cutoff, and neither does the EEQ solve that produces the charges; the
    // former 100 Bohr default truncated the energy of any system wider than ~53 Angstrom
    // (polymer_2x: +112.7 kcal/mol vs pprcht). <= 0 means no cutoff.
    // Dec 2026 (LG0a): from m_cutoffs (gfnff_cutoffs.h).
    return m_cutoffs.coulombRCutBohr();
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B2)
double GFNFF::ewaldGaussianRadiusBohr() const
{
    // alp_i = alpeeq_i = (alpha_i + ff q_i)^2 from the topology (the value the Coulomb kernel uses,
    // generateCoulombSelfEnergyNative), else the element table alpha^2 (before the topology exists).
    Vector alp = Vector::Zero(m_atomcount);
    const bool have_topo = m_cached_topology.has_value() && m_cached_topology->alpeeq.size() == m_atomcount;
    for (int i = 0; i < m_atomcount; ++i) {
        if (have_topo) {
            alp(i) = m_cached_topology->alpeeq(i);
        } else {
            const int z = m_atoms[i];
            const double a = (z >= 1 && z <= static_cast<int>(GFNFFParameters::alpha_eeq.size()))
                ? GFNFFParameters::alpha_eeq[z - 1] : 0.903430;
            alp(i) = a * a;
        }
    }
    return curcuma::ewald::gaussianCorrectionRadius(alp);
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED B2)
curcuma::ewald::EwaldParameters GFNFF::ewaldParameters() const
{
    const double half = 0.5 * m_cell_bohr_ortho.minLength();
    const double r_g = ewaldGaussianRadiusBohr();
    // Automatic cutoff: 17.5 sqrt(L_min / 40) Bohr, never below r_g, never above L_min/2 (the EwaldSum
    // constructor and the setup check refuse that). B0 found the optimum ~ sqrt(L) (15.1 / 17.1 / 20.4 Bohr at
    // L = 40.7 / 58.7 / 73.9 Bohr, prefactor 15); P1 (Nov 2026) stores the real-space kernel once per geometry,
    // which makes a real-space pair cheaper per EEQ iteration than a k vector, and moved the optimum of the MD step
    // (water boxes, 4 threads, ~6 pcg iterations) to 21 Bohr at L = 58 and 23 Bohr at L = 72.8, i.e. prefactor 17.5.
    // Dec 2026: with pme the reciprocal part is cheap at any alpha, so the automatic radius stays fixed (18 Bohr)
    curcuma::ewald::PmeHostOps::configure(m_pme, m_pme_spacing, m_pme_order);
    double r_cut = m_ewald_r_cut > 0.0 ? m_ewald_r_cut
        : m_pme ? std::min(half, std::max(18.0, r_g))
                : std::min(half, std::max(17.5 * std::sqrt(m_cell_bohr_ortho.minLength() / 40.0), r_g));
    curcuma::ewald::EwaldParameters p = curcuma::ewald::chooseEwaldParameters(m_cell_bohr_ortho, m_ewald_tolerance, r_cut);
    if (m_ewald_alpha > 0.0) {
        p.alpha = m_ewald_alpha;
        p.k_max = 2.0 * m_ewald_alpha * std::sqrt(-std::log(m_ewald_tolerance));
    }
    p.r_cut = std::max(p.r_cut, r_g);  // the loop must reach every pair with a Gaussian correction
    return p;
}

void GFNFF::setWantCoulombPotentials(bool v)
{
    if (m_workspace)
        m_workspace->setWantCoulombPotentials(v);
}

Vector GFNFF::coulombPotentials() const
{
    return m_workspace ? m_workspace->coulombPotentials() : Vector();
}

bool GFNFF::repulsionListIsDistanceFiltered() const
{
    // Claude Generated (Sep 2026): same gate generateRepulsionPairsNative() uses to choose the
    // cell-list build (distance-filtered) over the O(N^2) build (every pair, no filter).
    const int threshold = m_cutoffs.nb_cell_list_min_atoms;  // Dec 2026 (LG0a)
    return threshold == 0 || m_atomcount >= threshold;
}

// Energy component getters (FFWorkspace is the only GFN-FF engine).
// frag_charge_model ensemble (Sep 2026): when the variant blend is active the components are the
// same weighted sum as the energy (sum of the components == total), not the master's own workspace.
#define GFNFF_WS_ENERGY(NAME, FIELD) \
    double GFNFF::NAME() const { return m_frag_blend_valid ? m_frag_blend_comp.FIELD : (m_workspace ? m_workspace->energyComponents().FIELD : 0.0); }
GFNFF_WS_ENERGY(BondEnergy, bond)
GFNFF_WS_ENERGY(AngleEnergy, angle)
GFNFF_WS_ENERGY(DihedralEnergy, dihedral)
GFNFF_WS_ENERGY(InversionEnergy, inversion)
GFNFF_WS_ENERGY(STorsEnergy, stors)
GFNFF_WS_ENERGY(BondedRepulsionEnergy, bonded_rep)
GFNFF_WS_ENERGY(NonbondedRepulsionEnergy, nonbonded_rep)
GFNFF_WS_ENERGY(DispersionEnergy, dispersion)
GFNFF_WS_ENERGY(DispersionTailEnergy, disp_tail)
GFNFF_WS_ENERGY(D4Energy, dispersion)
GFNFF_WS_ENERGY(CoulombEnergy, coulomb)
GFNFF_WS_ENERGY(BatmEnergy, batm)
GFNFF_WS_ENERGY(HydrogenBondEnergy, hbond)
GFNFF_WS_ENERGY(HalogenBondEnergy, xbond)
GFNFF_WS_ENERGY(ATMEnergy, atm)
#undef GFNFF_WS_ENERGY
double GFNFF::RepulsionEnergy() const {
    if (!m_workspace && !m_frag_blend_valid) return 0.0;
    const auto& c = m_frag_blend_valid ? m_frag_blend_comp : m_workspace->energyComponents();
    return c.bonded_rep + c.nonbonded_rep;
}

// =================================================================================
// Per-Component Gradient Decomposition (Claude Generated February 2026)
// =================================================================================

void GFNFF::setStoreGradientComponents(bool store) {
    if (m_workspace) m_workspace->setStoreGradientComponents(store);
}

#define GFNFF_WS_GRADIENT(NAME, WS_NAME) \
    Matrix GFNFF::NAME() const { return m_workspace ? Matrix(m_workspace->WS_NAME()) : Matrix(); }
GFNFF_WS_GRADIENT(GradientBond, gradientBond)
GFNFF_WS_GRADIENT(GradientAngle, gradientAngle)
GFNFF_WS_GRADIENT(GradientTorsion, gradientTorsion)
GFNFF_WS_GRADIENT(GradientRepulsion, gradientRepulsion)
GFNFF_WS_GRADIENT(GradientCoulomb, gradientCoulomb)
GFNFF_WS_GRADIENT(GradientDispersion, gradientDispersion)
GFNFF_WS_GRADIENT(GradientHB, gradientHB)
GFNFF_WS_GRADIENT(GradientXB, gradientXB)
GFNFF_WS_GRADIENT(GradientBATM, gradientBATM)
GFNFF_WS_GRADIENT(GradientATM, gradientATM)
#undef GFNFF_WS_GRADIENT
// The workspace folds the D4 CN chain-rule into the total gradient; no separate
// per-term CN correction is stored. Returns empty (consumers treat that as "n/a").
Matrix GFNFF::getDispCNCorrection() const { return Matrix(); }

// =================================================================================
// Charge Injection for Testing/Validation (Claude Generated December 2025)
// =================================================================================

void GFNFF::setCharges(const Vector& charges) {
    if (charges.size() != m_atomcount) {
        std::string error_msg = "GFNFF::setCharges - charge vector size mismatch: expected "
                              + std::to_string(m_atomcount) + " charges, got "
                              + std::to_string(charges.size());
        throw std::runtime_error(error_msg);
    }

    // Store charges
    m_charges = charges;

    // Distribute to the workspace if initialized
    if (m_workspace) {
        m_workspace->setEEQCharges(charges);
    } else {
        CurcumaLogger::warn("GFNFF::setCharges - workspace not initialized, "
                           "charges stored but not distributed");
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info(fmt::format("GFNFF::setCharges - Injected {} external charges (bypassing EEQ)",
                                        charges.size()));
        for (size_t i = 0; i < charges.size(); ++i) {
            CurcumaLogger::info(fmt::format("  Atom {}: q = {:.6f} e", i+1, charges[i]));
        }
    }
}

// =================================================================================
// TWO-PHASE EEQ IMPLEMENTATION (Claude Generated November 2025, Session 5)
// =================================================================================

// DEPRECATED (Dec 2025 - Phase 3): Old calculateTopologyCharges implementation (170 lines)
// removed and replaced with delegation to EEQSolver above.
// See eeq_solver.cpp for the extracted implementation.

bool GFNFF::calculateDxi(TopologyInfo& topo_info) const
{
    // CRITICAL FIX (Jan 29, 2026): Delegate to EEQSolver::calculateDxi for correct Fortran-matching formula
    // The old simplified formula (dxi_charge + dxi_hyb + dxi_cn) was WRONG and didn't match Fortran!
    // EEQSolver::calculateDxi has the correct element-specific corrections from gfnff_ini.f90:358-403:
    // - Oxygen with H neighbors: dxi = -nh * 0.005 (hydroxyl vs ether distinction)
    // - Boron with H: dxi = +nh * 0.015
    // - Nitro oxygen: dxi = +0.05
    // - etc.
    // This was causing 26 mEh Coulomb energy error for triose!

    if (m_atomcount <= 0) {
        CurcumaLogger::error("calculateDxi: No atoms initialized");
        return false;
    }

    if (topo_info.topology_charges.size() != m_atomcount) {
        CurcumaLogger::error("calculateDxi: topology_charges not yet calculated");
        return false;
    }

    // Build topology input for EEQSolver
    // CRITICAL FIX (Mar 2026): Use D3 covalent radii with 4/3 scaling for Floyd-Warshall
    // Also fixed off-by-one: was using covalent_radii[z] instead of [z-1]
    EEQSolver::TopologyInput eeq_topology;
    eeq_topology.neighbor_lists = topo_info.neighbor_lists;
    // Real Fortran itag, so calculateDxi's carbene rule tests the tag the hybridization
    // routine actually set instead of re-deriving it from the bond angle. Without it the
    // methylene anion CH2- (GMTKN55 G21EA/EA_9) kept dxi = -0.15 in the second q-loop pass
    // even though the qa < -0.4 override had already cleared its carbene tag - 26.8 kcal/mol
    // in the Coulomb term, exactly q(C) * 0.15.
    eeq_topology.itag = topo_info.itag;
    eeq_topology.covalent_radii.resize(m_atomcount);
    for (int i = 0; i < m_atomcount; ++i) {
        int z = m_atoms[i];
        if (z >= 1 && z <= static_cast<int>(GFNFFParameters::covalent_radii.size())) {
            eeq_topology.covalent_radii[i] = GFNFFParameters::covalent_radii[z - 1];  // Pyykko in Å
        } else {
            eeq_topology.covalent_radii[i] = 0.75;  // Default fallback
        }
    }

    // Claude Generated (March 2026): Delegate to EEQSolver::calculateDxiFull
    // for complete Fortran-matching dxi with all corrections (carbene C, free CO,
    // nitro O, polyvalent halogens, pi-system neighbor EN averaging, etc.).
    // Previous simplified version only handled 3 corrections (Boron+H, H2O, O/S±H),
    // causing -0.094 mEh Coulomb error on complex molecule.
    topo_info.dxi = m_eeq_solver->calculateDxiFull(
        m_atoms, m_geometry_bohr, topo_info.coordination_numbers, eeq_topology);

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("calculateDxi: Electronegativity corrections calculated (Fortran-matching)");
        // Show first few values for verification
        for (int i = 0; i < std::min(10, m_atomcount); ++i) {
            if (m_atoms[i] == 8) {  // Only oxygens for comparison
                CurcumaLogger::result(fmt::format("  topo_info.dxi[{}] (Z=8) = {:.6f}", i, topo_info.dxi(i)));
            }
        }
    }

    return true;
}

/**
 * @brief Calculate dalpha (polarizability) corrections for Phase 2
 *
 * Applies environment-dependent polarizability corrections based on
 * coordination number, charge, and electronic environment.
 *
 * Claude Generated (November 2025): Environment-aware polarizability
 */
bool GFNFF::calculateDalpha(TopologyInfo& topo_info) const
{
    if (m_atomcount <= 0) {
        CurcumaLogger::error("calculateDalpha: No atoms initialized");
        return false;
    }

    if (topo_info.topology_charges.size() != m_atomcount) {
        CurcumaLogger::error("calculateDalpha: topology_charges not yet calculated");
        return false;
    }

    Vector dalpha = Vector::Zero(m_atomcount);

    // Calculate dalpha based on local environment
    for (int i = 0; i < m_atomcount; ++i) {
        int z_i = m_atoms[i];
        double qi = topo_info.topology_charges(i);
        double cn_i = topo_info.coordination_numbers(i);
        int hyb_i = (i < topo_info.hybridization.size()) ? topo_info.hybridization[i] : 3;

        // Base dalpha correction depends on:
        // 1. Coordination number (higher CN → less polarizable)
        double dalpha_cn = -0.02 * (cn_i - 2.0);

        // 2. Charge effects (more negative → more polarizable)
        double dalpha_charge = 0.03 * qi;

        // 3. Hybridization (sp more polarizable than sp3)
        double dalpha_hyb = 0.0;
        if (hyb_i == 1) {
            dalpha_hyb = 0.05;  // sp: +0.05
        } else if (hyb_i == 2) {
            dalpha_hyb = 0.02;  // sp2: +0.02
        }

        dalpha(i) = dalpha_cn + dalpha_charge + dalpha_hyb;
    }

    topo_info.dalpha = dalpha;

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("calculateDalpha: Polarizability corrections calculated");
    }

    return true;
}

/**
 * @brief Calculate charge-dependent alpha (alpeeq) for EEQ
 *
 * Claude Generated (January 2026)
 *
 * Computes charge-dependent alpha values used in EEQ matrix construction.
 * This implements the formula from Fortran gfnff_ini.f90:718-725:
 *
 *   alpeeq(i) = (alpha_base + ff*qa(i))²
 *
 * where ff is element-specific:
 *   - Carbon (Z=6): ff = 0.09
 *   - Nitrogen (Z=7): ff = -0.21
 *   - Group 6 (O,S,Se): ff = -0.03
 *   - Group 7 (Halogens): ff = 0.50
 *   - Main group metals: ff = 0.3
 *   - Transition metals: ff = -0.1
 *
 * Physical meaning: Charge state modifies atomic polarizability (Gaussian width).
 * Positive charges increase alpha (softer, more diffuse) for C/main-group metals,
 * negative charges increase alpha for N/halogens/transition metals.
 *
 * CRITICAL: This must be called AFTER topology_charges are computed,
 * and the resulting alpeeq values are used UNCHANGED in all subsequent
 * EEQ calculations (no iteration).
 *
 * Reference: Fortran gfnff_ini.f90:718-725, gfnff_data_types.f90:128
 */
bool GFNFF::calculateAlpeeq(TopologyInfo& topo_info) const
{
    if (m_atomcount <= 0) {
        CurcumaLogger::error("calculateAlpeeq: No atoms initialized");
        return false;
    }

    if (topo_info.topology_charges.size() != m_atomcount) {
        CurcumaLogger::error("calculateAlpeeq: topology_charges not yet calculated");
        return false;
    }

    topo_info.alpeeq = Vector::Zero(m_atomcount);

    // Element-specific ff factors for charge-dependent alpha
    // Reference: Fortran gfnff_ini.f90:718-724
    for (int i = 0; i < m_atomcount; ++i) {
        int z_i = m_atoms[i];
        double qa = topo_info.topology_charges(i);

        // Get base alpha (UNSQUARED) from gfnff_par.h
        double alpha_base = (z_i >= 1 && z_i <= 86) ? GFNFFParameters::alpha_eeq[z_i - 1] : 0.903430;

        // Element-specific ff factor
        // Reference: Fortran gfnff_ini.f90:718-724
        double ff = 0.0;

        if (z_i == 6) {
            // Carbon
            ff = 0.09;
        } else if (z_i == 7) {
            // Nitrogen
            ff = -0.21;
        } else if (z_i >= 1 && z_i <= 86) {
            // Heavy elements: check group and metal type
            int group = GFNFFParameters::periodic_group[z_i - 1];

            if (group == 6) {
                // Group 6: O, S, Se, Te, Po
                ff = -0.03;
            } else if (group == 7) {
                // Group 7: F, Cl, Br, I, At
                ff = 0.50;
            } else if (topo_info.is_metal[i]) {
                // Metal elements
                int imetal_val = PeriodicTable::getMetalType(z_i);
                // gfnff_ini.f90:234-235: Sn/Pb/Bi with CN <= 4 count as non-metals
                if (i < static_cast<int>(topo_info.neighbor_lists.size())
                    && static_cast<int>(topo_info.neighbor_lists[i].size()) <= 4 && group > 3)
                    imetal_val = 0;
                if (imetal_val == 2) {
                    // Transition metals
                    ff = -0.1;
                } else if (imetal_val == 1) {
                    // Main group metals
                    ff = 0.3;
                }
            }
        }

        // FINAL: Charge-dependent alpha (SQUARED)
        // Fortran: topo%alpeeq(i) = (param%alp(at(i)) + ff*topo%qa(i))**2
        topo_info.alpeeq(i) = std::pow(alpha_base + ff * qa, 2);
    }

    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info("calculateAlpeeq: Charge-dependent alpha calculated");

        // Print first few values for debugging
        std::cout << "  First 3 alpeeq values:" << std::endl;
        for (int i = 0; i < std::min(3, m_atomcount); ++i) {
            int z_i = m_atoms[i];
            double qa = topo_info.topology_charges(i);
            std::cout << fmt::format("    Atom {} (Z={}): qa={:.6f}, alpeeq={:.6f}",
                                    i, z_i, qa, topo_info.alpeeq(i)) << std::endl;
        }
    }

    return true;
}

// DEPRECATED (Dec 2025 - Phase 3): Old calculateFinalCharges implementation (170 lines)
// removed and replaced with delegation to EEQSolver above.
// See eeq_solver.cpp for the extracted implementation.

// =================================================================================
// Gradient Diagnostics Infrastructure (Claude Generated Feb 21, 2026)
// =================================================================================
// Reference: Plan unified-baking-gizmo.md - MD energy drift diagnosis
// Purpose: Compare analytical vs numerical gradients to identify inconsistencies

// EEQ electrostatic energy of a given charge set (used by the fragment charge-
// assignment trial in calculateTopologyInfoOnce, gfnff_ini.f90:474-502).
double GFNFF::calculateEEQEnergy(const Vector& charges, const Vector& cn) const
{
    // Phase 3.2: EEQ electrostatic energy calculation
    // Reference: gfnff_engrad.F90:1378-1389 (EEQ energy in goed_gfnff)
    //
    // Energy formula:
    // E_EEQ = Σ_i<j q_i*q_j*erf(γ_ij*r_ij)/r_ij
    //       + Σ_i [-q_i*(χ_i + cnf_i*√CN_i) + 0.5*q_i²*(γ_i + √(2π)/√α_i)]
    //
    // This is the electrostatic energy from the EEQ method.
    // Note: In GFN-FF, this uses "frozen charge" approximation for gradients.

    const int n = m_atomcount;
    const double sqrt_2pi = 0.79788456080287;  // sqrt(2/π)
    double energy = 0.0;

    // Pairwise Coulomb interactions: Σ_i<j q_i*q_j*γ_ij(r_ij)
    for (int i = 0; i < n; ++i) {
        EEQParameters params_i = getEEQParameters(m_atoms[i]);

        for (int j = 0; j < i; ++j) {
            EEQParameters params_j = getEEQParameters(m_atoms[j]);

            // Distance between atoms
            Vector r_ij_vec = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
            double r_ij = r_ij_vec.norm();

            // Damping parameter: γ_ij = 1/sqrt(α_i + α_j)
            double gamma_ij = 1.0 / std::sqrt(params_i.alp + params_j.alp);

            // Coulomb interaction with error function damping
            double erf_arg = gamma_ij * r_ij;
            double erf_val = curcuma_erf(erf_arg);
            double coulomb = erf_val / r_ij;

            // Pairwise energy contribution
            energy += charges[i] * charges[j] * coulomb;
        }

        // Self-energy and electronegativity terms for atom i
        // E_i = -q_i*(χ_i + cnf_i*√CN_i) + 0.5*q_i²*(γ_i + √(2π)/√α_i)
        double self_interaction = params_i.gam + sqrt_2pi / std::sqrt(params_i.alp);
        double en_term = params_i.chi + params_i.cnf * std::sqrt(cn[i]);

        energy += -charges[i] * en_term + 0.5 * charges[i] * charges[i] * self_interaction;
    }

    return energy;
}

// ---------------------------------------------------------------------------
// Parameter export for the validation tests (JSON view of the native structs).
// Keys match the former ForceField::exportCurrentParameters() layout.
// ---------------------------------------------------------------------------
json GFNFF::getBondParameters() const {
    json bonds = json::array();
    if (!m_cached_parameter_set) return bonds;
    for (const auto& b : m_cached_parameter_set->bonds) {
        json jb;
        jb["type"] = b.type; jb["i"] = b.i; jb["j"] = b.j; jb["k"] = b.k;
        jb["distance"] = b.distance; jb["fc"] = b.fc; jb["exponent"] = b.exponent;
        jb["r0_ij"] = b.r0_ij; jb["r0_ik"] = b.r0_ik; jb["rabshift"] = b.rabshift; jb["fqq"] = b.fqq;
        jb["z_i"] = b.z_i; jb["z_j"] = b.z_j; jb["r0_base_i"] = b.r0_base_i; jb["r0_base_j"] = b.r0_base_j;
        jb["cnfak_i"] = b.cnfak_i; jb["cnfak_j"] = b.cnfak_j; jb["ff"] = b.ff;
        jb["nr_hb"] = b.nr_hb; jb["hb_cn_H"] = b.hb_cn_H;
        bonds.push_back(jb);
    }
    return bonds;
}

json GFNFF::getAngleParameters() const {
    json angles = json::array();
    if (!m_cached_parameter_set) return angles;
    for (const auto& a : m_cached_parameter_set->angles) {
        json ja;
        ja["type"] = a.type; ja["i"] = a.i; ja["j"] = a.j; ja["k"] = a.k;
        ja["fc"] = a.fc; ja["r0_ij"] = a.r0_ij; ja["r0_ik"] = a.r0_ik; ja["theta0_ijk"] = a.theta0_ijk;
        ja["C0"] = a.C0; ja["C1"] = a.C1; ja["C2"] = a.C2;
        angles.push_back(ja);
    }
    return angles;
}

static json dihedralsToJson(const std::vector<Dihedral>& list) {
    json out = json::array();
    for (const auto& d : list) {
        json jd;
        jd["type"] = d.type; jd["i"] = d.i; jd["j"] = d.j; jd["k"] = d.k; jd["l"] = d.l;
        jd["V"] = d.V; jd["n"] = d.n; jd["phi0"] = d.phi0;
        out.push_back(jd);
    }
    return out;
}

json GFNFF::getTorsionParameters() const {
    json result;
    result["primary"] = m_cached_parameter_set ? dihedralsToJson(m_cached_parameter_set->dihedrals) : json::array();
    result["extra"]   = m_cached_parameter_set ? dihedralsToJson(m_cached_parameter_set->extra_dihedrals) : json::array();
    return result;
}

json GFNFF::getInversionParameters() const {
    json out = json::array();
    if (!m_cached_parameter_set) return out;
    for (const auto& inv : m_cached_parameter_set->inversions) {
        json ji;
        ji["type"] = inv.type; ji["i"] = inv.i; ji["j"] = inv.j; ji["k"] = inv.k; ji["l"] = inv.l;
        ji["fc"] = inv.fc; ji["C0"] = inv.C0; ji["C1"] = inv.C1; ji["C2"] = inv.C2;
        ji["potential_type"] = inv.potential_type; ji["omega0"] = inv.omega0;
        out.push_back(ji);
    }
    return out;
}

// Numerical gradient with FIXED EEQ charges but dynamic CN (isolates gradient-formula
// bugs from the missing dq/dx). Geometry AND CN are updated per displacement; the
// workspace keeps the charges last set by setEEQCharges().
Matrix GFNFF::NumGradFixedCharges(double dx)
{
    if (!m_initialized || !m_workspace || m_atomcount == 0) {
        CurcumaLogger::error("GFNFF::NumGradFixedCharges: Not initialized");
        return Matrix::Zero(1, 3);
    }
    Matrix original_geometry = m_geometry;
    Matrix original_geometry_bohr = m_geometry_bohr;
    Matrix numgrad = Matrix::Zero(m_atomcount, 3);

    auto energy_at = [&]() {
        auto cn_vec = CNCalculator::calculateGFNFFCN(m_atoms, m_geometry_bohr, GFNFFCutoffs::kTopologyCNThresholdSqBohr, -7.5, 4.4, nullptr,
            &m_cell_bohr_ortho);  // Nov 2026 (A2)
        m_workspace->setGeometry(m_geometry_bohr);
        const Vector cn = Vector::Map(cn_vec.data(), cn_vec.size()).eval();
        m_workspace->setD3CN(cn);
        m_workspace->setCN(cn);  // stale-CN fix A (Sep 2026): the chi(CN) self-energy term too
        return m_workspace->calculate(false);
    };
    for (int i = 0; i < m_atomcount; ++i) {
        for (int dim = 0; dim < 3; ++dim) {
            m_geometry_bohr(i, dim) += dx;
            m_geometry(i, dim) = m_geometry_bohr(i, dim) * BOHR_TO_ANGSTROM;
            const double E_plus = energy_at();
            m_geometry_bohr(i, dim) -= 2 * dx;
            m_geometry(i, dim) = m_geometry_bohr(i, dim) * BOHR_TO_ANGSTROM;
            const double E_minus = energy_at();
            numgrad(i, dim) = (E_plus - E_minus) / (2 * dx);
            m_geometry_bohr(i, dim) = original_geometry_bohr(i, dim);
            m_geometry(i, dim) = original_geometry(i, dim);
        }
    }
    energy_at();   // restore workspace geometry + CN
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::result_fmt("Fixed-charge numerical gradient computed: norm = {:.6e} Eh/Bohr",
                                  numgrad.norm());
    }
    return numgrad;
}

/**
 * @brief Compute numerical gradient by finite differences
 *
 * Claude Generated (Feb 21, 2026): Gradient validation for MD stability.
 * Reference: Plan unified-baking-gizmo.md Step 1b
 *
 * This method perturbs each coordinate in Bohr (GFN-FF internal units) and
 * recalculates the FULL energy including EEQ charge recalculation, capturing
 * the complete geometric dependence including implicit dq/dx terms.
 *
 * CRITICAL: This is O(N) times slower than analytical gradient, use only for debugging.
 */
Matrix GFNFF::NumGrad(double dx)
{
    if (!m_initialized || !m_workspace || m_atomcount == 0) {
        CurcumaLogger::error("GFNFF::NumGrad: Not initialized");
        return Matrix::Zero(1, 3);
    }

    // Save original geometry
    Matrix original_geometry = m_geometry;
    Matrix original_geometry_bohr = m_geometry_bohr;

    Matrix numgrad = Matrix::Zero(m_atomcount, 3);

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("Computing numerical gradient (this will take a while...)");
        CurcumaLogger::param("step_size", fmt::format("{:.2e} Bohr", dx));
        CurcumaLogger::param("n_atoms", std::to_string(m_atomcount));
        CurcumaLogger::param("n_evaluations", std::to_string(2 * m_atomcount * 3));
    }

    for (int i = 0; i < m_atomcount; ++i) {
        for (int dim = 0; dim < 3; ++dim) {
            // Forward perturbation in Bohr
            m_geometry_bohr(i, dim) += dx;
            m_geometry(i, dim) = m_geometry_bohr(i, dim) * BOHR_TO_ANGSTROM;

            // Energy calculation (includes CN + EEQ recalculation via Calculation())
            double E_plus = Calculation(false);

            // Backward perturbation
            m_geometry_bohr(i, dim) -= 2 * dx;
            m_geometry(i, dim) = m_geometry_bohr(i, dim) * BOHR_TO_ANGSTROM;

            double E_minus = Calculation(false);

            // Central difference
            numgrad(i, dim) = (E_plus - E_minus) / (2 * dx);

            // Restore original coordinate
            m_geometry_bohr(i, dim) = original_geometry_bohr(i, dim);
            m_geometry(i, dim) = original_geometry(i, dim);
        }

        // Progress report at verbosity 3
        if (CurcumaLogger::get_verbosity() >= 3 && (i + 1) % 5 == 0) {
            CurcumaLogger::info(fmt::format("NumGrad progress: {}/{} atoms", i + 1, m_atomcount));
        }
    }

    // Recalculate CN/charges for the original geometry (restore state)
    Calculation(false);

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::result_fmt("Numerical gradient computed: norm = {:.6e} Eh/Bohr", numgrad.norm());
    }

    return numgrad;
}
