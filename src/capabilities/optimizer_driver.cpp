/*
 * <Optimizer Driver Implementation - Template Method Pattern>
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated (AI-written code, operator-owned)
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

#include "optimizer_driver.h"
#include "src/capabilities/hold_selection.h" // Claude Generated (Dec 2026)
#include "src/capabilities/optimisation/convergence_presets.h"
#include "src/tools/general.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace Optimization {

// Claude Generated - Helper function to convert Molecule geometry to flat Vector
Vector MoleculeToCoordinates(const Molecule& mol) {
    const auto& geom = mol.getGeometry();
    Vector coords(3 * mol.AtomCount());
    for (int i = 0; i < mol.AtomCount(); ++i) {
        coords.segment<3>(3 * i) = geom.row(i);
    }
    return coords;
}

// Claude Generated - Helper function to set Molecule geometry from flat Vector
void CoordinatesToMolecule(const Vector& coords, Molecule& mol) {
    int natoms = mol.AtomCount();
    if (coords.size() != 3 * natoms) {
        CurcumaLogger::error_fmt("CoordinatesToMolecule: coords size mismatch! coords.size()={}, expected={}",
            coords.size(), 3 * natoms);
        return;
    }

    Geometry geom(natoms, 3);
    for (int i = 0; i < natoms; ++i) {
        geom.row(i) = coords.segment<3>(3 * i);
    }
    mol.setGeometry(geom);
}

// Claude Generated - OptimizationContext implementation
bool OptimizationContext::isValid() const
{
    if (!energy_calculator)
        return false;
    if (energy_threshold <= 0)
        return false;
    if (rmsd_threshold <= 0)
        return false;
    if (gradient_threshold <= 0)
        return false;
    if (max_iterations <= 0)
        return false;
    if (threads <= 0)
        return false;
    return true;
}

std::string OptimizationContext::getValidationErrors() const
{
    std::vector<std::string> errors;

    if (!energy_calculator)
        errors.push_back("Energy calculator not set");
    if (energy_threshold <= 0)
        errors.push_back("Energy threshold must be positive");
    if (rmsd_threshold <= 0)
        errors.push_back("RMSD threshold must be positive");
    if (gradient_threshold <= 0)
        errors.push_back("Gradient threshold must be positive");
    if (max_iterations <= 0)
        errors.push_back("Max iterations must be positive");
    if (threads <= 0)
        errors.push_back("Thread count must be positive");

    std::string result;
    for (size_t i = 0; i < errors.size(); ++i) {
        if (i > 0)
            result += "; ";
        result += errors[i];
    }
    return result;
}

OptimizationContext OptimizationContext::fromJson(const json& config, EnergyCalculator* calc)
{
    OptimizationContext context;
    context.energy_calculator = calc;

    // Apply convergence preset as base layer; individual params below override it.
    // Values live in optimisation/convergence_presets.h -- one definition for all three call sites.
    if (config.contains("convergence_preset")) {
        Optimization::ConvergencePreset preset;
        if (Optimization::lookupConvergencePreset(config["convergence_preset"].get<std::string>(), preset)) {
            context.energy_threshold = preset.energy_threshold;
            context.rmsd_threshold = preset.rmsd_threshold;
            context.gradient_threshold = preset.gradient_threshold;
            context.max_iterations = preset.max_iterations;
            context.max_iterations_floor = preset.max_iterations;
            context.max_iterations_per_atom = preset.iterations_per_atom;
        }
    }

    // Load convergence criteria (Type-safe conversions; override preset if explicitly set)
    if (config.contains("energy_threshold"))
        context.energy_threshold = config["energy_threshold"].get<double>();
    if (config.contains("rmsd_threshold"))
        context.rmsd_threshold = config["rmsd_threshold"].get<double>();
    if (config.contains("gradient_threshold"))
        context.gradient_threshold = config["gradient_threshold"].get<double>();
    if (config.contains("max_iterations")) {
        context.max_iterations = config["max_iterations"].get<int>();
        context.max_iterations_per_atom = 0; // an explicit cap is used verbatim, never scaled
    }
    // The preset layer travels as data through the factory, so the size term arrives here too.
    if (config.contains("max_iterations_per_atom")) {
        context.max_iterations_per_atom = config["max_iterations_per_atom"].get<int>();
        context.max_iterations_floor = context.max_iterations;
    }
    if (config.contains("convergence_count"))
        context.convergence_count = config["convergence_count"].get<int>();

    // Load performance settings (Claude Nov 2025: Type-safe conversions)
    if (config.contains("threads"))
        context.threads = config["threads"].get<int>();
    if (config.contains("single_step_mode")) {
        // Handle both boolean and number (0/1) types
        if (config["single_step_mode"].is_boolean())
            context.single_step_mode = config["single_step_mode"].get<bool>();
        else if (config["single_step_mode"].is_number())
            context.single_step_mode = (config["single_step_mode"].get<int>() != 0);
    }
    if (config.contains("max_energy_rise"))
        context.max_energy_rise = config["max_energy_rise"].get<double>();
    if (config.contains("stall_steps") && config["stall_steps"].is_number())
        context.stall_steps = static_cast<int>(config["stall_steps"].get<double>());
    if (config.contains("stall_rmsd") && config["stall_rmsd"].is_number())
        context.stall_rmsd = config["stall_rmsd"].get<double>();

    // Claude Generated (Jul 2026): harmonic dihedral restraints (empty unless requested).
    context.restraints = Optimization::GeometryRestraints::fromJson(config);
    context.config_restraints = context.restraints; // Claude Generated (Dec 2026): see setHeldBonds()
    // Claude Generated (Dec 2026): held atoms / held bond lengths, resolved in InitializeOptimization().
    if (config.contains("hold_atoms") && config["hold_atoms"].is_string())
        context.hold_atoms_spec = config["hold_atoms"].get<std::string>();
    if (config.contains("hold_bonds") && config["hold_bonds"].is_string())
        context.hold_bonds_spec = config["hold_bonds"].get<std::string>();
    if (config.contains("hold_bond_force") && config["hold_bond_force"].is_number())
        context.hold_bond_force = config["hold_bond_force"].get<double>();
    // Claude Generated (Aug 2026): see OptimizationContext::reuse_calculator.
    if (config.contains("reuse_calculator"))
        context.reuse_calculator = config["reuse_calculator"].get<bool>();

    // Claude Generated (Feb 21, 2026): Numerical gradient option for debugging
    if (config.contains("numgrad"))
        context.use_numerical_gradient = config["numgrad"];
    if (config.contains("numerical_gradient_step"))
        context.numerical_gradient_step = config["numerical_gradient_step"];

    // Load output settings (Type-safe conversions)
    if (config.contains("write_trajectory")) {
        if (config["write_trajectory"].is_boolean())
            context.write_trajectory = config["write_trajectory"].get<bool>();
        else if (config["write_trajectory"].is_number())
            context.write_trajectory = (config["write_trajectory"].get<int>() != 0);
    }

    // Claude Generated (Nov 2026): file name of the .trj.xyz written when write_trajectory is on.
    // -opt passes it through outputPath(); without it no trajectory file is written.
    if (config.contains("trajectory_file") && config["trajectory_file"].is_string())
        context.trajectory_filename = config["trajectory_file"].get<std::string>();

    // Handle both legacy verbose and new verbosity parameters for backward compatibility
    if (config.contains("verbosity")) {
        context.verbosity = config["verbosity"].get<int>();
        if (context.verbosity < 0 || context.verbosity > 4)
            context.verbosity = 1;
    } else if (config.contains("verbose")) {
        if (config["verbose"].is_boolean())
            context.verbosity = config["verbose"].get<bool>() ? 3 : 1;
        else if (config["verbose"].is_number())
            context.verbosity = (config["verbose"].get<int>() != 0) ? 3 : 1;
    }

    if (config.contains("print_output")) {
        if (config["print_output"].is_boolean())
            context.print_output = config["print_output"].get<bool>();
        else if (config["print_output"].is_number())
            context.print_output = (config["print_output"].get<int>() != 0);
    }

    // Load molecular properties (Claude Nov 2025: Type-safe conversions)
    if (config.contains("charge"))
        context.charge = config["charge"].get<int>();
    if (config.contains("spin"))
        context.spin = config["spin"].get<int>();

    return context;
}

// Claude Generated - OptimizerDriver implementation
OptimizerDriver::OptimizerDriver()
{
    m_configuration = OptimizerInterfaceJson;
}

bool OptimizerDriver::InitializeOptimization(const Molecule& molecule)
{
    m_molecule = molecule;
    return InitializeOptimization(&m_molecule);
}

bool OptimizerDriver::InitializeOptimization(const Molecule* molecule)
{
    if (!molecule) {
        CurcumaLogger::error("Cannot initialize optimization with null molecule");
        return false;
    }

    m_molecule = *molecule;
    m_eval_cache_valid = false;   // new molecule / calculator setup below

    // Claude Generated (Aug 2026): size-scaled step cap, recomputed for every molecule (the driver
    // can be reused for a different one). See convergence_presets.h for the measurements behind it.
    if (m_context.max_iterations_per_atom > 0) {
        const Optimization::ConvergencePreset scale { 0.0, 0.0, 0.0,
            m_context.max_iterations_floor, m_context.max_iterations_per_atom };
        const int scaled = Optimization::scaledMaxIterations(scale, m_molecule.AtomCount());
        if (scaled != m_context.max_iterations && m_context.verbosity >= 2)
            CurcumaLogger::info_fmt("Step cap scaled to {} for {} atoms ({} per atom, floor {})",
                scaled, m_molecule.AtomCount(), m_context.max_iterations_per_atom,
                m_context.max_iterations_floor);
        m_context.max_iterations = scaled;
    }

    // Validate context
    if (!m_context.isValid()) {
        CurcumaLogger::error_fmt("Invalid optimization context: {}", m_context.getValidationErrors());
        return false;
    }

    // Setup energy calculator
    if (!m_context.energy_calculator) {
        CurcumaLogger::error("Energy calculator not configured");
        return false;
    }

    // Claude Generated (Dec 2026): held atoms and held bond lengths (once per context: a restarted
    // optimisation keeps the targets of the first start, not the stretched geometry of a later one).
    if (!m_context.hold_resolved) {
        std::string error;
        const std::vector<int> held = HoldSelection::resolveAtoms(m_molecule, m_context.hold_atoms_spec, &error);
        if (!error.empty()) {
            CurcumaLogger::error(error);
            return false;
        }
        const auto bonds = HoldSelection::parseBonds(m_context.hold_bonds_spec, m_molecule.AtomCount(), &error);
        if (!error.empty()) {
            CurcumaLogger::error(error);
            return false;
        }
        if (!held.empty()) {
            if (m_context.atom_constraints.size() != static_cast<std::size_t>(m_molecule.AtomCount()))
                m_context.atom_constraints.assign(m_molecule.AtomCount(), 1);
            for (int a : held)
                m_context.atom_constraints[a] = 0;
            m_context.use_constraints = true;
        }
        for (const auto& b : bonds) {
            Optimization::DistanceRestraint r;
            r.i = b.first;
            r.j = b.second;
            r.target = (m_molecule.Atom(b.first).second - m_molecule.Atom(b.second).second).norm();
            r.force = m_context.hold_bond_force;
            m_context.restraints.add(r);
            m_context.hold_springs.push_back(r);
        }
        if (!held.empty() || !bonds.empty())
            CurcumaLogger::info_fmt("Holding {} atom(s) (gradient zeroed) and {} bond length(s) (k = {} Eh/A^2)",
                held.size(), bonds.size(), m_context.hold_bond_force);
        m_context.hold_resolved = true;
    }

    // Initialize energy calculator with molecule (Claude Apr 2026: Required for first call)
    // updateGeometry() only updates coordinates, but the calculator needs full initialization.
    // Claude Generated (Aug 2026): a caller that optimises many geometries of the same molecule
    // through one shared calculator can skip the re-initialisation (see reuse_calculator).
    if (m_context.reuse_calculator)
        m_context.energy_calculator->updateGeometry(m_molecule.getGeometry());
    else
        m_context.energy_calculator->setMolecule(m_molecule.getMolInfo());

    // Setup RMSD driver for convergence checking
    json rmsd_config = {
        { "reorder", false },
        { "check", false },
        { "heavy", false },
        { "silent", true },
        { "threads", 1 }
    };
    m_context.rmsd_driver = std::make_unique<RMSDDriver>(rmsd_config);

    // Initialize trajectory
    m_trajectory.clear();
    m_energy_trajectory.clear();
    m_current_iteration = 0;
    m_converged = false;

    // Calculate initial energy and gradient
    Vector coordinates = MoleculeToCoordinates(m_molecule);
    if (!evaluateEnergyAndGradient(coordinates, m_current_energy, m_current_gradient)) {
        CurcumaLogger::error("Failed to calculate initial energy and gradient");
        return false;
    }

    m_initial_energy = m_current_energy;
    updateTrajectory(m_molecule, m_current_energy);

    // Method-specific initialization
    if (!InitializeOptimizerInternal()) {
        CurcumaLogger::error("Method-specific initialization failed");
        return false;
    }

    CurcumaLogger::success_fmt("Optimization initialized with {} method", getName());
    CurcumaLogger::energy_abs(m_initial_energy, "Initial energy");
    CurcumaLogger::param("Initial gradient norm", fmt::format("{:.6e} Eh/Bohr", m_current_gradient.norm()));

    return true;
}

bool OptimizerDriver::ReinitializeKeepCalculator(const Molecule& molecule)
{
    // Claude Generated 2026 - Re-init solver state for the SAME system without
    // rebuilding the energy calculator. Mirrors InitializeOptimization(const
    // Molecule*) but deliberately OMITS energy_calculator->setMolecule(), so the
    // existing force-field parameters/topology are kept and only the coordinates
    // move (evaluateEnergyAndGradient uses updateGeometry()). Keeps interactive
    // grab restarts cheap and crash-free even when the geometry is badly distorted.
    m_molecule = molecule;
    m_eval_cache_valid = false;

    if (!m_context.isValid()) {
        CurcumaLogger::error_fmt("Invalid optimization context: {}", m_context.getValidationErrors());
        return false;
    }
    if (!m_context.energy_calculator) {
        CurcumaLogger::error("Energy calculator not configured");
        return false;
    }
    // NOTE: no energy_calculator->setMolecule() — keep existing FF parameters/topology.

    json rmsd_config = {
        { "reorder", false },
        { "check", false },
        { "heavy", false },
        { "silent", true },
        { "threads", 1 }
    };
    m_context.rmsd_driver = std::make_unique<RMSDDriver>(rmsd_config);

    m_trajectory.clear();
    m_energy_trajectory.clear();
    m_current_iteration = 0;
    m_converged = false;

    Vector coordinates = MoleculeToCoordinates(m_molecule);
    if (!evaluateEnergyAndGradient(coordinates, m_current_energy, m_current_gradient)) {
        CurcumaLogger::error("Failed to calculate initial energy and gradient (keep-calculator reinit)");
        return false;
    }
    m_initial_energy = m_current_energy;
    updateTrajectory(m_molecule, m_current_energy);

    if (!InitializeOptimizerInternal()) {
        CurcumaLogger::error("Method-specific initialization failed (keep-calculator reinit)");
        return false;
    }
    return true;
}

bool OptimizerDriver::InitializeOptimization(const double* coordinates, int atom_count)
{
    // Create molecule from coordinate array
    Molecule mol(atom_count, 0);
    for (int i = 0; i < atom_count; ++i) {
        int element = 6; // Default to carbon - should be provided in real implementation
        Position position(coordinates[3 * i], coordinates[3 * i + 1], coordinates[3 * i + 2]);
        mol.addPair({ element, position });
    }

    return InitializeOptimization(mol);
}

bool OptimizerDriver::UpdateGeometry(const Molecule& molecule)
{
    m_molecule = molecule;
    Vector coordinates = MoleculeToCoordinates(m_molecule);
    return evaluateEnergyAndGradient(coordinates, m_current_energy, m_current_gradient);
}

bool OptimizerDriver::UpdateGeometry(const double* coordinates)
{
    // Update molecule coordinates via CoordinatesToMolecule helper
    Vector coords_vec = Vector::Map(coordinates, 3 * m_molecule.AtomCount());
    CoordinatesToMolecule(coords_vec, m_molecule);

    return evaluateEnergyAndGradient(Vector::Map(coordinates, 3 * m_molecule.AtomCount()),
        m_current_energy, m_current_gradient);
}

OptimizationResult OptimizerDriver::Optimize(bool write_trajectory, int verbosity)
{
    // Optimizer controls its own verbosity level independently.
    // Save+restore global CurcumaLogger level so EnergyCalculator output
    // is also suppressed during silent optimization (verbosity 0).
    if (verbosity < 0 || verbosity > 4) {
        verbosity = 1;
    }

    int saved_global_verbosity = CurcumaLogger::get_verbosity();

    // Claude Generated (Jun 2026): RAII guard so the global CurcumaLogger verbosity is
    // restored on EVERY exit path (early return, break-to-end, exception, future edits).
    // Previously a suppressed optimisation (verbosity 0) could leak its level into the
    // caller — e.g. ConfSearch lost all per-cycle logging after its first optimisation.
    // The explicit restore before final reporting (below) stays, so the optimiser's own
    // summary prints at the user's level; this guard only covers paths that miss it.
    struct VerbosityGuard {
        int level;
        ~VerbosityGuard() { CurcumaLogger::set_verbosity(level); }
    } verbosity_guard{ saved_global_verbosity };

    // Print convergence criteria at start (before suppressing global verbosity)
    if (verbosity >= 2) {
        std::string preset = m_configuration.value("convergence_preset", "normal");
        fmt::print("Convergence criteria: preset={}\n", preset);
        fmt::print("  energy_threshold={:.2e} kJ/mol, rmsd_threshold={:.2e} A, gradient_threshold={:.2e} Eh/Bohr, max_iterations={}\n",
            m_context.energy_threshold, m_context.rmsd_threshold, m_context.gradient_threshold, m_context.max_iterations);
        fmt::print("  convergence_count={} (1=energy, 2=RMSD, 4=gradient, 7=all)\n",
            m_context.convergence_count);
    }

    // At verbosity >= 2 (explicitly requested), allow GFN-FF and other energy methods
    // to print their per-step diagnostic output (timing, decomposition, parameter tables).
    // At verbosity <= 1 (default), suppress energy method output during the optimization
    // loop to avoid per-evaluation spam — the optimizer prints its own progress table.
    CurcumaLogger::set_verbosity(verbosity >= 2 ? verbosity : 0);
    m_context.write_trajectory = write_trajectory;
    m_context.verbosity = verbosity;
    m_convergence_reason.clear();  // reported as the non-convergence reason below (Sep 2026)

    m_start_time = std::chrono::high_resolution_clock::now();

    // Optimizer progress table is output via fmt::print with local verbosity check,
    // independent of the global CurcumaLogger level.
    if (verbosity >= 1) {
        fmt::print("\n{0: ^{1}} {2: ^{1}} {3: ^{1}} {4: ^{1}} {5: ^{1}} {6: ^{1}}\n", "Step", 15, "Current Energy", "Energy Change", "RMSD Change", "Gradient Norm", "time");
        fmt::print("{0: ^{1}} {2: ^{1}} {3: ^{1}} {4: ^{1}} {5: ^{1}} {6: ^{1}}\n", " ", 15, "[Eh]", "[kJ/mol]", "[A]", "[Eh/Bohr]", "[s]");
    }

    // Last accepted structure: for the RMSD between consecutive steps, and what every abort
    // returns. Claude Generated (Sep 2026): the abort paths below used to return a result with
    // NO molecule, so a GFN-FF optimisation of a 6200-atom cluster that ran 2015 steps and then
    // hit "Energy rise exceeded" left nothing behind. m_molecule cannot be used for this - the
    // LBFGSpp path writes the step under evaluation into it before the energy-rise check - so the
    // state is taken from previous_molecule / m_current_energy / m_current_gradient, which only
    // change once a step has been accepted.
    Molecule previous_molecule = m_molecule;
    auto failed_with_last = [&](const std::string& why) {
        OptimizationResult r = OptimizationResult::failed_result(why);
        Molecule last = previous_molecule;
        last.setEnergy(m_current_energy);
        r.final_molecule = last;
        r.final_energy = m_current_energy;
        r.final_gradient = m_current_gradient;
        r.final_gradient_norm = m_current_gradient.norm();
        r.final_energy_change = (m_current_energy - m_initial_energy) * CURCUMA_EH_TO_KJMOL;
        r.iterations_performed = std::max(0, m_current_iteration - 1);
        return r;
    };

    try {
        auto step_start_time = std::chrono::high_resolution_clock::now(); // For per-step timing

        // Track last step metrics for convergence reporting
        double energy_change_kjmol = 0.0;
        double rmsd_change = 0.0;
        double gradient_norm = 0.0;
        int stalled_steps = 0;  // consecutive steps below stall_rmsd (stall detection)

        // Main optimization loop (Template Method Pattern)
        for (m_current_iteration = 1; m_current_iteration <= m_context.max_iterations; ++m_current_iteration) {

            // Calculate optimization step (method-specific)
            Vector current_coords = MoleculeToCoordinates(m_molecule);
            Vector step = CalculateOptimizationStep(current_coords, m_current_gradient);

            if (step.norm() == 0) {
                // A zero step means the optimiser cannot make further progress (LBFGSpp line
                // search below min_step, native optimiser error). Claude Generated (Sep 2026): it
                // used to count as convergence whenever CheckMethodSpecificConvergence() agreed -
                // which LBFGSpp set from the line-search failure itself and the native adapter
                // always returns - so a 240-atom cluster "converged" at |g| = 1.9e-3 and the
                // 6200-atom mixture2 at 0.228 against a threshold of 5e-4. Now the driver's own
                // criteria decide; otherwise the run ends as NOT converged (the last structure is
                // still returned and written).
                const double gnorm_now = m_current_gradient.norm();
                if (CheckMethodSpecificConvergence()
                    && checkConvergence(energy_change_kjmol, rmsd_change, gnorm_now)) {
                    m_converged = true;
                    m_convergence_reason = "Optimizer reports convergence (zero step)";
                } else {
                    m_convergence_reason = fmt::format(
                        "Optimizer could not make further progress (zero step), convergence criteria not met: {}",
                        formatConvergenceReport(energy_change_kjmol, rmsd_change, gnorm_now));
                }
                break;
            }

            // Apply step and evaluate new energy/gradient
            Vector new_coords = current_coords + step;
            double new_energy;
            Vector new_gradient;

            // If subclass already evaluated energy during step (e.g. LBFGSpp SingleStep),
            // use the pre-computed values instead of redundant re-evaluation
            if (m_context.step_evaluated_energy) {
                new_energy = m_context.step_energy;
                new_gradient = m_context.step_gradient;
                m_context.step_evaluated_energy = false; // reset for next iteration
                // Still need to update molecule geometry
                CoordinatesToMolecule(new_coords, m_molecule);
            } else if (!evaluateEnergyAndGradient(new_coords, new_energy, new_gradient)) {
                CurcumaLogger::set_verbosity(saved_global_verbosity);
                CurcumaLogger::error_fmt("Energy evaluation failed at iteration {}", m_current_iteration);
                return failed_with_last("Energy evaluation failed during optimization");
            }

            // Claude Generated (Jul 2026): a NaN slips through EVERY numeric guard below, because
            // every comparison with NaN is false -- the energy-rise limit does not fire, the
            // convergence tests do not fire, and the loop grinds on re-evaluating a geometry that
            // has already diverged (observed: 20 line-search evaluations per step, all NaN). Stop
            // here instead, and stop before the diverged coordinates are written into m_molecule.
            if (!std::isfinite(new_energy) || !new_coords.allFinite()) {
                CurcumaLogger::set_verbosity(saved_global_verbosity);
                CurcumaLogger::warn_fmt("Optimisation diverged at iteration {} (non-finite energy or coordinates) "
                                        "-- keeping the last valid geometry",
                    m_current_iteration);
                break; // the accepted coordinates/energy from the previous iteration stay in place
            }

            // Check for energy rise limit
            energy_change_kjmol = (new_energy - m_current_energy) * CURCUMA_EH_TO_KJMOL;
            if (energy_change_kjmol > m_context.max_energy_rise) {
                CurcumaLogger::set_verbosity(saved_global_verbosity);
                CurcumaLogger::warn_fmt("Energy rise ({:.2f} kJ/mol) exceeds limit ({:.1f} kJ/mol)",
                    energy_change_kjmol, m_context.max_energy_rise);
                return failed_with_last("Energy rise exceeded maximum allowed");
            }

            // Update molecule geometry
            CoordinatesToMolecule(new_coords, m_molecule);

            // Calculate RMSD change between consecutive steps
            rmsd_change = calculateRMSD(m_molecule, previous_molecule);
            previous_molecule = m_molecule;

            // Update state (method-specific)
            UpdateOptimizerState(new_coords, new_gradient, new_energy);

            // Update common state
            m_current_energy = new_energy;
            m_current_gradient = new_gradient;
            // Claude Generated (Jul 2026): remember the geometry this energy belongs to. The LBFGSpp
            // objective functor writes every LINE-SEARCH TRIAL point into m_molecule
            // (LBFGSppObjectiveFunction::operator() -> CoordinatesToMolecule(x, *m_molecule)), so
            // after a step that ends the loop (zero step / exhausted line search) m_molecule holds a
            // trial geometry while m_current_energy is the last ACCEPTED one. Writing that pair out
            // produced structures whose stored energy did not belong to their coordinates -- measured
            // on a penta-alanine snapshot: file said -9.168083 Eh, the written geometry is worth
            // -8.668213 Eh (1312 kJ/mol), and it poisoned the whole ConfSearch energy ranking.
            m_accepted_coordinates = new_coords;

            // Claude Generated 2026 - External-force bias (interactive mouse grab)
            // is NOT applied here: every optimizer pre-evaluates its own gradient
            // (LBFGSpp objective, native LBFGS::getEnergyGradient, ANCOpt internal
            // transform) and never reads m_current_gradient for its step, so a
            // bias added here is inert. The bias is injected directly at each
            // optimizer's Cartesian-gradient evaluation site instead. The bias
            // persists (set by setExternalForces, zeroed by clearExternalForces)
            // so it survives the multiple gradient evaluations of a line search.
            gradient_norm = new_gradient.norm();
            if (m_context.write_trajectory)
                updateTrajectory(m_molecule, new_energy);

            // Log progress - table row every iteration
            if (verbosity >= 1) {
                auto now = std::chrono::high_resolution_clock::now();
                double step_time = std::chrono::duration_cast<std::chrono::milliseconds>(now - step_start_time).count() / 1000.0;
                step_start_time = now;
                logOptimizationStep(m_current_iteration, new_energy, energy_change_kjmol,
                    rmsd_change, gradient_norm, step_time);
            }

            // Per-step notification: interactive visualization, early stopping
            if (m_step_callback && !m_step_callback(m_current_iteration, m_molecule, m_current_energy)) {
                m_convergence_reason = "Stopped by step observer";
                break;
            }

            // Check convergence
            if (checkConvergence(energy_change_kjmol, rmsd_change, gradient_norm) && CheckMethodSpecificConvergence()) {
                m_converged = true;
                m_convergence_reason = "All convergence criteria satisfied";
                break;
            }

            // Stall detection. Claude Generated (Sep 2026): the native L-BFGS backtracking
            // search halves the step up to 30 times and then takes the ~1e-9 step anyway without
            // flagging an error, and its history is not reset, so the same failing direction
            // repeats. A GFN-FF optimisation of mixture2 (6200 atoms) sat like that from step
            // 4744 to the 5000-step limit, 48 s per step, geometry and energy frozen, |grad| 0.105.
            // A step that does not move the geometry is not progress, whatever the optimiser says.
            if (m_context.stall_steps > 0) {
                stalled_steps = (rmsd_change < m_context.stall_rmsd) ? stalled_steps + 1 : 0;
                if (stalled_steps >= m_context.stall_steps) {
                    m_convergence_reason = fmt::format(
                        "No progress: the geometry moved less than {:.1e} A in each of the last {} steps, "
                        "convergence criteria not met: {}",
                        m_context.stall_rmsd, stalled_steps,
                        formatConvergenceReport(energy_change_kjmol, rmsd_change, gradient_norm));
                    break;
                }
            }

            // Single step mode (for debugging/testing)
            if (m_context.single_step_mode) {
                CurcumaLogger::info("Single step mode - stopping after one iteration");
                break;
            }
        }

        // Finalize optimization (method-specific)
        FinalizeOptimizationInternal();

        m_end_time = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(m_end_time - m_start_time);
        double optimization_time = duration.count() / 1000.0;

        // Restore global verbosity before final reporting
        CurcumaLogger::set_verbosity(saved_global_verbosity);

        // Build convergence report from last step metrics.
        // Claude Generated (Nov 2026), display only: the loop-local gradient_norm is set only
        // after an accepted step, so a run that stopped before one (zero step / line search
        // below min_step at iteration 1, non-finite first step) printed "gradient_norm=0 [OK]".
        // Report the norm at the last accepted structure (the input if none was accepted) -
        // the same value as result.final_gradient_norm - and say whether the run converged.
        std::string convergence_report = fmt::format("status={}: {}",
            m_converged ? "CONVERGED" : "NOT CONVERGED",
            formatConvergenceReport(energy_change_kjmol, rmsd_change, m_current_gradient.norm()));

        // Final reporting — only at verbosity >= 2 to avoid spam in batch optimizations
        if (verbosity >= 2) {
            fmt::print("Optimization {} after {} iterations. Final energy = {:.8f} Eh\n",
                m_converged ? "converged" : "did not converge",
                m_current_iteration, m_current_energy);
            fmt::print("  Energy change = {:.6f} kJ/mol\n",
                (m_current_energy - m_initial_energy) * CURCUMA_EH_TO_KJMOL);
            fmt::print("  {}\n", convergence_report);

            if (m_context.write_trajectory && !m_context.trajectory_filename.empty()) {
                fmt::print("  Trajectory written: {}\n", m_context.trajectory_filename);
            }
        }

        // Colored bonus output via CurcumaLogger (only if global verbosity allows)
        if (verbosity >= 1) {
            if (m_converged) {
                CurcumaLogger::success_fmt("Optimization converged after {} iterations", m_current_iteration);
            } else {
                if (!m_convergence_reason.empty())
                    CurcumaLogger::warn_fmt("Optimization did not converge: {}", m_convergence_reason);
                else
                    CurcumaLogger::warn_fmt("Optimization did not converge within {} iterations", m_context.max_iterations);
            }
            CurcumaLogger::energy_abs(m_current_energy, "Final energy");
            CurcumaLogger::energy_rel(m_current_energy - m_initial_energy, "Energy change");
        }

        if (m_context.write_trajectory && !m_context.trajectory_filename.empty()) {
            // Write trajectory file
            std::ofstream trj_file(m_context.trajectory_filename);
            for (const auto& mol : m_trajectory) {
                trj_file << mol.XYZString();
            }
        }

        // Restore the geometry belonging to m_current_energy before anything is reported or written
        // (see m_accepted_coordinates above).
        if (m_accepted_coordinates.size() == 3 * m_molecule.AtomCount())
            CoordinatesToMolecule(m_accepted_coordinates, m_molecule);

        // Create result
        m_molecule.setEnergy(m_current_energy);
        OptimizationResult result = OptimizationResult::success_result(
            m_molecule, m_current_energy, m_current_iteration, optimization_time);
        result.success = m_converged;
        result.final_gradient = m_current_gradient;
        result.final_energy_change = (m_current_energy - m_initial_energy) * CURCUMA_EH_TO_KJMOL;
        result.final_gradient_norm = m_current_gradient.norm();
        result.convergence_report = convergence_report;
        if (m_context.write_trajectory)
            result.trajectory_filename = m_context.trajectory_filename;
        result.trajectory = std::move(m_trajectory);
        result.energy_trajectory = std::move(m_energy_trajectory);
        m_trajectory.clear();
        m_energy_trajectory.clear();

        if (!m_converged) {
            result.error_message = m_convergence_reason.empty()
                ? fmt::format("Did not converge within {} iterations", m_context.max_iterations)
                : m_convergence_reason;
        }

        return result;

    } catch (const std::exception& e) {
        CurcumaLogger::set_verbosity(saved_global_verbosity);
        CurcumaLogger::error_fmt("Optimization failed with exception: {}", e.what());
        return failed_with_last(e.what());
    }
}

// Claude Generated - Helper method implementations
bool OptimizerDriver::evaluateEnergyAndGradient(const Vector& coordinates, double& energy, Vector& gradient)
{
    try {
        CoordinatesToMolecule(coordinates, m_molecule);
        // Claude Generated (Sep 2026): same geometry as the last evaluation -> reuse it (see
        // m_eval_cache_valid). Exact comparison on purpose: any change re-evaluates.
        if (m_eval_cache_valid && !m_context.use_numerical_gradient
            && m_eval_cache_coords.size() == coordinates.size()
            && (m_eval_cache_coords.array() == coordinates.array()).all()) {
            energy = m_eval_cache_energy;
            gradient = m_eval_cache_gradient;
            return true;
        }
        // Claude Generated (Mar 2026): Use updateGeometry instead of setMolecule to avoid
        // full GFN-FF re-initialization (topology/charges/parameters) on every step.
        // setMolecule() triggers expensive InitialiseMolecule() which can return 0.0 energy.
        // updateGeometry() only updates Bohr coordinates — correct for optimization iterations.
        m_context.energy_calculator->updateGeometry(m_molecule.getGeometry());

        // Claude Generated (Feb 21, 2026): Support for numerical gradient mode
        // When use_numerical_gradient is true, use finite difference gradient instead of analytical
        if (m_context.use_numerical_gradient) {
            // Calculate energy without analytical gradient (faster)
            energy = m_context.energy_calculator->CalculateEnergy(false);
            if (m_context.energy_calculator->Error()) {
                // Fail-loud (D-2/A1, Claude Generated): a method error (e.g. SCF/eigensolver
                // breakdown, EEQ fallback, unsupported element) must abort the optimisation
                // instead of letting it "converge" on a bogus E=0 / zero gradient.
                CurcumaLogger::error("Optimisation aborted: " + m_context.energy_calculator->ErrorMessage());
                return false;
            }
            if (std::isnan(energy) || std::isinf(energy)) {
                return false;
            }

            // Get numerical gradient via finite differences
            Geometry grad_geom = m_context.energy_calculator->NumGrad();
            gradient = Vector::Map(grad_geom.data(), grad_geom.size());

            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info("Using numerical gradient (debugging mode)");
                CurcumaLogger::param("gradient_norm", fmt::format("{:.6e} Eh/Bohr", gradient.norm()));
            }
        } else {
            // Normal mode: calculate energy with analytical gradient
            energy = m_context.energy_calculator->CalculateEnergy(true);
            if (m_context.energy_calculator->Error()) {
                // Fail-loud (D-2/A1, Claude Generated): see numerical branch above.
                CurcumaLogger::error("Optimisation aborted: " + m_context.energy_calculator->ErrorMessage());
                return false;
            }
            if (std::isnan(energy) || std::isinf(energy)) {
                CurcumaLogger::error_fmt(
                    "evaluateEnergyAndGradient: energy is NaN/Inf ({:.6e})", energy);
                return false;
            }

            Geometry grad_geom = m_context.energy_calculator->Gradient();
            gradient = Vector::Map(grad_geom.data(), grad_geom.size());

            // Apr 2026 NaN trap: report first NaN component (atom/axis) so the
            // upstream diagnostic in GFN-FF can correlate with a specific atom.
            if (!gradient.allFinite()) {
                int first_bad = -1;
                for (int i = 0; i < gradient.size(); ++i) {
                    if (!std::isfinite(gradient(i))) { first_bad = i; break; }
                }
                CurcumaLogger::error_fmt(
                    "evaluateEnergyAndGradient: gradient has NaN/Inf (component={}, atom={}, axis={}; energy={:.6e})",
                    first_bad, first_bad / 3, first_bad % 3, energy);
                return false;
            }
        }

        // Claude Generated (Jul 2026): harmonic dihedral restraints. Added BEFORE the atom
        // constraints so a frozen atom stays frozen even if a restraint pulls on it, and added to
        // the ENERGY as well -- a line search accepts a step by the returned energy, so a
        // gradient-only bias would be fought rather than followed.
        if (!m_context.restraints.empty())
            energy += m_context.restraints.apply(m_molecule.getGeometry(), gradient);

        // Apply constraints if specified
        if (m_context.use_constraints && !m_context.atom_constraints.empty()) {
            for (int i = 0; i < m_molecule.AtomCount(); ++i) {
                if (i < m_context.atom_constraints.size() && m_context.atom_constraints[i] == 0) {
                    gradient[3 * i] = 0.0;
                    gradient[3 * i + 1] = 0.0;
                    gradient[3 * i + 2] = 0.0;
                }
            }
        }

        m_eval_cache_coords = coordinates;
        m_eval_cache_energy = energy;
        m_eval_cache_gradient = gradient;
        m_eval_cache_valid = true;
        return true;

    } catch (const std::exception& e) {
        m_eval_cache_valid = false;
        CurcumaLogger::error_fmt("Energy/gradient evaluation failed: {}", e.what());
        return false;
    }
}

bool OptimizerDriver::checkConvergence(double energy_change, double rmsd_change, double gradient_norm) const
{
    int convergence_flags = 0;

    // Energy convergence (bit 0)
    if (std::abs(energy_change) < m_context.energy_threshold) {
        convergence_flags |= 1;
    }

    // RMSD convergence (bit 1)
    if (rmsd_change < m_context.rmsd_threshold) {
        convergence_flags |= 2;
    }

    // Gradient convergence (bit 2)
    if (gradient_norm < m_context.gradient_threshold) {
        convergence_flags |= 4;
    }

    // Check if required convergence criteria are met
    return (convergence_flags & m_context.convergence_count) == m_context.convergence_count;
}

// Claude Generated (May 2026): Detailed convergence report for diagnostics
std::string OptimizerDriver::formatConvergenceReport(double energy_change, double rmsd_change, double gradient_norm) const
{
    bool energy_ok = std::abs(energy_change) < m_context.energy_threshold;
    bool rmsd_ok = rmsd_change < m_context.rmsd_threshold;
    bool grad_ok = gradient_norm < m_context.gradient_threshold;

    bool energy_required = (m_context.convergence_count & 1) != 0;
    bool rmsd_required = (m_context.convergence_count & 2) != 0;
    bool grad_required = (m_context.convergence_count & 4) != 0;

    std::string report = fmt::format(
        "energy_change={:.6f} kJ/mol (thresh {:.6f}) [{}]{}, "
        "rmsd_change={:.6f} A (thresh {:.6f}) [{}]{}, "
        "gradient_norm={:.6e} Eh/Bohr (thresh {:.6e}) [{}]{}",
        energy_change, m_context.energy_threshold,
        energy_ok ? "OK" : "FAIL",
        energy_required ? "" : "(optional)",
        rmsd_change, m_context.rmsd_threshold,
        rmsd_ok ? "OK" : "FAIL",
        rmsd_required ? "" : "(optional)",
        gradient_norm, m_context.gradient_threshold,
        grad_ok ? "OK" : "FAIL",
        grad_required ? "" : "(optional)");

    return report;
}

void OptimizerDriver::updateTrajectory(const Molecule& new_structure, double energy)
{
    m_trajectory.push_back(new_structure);
    m_energy_trajectory.push_back(energy);
}

// Claude Generated (Apr 2026): Table-formatted progress output matching legacy CurcumaOpt style
void OptimizerDriver::logOptimizationStep(int iteration, double energy, double energy_change,
    double rmsd_change, double gradient_norm, double elapsed_time) const
{
    fmt::print("{1: ^{0}} {2: ^{0}f} {3: ^{0}f} {4: ^{0}f} {5: ^{0}f} {6: ^{0}f}\n",
        15, iteration, energy, energy_change, rmsd_change, gradient_norm, elapsed_time);
}

double OptimizerDriver::calculateRMSD(const Molecule& mol1, const Molecule& mol2) const
{
    // Claude Generated (May 2026): Fast path for large systems.
    // RMSDDriver::start() rebuilds fragment topology + does Kabsch alignment every
    // call. For mixture.xyz (6200 atoms, 1400 fragments) that costs ~17 s/step,
    // dwarfing the 1.5 s GPU energy call. LBFGS coordinate updates do not introduce
    // global rotation/translation between successive iterations, so the unaligned
    // coordinate-diff RMSD is the physically correct convergence criterion.
    const int natoms = mol1.AtomCount();
    if (natoms >= 500 && natoms == mol2.AtomCount()) {
        const Matrix& g1 = mol1.getGeometry();
        const Matrix& g2 = mol2.getGeometry();
        if (g1.rows() == natoms && g2.rows() == natoms) {
            double sq = (g1 - g2).squaredNorm();
            return std::sqrt(sq / natoms);
        }
    }

    if (!m_context.rmsd_driver)
        return 0.0;

    try {
        m_context.rmsd_driver->setReference(mol1);
        m_context.rmsd_driver->setTarget(mol2);
        m_context.rmsd_driver->start();
        return m_context.rmsd_driver->RMSD();
    } catch (...) {
        return 0.0; // Fallback if RMSD calculation fails
    }
}

void OptimizerDriver::LoadConfiguration(const json& config)
{
    m_configuration = config;
    m_context = OptimizationContext::fromJson(config, m_context.energy_calculator);
}

void OptimizerDriver::setEnergyCalculator(EnergyCalculator* calculator)
{
    m_context.energy_calculator = calculator;
}

void OptimizerDriver::setConstraints(const std::vector<int>& constraints)
{
    m_context.atom_constraints = constraints;
    m_context.use_constraints = !constraints.empty();
}

// Claude Generated (Dec 2026) - replace the hold_bonds springs between two optimisations (interactive hold
// changes). The restraint set is rebuilt as config restraints + springs; a spring that stays keeps its first
// target (the length when it was first held), a new one starts at its length in `at`.
bool OptimizerDriver::setHeldBonds(const std::vector<std::pair<int, int>>& pairs, const Molecule& at, std::string* error)
{
    const int n = static_cast<int>(at.AtomCount());
    std::vector<Optimization::DistanceRestraint> springs;
    for (const auto& p : pairs) {
        if (p.first < 0 || p.second < 0 || p.first >= n || p.second >= n || p.first == p.second) {
            if (error)
                *error = fmt::format("held bond {}-{} is not a pair of two atoms in 0..{}", p.first, p.second, n - 1);
            return false;
        }
        const int i = std::max(p.first, p.second), j = std::min(p.first, p.second);
        Optimization::DistanceRestraint r;
        r.i = i;
        r.j = j;
        r.force = m_context.hold_bond_force;
        r.target = (at.Atom(i).second - at.Atom(j).second).norm();
        for (const auto& old : m_context.hold_springs)
            if ((old.i == i && old.j == j) || (old.i == j && old.j == i))
                r.target = old.target;
        if (std::none_of(springs.begin(), springs.end(), [&](const auto& s) { return s.i == i && s.j == j; }))
            springs.push_back(r);
    }
    m_context.hold_springs = springs;
    m_context.restraints = m_context.config_restraints;
    for (const auto& r : springs)
        m_context.restraints.add(r);
    m_context.hold_resolved = true;
    m_eval_cache_valid = false;
    if (error)
        error->clear();
    return true;
}

void OptimizerDriver::setConvergenceCriteria(double energy_thresh, double rmsd_thresh, double grad_thresh)
{
    m_context.energy_threshold = energy_thresh;
    m_context.rmsd_threshold = rmsd_thresh;
    m_context.gradient_threshold = grad_thresh;
}

void OptimizerDriver::setTrajectoryFile(const std::string& filename)
{
    m_context.trajectory_filename = filename;
    m_context.write_trajectory = !filename.empty();
}

void OptimizerDriver::setBasename(const std::string& basename)
{
    m_context.output_basename = basename;
    if (!basename.empty()) {
        m_context.trajectory_filename = basename + ".trj.xyz";
    }
}

// Claude Generated 2026 - External force injection for interactive simulation.
void OptimizerDriver::setExternalForces(const Vector& forces)
{
    m_external_forces = forces;
    m_external_forces_pending = true;
}

void OptimizerDriver::clearExternalForces()
{
    m_external_forces.setZero(m_external_forces.size());
    m_external_forces_pending = false;
}

} // namespace Optimization