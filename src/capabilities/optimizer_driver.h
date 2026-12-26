/*
 * <Optimizer Driver Base Class - Template Method Pattern>
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated code (AI contribution; copyright remains with the project owner).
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

#pragma once

#include "optimizer_interface.h"
#include "src/capabilities/optimisation/geometry_restraints.h"
#include "src/capabilities/rmsd.h"
#include <chrono>
#include <functional>
#include <memory>

namespace Optimization {

// Coordinate conversion helpers used by multiple optimizer implementations
Vector MoleculeToCoordinates(const Molecule& mol);
void CoordinatesToMolecule(const Vector& coords, Molecule& mol);


/**
 * @brief Optimization context for shared state management - Claude Generated
 * Analog to QM system's parameter management, contains all shared data
 */
class OptimizationContext {
public:
    // Energy calculation
    EnergyCalculator* energy_calculator = nullptr;

    // Convergence criteria (using unit system from CLAUDE.md)
    double energy_threshold = 0.1; // kJ/mol - relative energy changes
    double rmsd_threshold = 0.01; // Å - geometric changes
    double gradient_threshold = 5e-4; // Eh/Bohr - gradient norm
    int max_iterations = 5000;
    // Claude Generated (Aug 2026): size-scaled step cap. The number of steps needed to reach a
    // minimum grows with the degrees of freedom, so a fixed cap either truncates large molecules or
    // is pointless for small ones. When per_atom > 0, InitializeOptimization sets
    // max_iterations = max(max_iterations_floor, max_iterations_per_atom * atoms).
    // An explicit -max_iterations sets per_atom = 0 and is used verbatim.
    int max_iterations_floor = 0;    ///< lower bound of the scaled cap (0 = scaling off)
    int max_iterations_per_atom = 0; ///< steps per atom (0 = scaling off)
    int convergence_count = 7; // Bit field: bits 0(energy)+1(RMSD)+2(gradient) all required

    // Performance settings
    int threads = 1;
    bool single_step_mode = false;
    double max_energy_rise = 100.0; // kJ/mol - maximum allowed energy increase
    int stall_steps = 20;           // consecutive non-moving steps before "no progress"; 0 = off
    double stall_rmsd = 1e-6;       // Å - per-step RMSD that counts as "not moving"

    // Output control
    bool write_trajectory = true;
    int verbosity = 1; // Default to minimal output (0=silent, 1=minimal, 2=scientific, 3=debug)
    bool print_output = true;
    std::string trajectory_filename;
    std::string output_basename;

    // Step-includes-evaluation: when subclass step already evaluated energy/gradient
    // (e.g. LBFGSpp SingleStep calls objective internally), driver skips re-evaluation
    bool step_evaluated_energy = false;
    double step_energy = 0.0;
    Vector step_gradient;

    // Constraints and advanced features
    std::vector<int> atom_constraints; // 0 = fixed, 1 = mobile
    bool use_constraints = false;
    /* Claude Generated (Jul 2026): harmonic dihedral restraints, E += 1/2 k (phi - phi_0)^2.
     * Unlike atom_constraints (which zeroes gradient components) a restraint DRIVES a coordinate:
     * it lets a torsion be rotated to a target while the rest of the molecule relaxes out of the
     * way, which is what conformer recombination needs (docs/CONFSEARCH_PROPOSALS.md, P0). Read
     * from config["dihedral_restraints"]; empty by default, so every existing run is unchanged. */
    Optimization::GeometryRestraints restraints;
    /* Claude Generated (Dec 2026): hold_atoms / hold_bonds / hold_bond_force (docs/HOLD_ATOMS_BONDS.md),
     * resolved against the molecule once, in the first InitializeOptimization(): held atoms are AND-ed into
     * atom_constraints, held bonds become distance restraints at the start length. */
    std::string hold_atoms_spec;
    std::string hold_bonds_spec;
    double hold_bond_force = 10.0;
    bool hold_resolved = false;
    /* Claude Generated (Dec 2026): the restraints of the configuration alone (without hold_bonds) and the
     * current hold_bonds springs, so OptimizerDriver::setHeldBonds() can replace the springs. */
    Optimization::GeometryRestraints config_restraints;
    std::vector<Optimization::DistanceRestraint> hold_springs;
    /** Claude Generated (Aug 2026): reuse the calculator's existing molecule setup.
     *
     * Initialize() normally calls energy_calculator->setMolecule(), which re-derives the whole force
     * field (topology, parameters, charge model) for every structure. When a caller optimises MANY
     * geometries of the SAME molecule through ONE shared calculator -- ConfGen does exactly that, on
     * purpose, so all its energies are comparable -- that work is wasted, and it repeatedly re-enters
     * the GFN-FF parameter generation, where an intermittent wild-pointer crash lives
     * (GFNFF::getGFNFFBondParameters, see docs/CONFSEARCH_ROADMAP.md). With this flag the driver only
     * updates the coordinates. The caller is responsible for having initialised the calculator with a
     * molecule of identical composition -- hence opt-in, default false. */
    bool reuse_calculator = false;
    bool use_hessian = false;
    bool use_numerical_gradient = false; // Use numerical gradient instead of analytical (for debugging)
    double numerical_gradient_step = 1e-5; // Step size for numerical gradient (Bohr)
    Matrix initial_hessian;

    // Molecular properties
    int charge = 0;
    int spin = 0;

    // RMSD calculation for convergence
    std::unique_ptr<RMSDDriver> rmsd_driver = nullptr;

    // Validation methods
    bool isValid() const;
    std::string getValidationErrors() const;

    // Factory method from JSON
    static OptimizationContext fromJson(const json& config, EnergyCalculator* calc);
};

/**
 * @brief Abstract base class for all optimizers — Template Method Pattern
 * Provides the optimization loop, convergence checking, and output table.
 * Subclasses implement only their step logic via CalculateOptimizationStep().
 * Claude Generated
 */
class OptimizerDriver {
protected:
    // Common data members (analog to QMDriver)
    Molecule m_molecule; // Current molecule
    std::vector<Molecule> m_trajectory; // Optimization trajectory
    std::vector<double> m_energy_trajectory; // Energy at each step
    Vector m_current_gradient; // Current gradient
    double m_current_energy = 0.0; // Current energy
    /// Coordinates belonging to m_current_energy. The objective functor overwrites m_molecule with
    /// line-search trial points, so the two can otherwise diverge (Claude Generated, Jul 2026).
    Vector m_accepted_coordinates;

    // Claude Generated (Sep 2026): result of the last evaluateEnergyAndGradient(). The driver
    // evaluates the start geometry in InitializeOptimization() and the optimiser (LBFGSpp) then
    // asks for f(x0) again; for native GFN2 that second call still ran a warm SCF with at least
    // one FP64 iteration (polymer_2x on 4 GPUs: ~73 s per optimisation). A bit-identical geometry
    // on the same calculator now returns the stored energy and gradient.
    Vector m_eval_cache_coords;
    Vector m_eval_cache_gradient;
    double m_eval_cache_energy = 0.0;
    bool m_eval_cache_valid = false;
    double m_initial_energy = 0.0; // Starting energy

    // Configuration and context
    OptimizationContext m_context;
    json m_configuration;

    // Convergence tracking
    int m_current_iteration = 0;
    bool m_converged = false;
    std::string m_convergence_reason;

    // Timing
    std::chrono::high_resolution_clock::time_point m_start_time;
    std::chrono::high_resolution_clock::time_point m_end_time;

    // Per-step notification callback (set by interactive simulation callers)
    // Signature: (iteration, current_molecule, current_energy) → continue?
    // Return false to request early stop.
    using StepCallback = std::function<bool(int, const Molecule&, double)>;
    StepCallback m_step_callback;

    // Claude Generated 2026 - External force injection for interactive simulation.
    // Additive per-atom Cartesian bias (Eh/Bohr, flat 3N vector) injected into the
    // gradient at each optimizer's own gradient-evaluation site (LBFGSpp objective,
    // native LBFGS::getEnergyGradient, ANCOpt transform), NOT in the base loop —
    // every optimizer pre-evaluates its own gradient. Set by setExternalForces and
    // zeroed by clearExternalForces; persists across line-search evaluations.
    Vector m_external_forces;
    bool m_external_forces_pending = false;

    // Pure virtual methods for derived classes (Template Method Pattern)
    virtual bool InitializeOptimizerInternal() = 0;
    virtual Vector CalculateOptimizationStep(const Vector& current_coordinates,
        const Vector& gradient)
        = 0;
    virtual bool CheckMethodSpecificConvergence() const = 0;
    virtual void UpdateOptimizerState(const Vector& new_coordinates,
        const Vector& new_gradient,
        double new_energy)
        = 0;
    virtual void FinalizeOptimizationInternal() = 0;

    // Common helper methods
    bool evaluateEnergyAndGradient(const Vector& coordinates, double& energy, Vector& gradient);
    bool checkConvergence(double energy_change, double rmsd_change, double gradient_norm) const;
    void updateTrajectory(const Molecule& new_structure, double energy);
    void logOptimizationStep(int iteration, double energy, double energy_change,
        double rmsd_change, double gradient_norm, double elapsed_time) const;
    double calculateRMSD(const Molecule& mol1, const Molecule& mol2) const;
    std::string formatConvergenceReport(double energy_change, double rmsd_change, double gradient_norm) const;

public:
    OptimizerDriver();
    virtual ~OptimizerDriver() = default;

    /** @brief Register a callback invoked after every optimization step.
     *  The callback receives (iteration, current molecule, current energy).
     *  Return false to request early termination (e.g. stop button pressed). */
    void setStepCallback(StepCallback cb) { m_step_callback = std::move(cb); }

    // Initialization
    bool InitializeOptimization(const Molecule& molecule);
    bool InitializeOptimization(const Molecule* molecule);
    bool InitializeOptimization(const double* coordinates, int atom_count);

    /** @brief Re-initialise the optimiser (fresh solver state) for the SAME system
     *  WITHOUT rebuilding the energy calculator. Claude Generated 2026.
     *  The calculator must already be initialised by a prior InitializeOptimization;
     *  this path keeps the existing force-field parameters/topology and only moves
     *  the atoms (via updateGeometry inside the gradient eval). Intended for
     *  interactive optimization restarts: rebuilding e.g. GFN-FF from a heavily
     *  grab-distorted geometry is expensive, changes the potential mid-drag, and can
     *  crash. Returns false if the calculator/context is not ready. */
    bool ReinitializeKeepCalculator(const Molecule& molecule);

    // Geometry update
    bool UpdateGeometry(const Molecule& molecule);
    bool UpdateGeometry(const double* coordinates);

    // Main optimization loop — all subclasses use this, no overrides allowed
    OptimizationResult Optimize(bool write_trajectory = false, int verbosity = 1);

    // Property accessors
    Vector GetCurrentGradient() const { return m_current_gradient; }
    double GetCurrentEnergy() const { return m_current_energy; }
    Matrix GetCurrentHessian() const { return Matrix::Zero(0, 0); }
    std::vector<Molecule> GetTrajectory() const { return m_trajectory; }

    // Configuration management
    void LoadConfiguration(const json& config);
    json GetDefaultConfiguration() const { return OptimizerInterfaceJson; }
    json GetCurrentConfiguration() const { return m_configuration; }

    // Setters for context
    void setEnergyCalculator(EnergyCalculator* calculator);
    void setConstraints(const std::vector<int>& constraints);
    /** @brief Claude Generated (Dec 2026): replace the hold_bonds springs (0-based pairs) between two
     *  optimisations of the same driver, e.g. before ReinitializeKeepCalculator(). A pair held before keeps
     *  its first target; a new pair is held at its length in @p at. Restraints of the configuration
     *  (distance_restraints, dihedral_restraints) stay. Marks the hold as resolved, so a later
     *  InitializeOptimization() does not add the hold_bonds text again. False on an invalid pair. */
    bool setHeldBonds(const std::vector<std::pair<int, int>>& pairs, const Molecule& at, std::string* error = nullptr);
    void setConvergenceCriteria(double energy_thresh, double rmsd_thresh, double grad_thresh);
    void setTrajectoryFile(const std::string& filename);
    void setBasename(const std::string& basename);

    // Claude Generated 2026 - External force injection for interactive simulation.
    // Adds a per-atom force bias (Eh/Bohr, flat 3N vector) applied to the gradient
    // at each optimization step; persists until clearExternalForces() zeroes it.
    void setExternalForces(const Vector& forces);
    void clearExternalForces();

    // Method identification — implemented by each concrete optimizer
    virtual std::string getName() const = 0;
    virtual OptimizerType getType() const = 0;
    virtual bool supportsConstraints() const = 0;
    virtual bool requiresHessian() const = 0;
    virtual std::vector<std::string> getRequiredParameters() const = 0;
};

} // namespace Optimization