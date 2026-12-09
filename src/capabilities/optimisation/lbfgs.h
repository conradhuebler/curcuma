/*
 * <Native LBFGS Optimizer - Claude 3.5 Generated, Cleaned by Claude 4>
 * Copyright (C) 2025 Claude AI - Generated Code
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

#pragma once

#include "src/core/curcuma_logger.h"
#include "src/core/energycalculator.h"
#include "src/core/parameter_macros.h"

#include <Eigen/Dense>
#include <functional>
#include <vector>

using Vector = Eigen::VectorXd;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Matrix;

/**
 * @brief Native LBFGS Optimizer with DIIS and RFO support - Claude Generated
 *
 * This is a comprehensive optimization class that supports:
 * - L-BFGS (Limited-memory Broyden-Fletcher-Goldfarb-Shanno)
 * - DIIS (Direct Inversion of Iterative Subspace)
 * - RFO (Rational Function Optimization)
 * - Various line search algorithms
 */
class LBFGS {
public:
    enum class Method {
        LBFGS = 1, // Standard L-BFGS
        DIIS = 2, // DIIS with LBFGS fallback
        RFO = 3 // Rational Function Optimization
    };

    explicit LBFGS(int memory_size = 10);
    ~LBFGS() = default;

    // Core optimization interface
    void initialize(int atoms, const Vector& initial_coordinates);
    Vector step();

    // Method-specific step functions
    Vector LBFGSStep();
    Vector DIISStep();
    Vector RFOStep();

    // Result accessors
    Vector getCurrentSolution() const;
    double getCurrentObjectiveValue() const;
    double getCurrentEnergy() const { return m_energy; }
    double Energy() const { return m_energy; } // Legacy compatibility - Claude Generated
    Vector getCurrentGradient() const;
    int getStepCount() const { return stepCount; }

    // Status checks
    bool hasError() const { return m_error; }
    bool isError() const { return m_error; } // Legacy compatibility - Claude Generated
    bool isConverged() { return false; } // Placeholder implementation

    // Configuration setters
    void setEnergyCalculator(EnergyCalculator* calculator) { m_interface = calculator; }
    void setConstraints(const Vector& constraints) { m_constraints = constraints; }
    // Claude Generated 2026 - Bind the driver's external-force bias (interactive
    // mouse grab, Cartesian Eh/Bohr, atom-major) added to every gradient
    // evaluation in getEnergyGradient(). Pointer stays valid for the run.
    void bindExternalForces(const Vector* forces) { m_external_forces = forces; }
    /* Claude Generated (Dec 2026): an energy term added to every evaluation, fn(x, grad) returns E (Eh) and ADDS
     * dE/dx (Eh/Angstrom, flat, atom-major) to grad. OptimizerDriver's restraints (distance, dihedral, hold_bonds)
     * reach the native solvers this way; before, these solvers evaluated the bare method and ignored them. */
    using ExtraEnergy = std::function<double(const Vector& x, Vector& gradient)>;
    void bindExtraEnergy(ExtraEnergy fn) { m_extra_energy = std::move(fn); }
    void setOptimizationMethod(Method method) { m_method = method; }
    void setOptimMethod(int method)
    { // Legacy compatibility - Claude Generated
        if (method == 1)
            m_method = Method::LBFGS;
        else if (method == 2)
            m_method = Method::DIIS;
        else if (method == 3)
            m_method = Method::RFO;
        else
            m_method = Method::LBFGS;
    }
    void setLambda(double lambda) { m_lambda = lambda; }
    void setMasses(const std::vector<double>& masses) { m_masses = masses; }
    void setDIISParameters(int history_size, int start_iteration)
    {
        m_diis_hist = history_size;
        m_diis_start = start_iteration;
    }
    
    // RFO parameter setters - Claude Generated
    void setTrustRadius(double radius) { m_trust_radius = radius; }
    void setTrustRadiusRange(double min_radius, double max_radius) {
        m_trust_radius_min = min_radius;
        m_trust_radius_max = max_radius;
    }
    void setEnergyThreshold(double threshold) { m_energy_threshold = threshold; }
    void setEigenvalueShift(double shift) { m_eigenvalue_shift = shift; }
    
    // Configure all RFO parameters at once
    void setRFOParameters(double trust_radius, double energy_threshold = 1e-4, double eigenvalue_shift = 1e-3) {
        m_trust_radius = trust_radius;
        m_energy_threshold = energy_threshold;
        m_eigenvalue_shift = eigenvalue_shift;
    }
    void setDIIS(int history_size, int start_iteration)
    { // Legacy compatibility - Claude Generated
        setDIISParameters(history_size, start_iteration);
    }
    void setHessian(const Matrix& hessian);
    void setVerbosity(int level) { m_verbosity = level; }

    // Select line search method: "backtracking" (default) or "strong_wolfe"
    void setLineSearch(const std::string& method) { m_line_search_method = method; }

    // Select RFO solver: "lanczos" (default, Tier M+) or "dense" (always O(N^3))
    void setRFOSolver(const std::string& solver) { m_rfo_solver = solver; }

    // Initialize from JSON configuration (reads lbfgs_line_search, rfo_solver, verbosity)
    void setConfig(const json& config);

private:
    // Line search algorithms
    double lineSearchRFO(const Vector& x, const Vector& p, double c1 = 1e-4, double c2 = 0.9);
    double lineSearchBacktracking(const Vector& x, const Vector& p, double alpha_init,
        double rho = 0.5, double c1 = 1e-4);
    // Strong-Wolfe (bracket + zoom) — Nocedal & Wright Algorithm 3.5/3.6
    double lineSearchStrongWolfe(const Vector& x, const Vector& p,
                                  double alpha_init = 1.0, double c1 = 1e-4, double c2 = 0.9);

    // DIIS implementation
    Vector diisExtrapolation();

    // Energy and gradient evaluation
    double getEnergy(const Vector& x);
    double getEnergyGradient(const Vector& x);

    // Hessian management
    void updateHessian();
    Matrix sr1Update(const Eigen::VectorXd& s, const Eigen::VectorXd& y);
    Eigen::MatrixXd update_inverse_hessian_approximation(Eigen::MatrixXd& B,
        const Eigen::VectorXd& deltaX,
        const Eigen::VectorXd& deltaG);
    double line_search_backtracking(const Vector& x, const Vector& p, double alpha_init,
        double rho, double c1 = 1e-4);

    // Core data members
    EnergyCalculator* m_interface = nullptr;
    const Vector* m_external_forces = nullptr;  // Claude Generated 2026 - interactive grab bias
    ExtraEnergy m_extra_energy;                 // Claude Generated (Dec 2026) - restraints of the driver

    // State variables
    bool m_error = false;
    int m_atoms = 0;
    int m_memory_size; // L-BFGS memory size (formerly 'm')
    int stepCount = 0;
    int m_verbosity = 2; // CurcumaLogger verbosity level

    // Method selection
    Method m_method = Method::LBFGS;

    // DIIS parameters
    int m_diis_hist = 10; // DIIS history size
    int m_diis_start = 10; // When to start DIIS

    // RFO parameters - Claude Generated - Configurable
    double m_lambda = 0.1;              // RFO lambda parameter (legacy)
    double m_trust_radius = 0.1;        // Trust radius in Bohr
    double m_trust_radius_min = 1e-4;   // Minimum trust radius
    double m_trust_radius_max = 0.5;    // Maximum trust radius
    double m_energy_threshold = 1e-4;   // Energy increase threshold for line search
    double m_eigenvalue_shift = 1e-3;   // Eigenvalue shift magnitude

    // Step size control
    double m_step_size = 1.0; // Current step size
    double m_last_step_size = 1.0;

    // Current optimization state
    double m_energy = 0.0;
    Vector m_current_coordinates;
    Vector m_gradient;
    Vector m_search_direction;
    Vector m_constraints; // Coordinate constraints (1=free, 0=fixed)

    // Hessian information
    Matrix m_hessian;
    Matrix m_eigenvectors;
    Matrix m_inverse_hessian;
    Vector m_eigenvalues;

    // Mass weighting (for RFO)
    std::vector<double> m_masses;

    // Warm-start cache for the RFO Lanczos solver (size nvar+1, invalidated on size change)
    Vector m_rfo_warm_start;

    // Line search method: "backtracking" (default) or "strong_wolfe"
    std::string m_line_search_method = "backtracking";

    // RFO solver: "lanczos" (default, iterative for nvar+1>=50) or "dense" (always O(N^3))
    std::string m_rfo_solver = "lanczos";

    // L-BFGS memory
    std::vector<Vector> m_step_history; // s_list
    std::vector<Vector> m_gradient_history; // y_list
    std::vector<double> m_rho_history; // rho_list

    // DIIS memory
    std::vector<Vector> m_diis_solutions; // Previous solutions
    std::vector<Vector> m_diis_errors; // Previous errors (gradients)

    // vvvvvvvvvvvv PARAMETER DEFINITION BLOCK vvvvvvvvvvvv
    BEGIN_PARAMETER_DEFINITION(native_lbfgs)

    PARAM(lbfgs_memory, Int, 10, "L-BFGS history size (number of step/gradient pairs stored)", "Algorithm", {"memory_size", "m"})
    PARAM(lbfgs_line_search, String, "backtracking", "Line search method: backtracking|strong_wolfe", "Algorithm", {"line_search"})
    PARAM(rfo_solver, String, "lanczos", "RFO eigensolver: lanczos (iterative, O(N^2)) or dense (O(N^3))", "Algorithm", {})
    PARAM(diis_history, Int, 10, "DIIS history size (number of previous solutions stored)", "Algorithm", {"diis_hist"})
    PARAM(diis_start, Int, 10, "Iteration at which DIIS takes over from L-BFGS", "Algorithm", {})
    PARAM(rfo_lambda, Double, 0.1, "RFO lambda shift parameter (legacy)", "Algorithm", {})
    PARAM(trust_radius, Double, 0.1, "RFO trust radius (Bohr)", "Algorithm", {})
    PARAM(verbosity, Int, 2, "Output verbosity level (0=silent, 1=minimal, 2=normal, 3=debug)", "Output", {})

    END_PARAMETER_DEFINITION
    // ^^^^^^^^^^^^ PARAMETER DEFINITION BLOCK ^^^^^^^^^^^^
};
