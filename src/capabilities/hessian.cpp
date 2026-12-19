/*
 * < General Calculator for the Hessian Matrix and Vibrational Frequencies>
 * Copyright (C) 2019 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated: Enhanced with configurable finite difference parameters and modern unit system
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

#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <memory>
#include <sstream>

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#include "src/core/curcuma_logger.h"
#include "src/core/energycalculator.h"
#include "src/core/energy_calculators/method_factory.h"
#include "src/core/intra_parallel_context.h"
#include "src/core/gpu_device_pool.h"
#include "src/core/energy_calculators/qm_methods/qm_hessian.h"
#include "src/core/energy_calculators/qm_methods/qm_method.h"

#include "hessian.h"
#include "src/core/output_symbols.h"

HessianThread::HessianThread(const json& controller, int i, int j, int xi, int xj, bool fullnumerical)
    : m_controller(controller)
    , m_i(i)
    , m_j(j)
    , m_xi(xi)
    , m_xj(xj)
    , m_fullnumerical(fullnumerical)
{
    setAutoDelete(true);
    m_method = m_controller.value("method", std::string("gfnff"));
    if (i == j && xi == i && xj == i && i == 0)
        m_schema = [this]() {
            this->Threaded();
        };
    else if (m_fullnumerical)
        m_schema = [this, i, j, xi, xj]() {
            this->Numerical();
        };
    else
        m_schema = [this]() {
            this->Seminumerical();
        };
}

HessianThread::~HessianThread()
{
}

void HessianThread::setMolecule(const Molecule& molecule)
{
    m_molecule = molecule;
    // Update finite difference step size from controller
    m_d = Json2KeyWord<double>(m_controller, "finite_diff_step");

    // Numerical stability validation
    if (m_d <= 0.0) {
        CurcumaLogger::error("Finite difference step size must be positive, got: " + std::to_string(m_d));
        m_d = 5e-3; // Fallback to default
    }
    if (m_d < 1e-6) {
        CurcumaLogger::warn("Very small finite difference step (" + std::to_string(m_d) + " Bohr) may cause numerical instability");
    }
    if (m_d > 1e-1) {
        CurcumaLogger::warn("Large finite difference step (" + std::to_string(m_d) + " Bohr) may reduce accuracy");
    }
}

int HessianThread::execute()
{
    // Numerical Hessian runs many displaced single points of the SAME molecule
    // concurrently across these workers; suppress intra-molecule threading so the
    // cores stay with the coarse parallelism (no N x N oversubscription). Claude Generated.
    curcuma::SuppressIntraParallel intra_guard;
    // Multi-GPU batch (Sep 2026): borrow a device slot for this task; no-op without a GPU pool.
    curcuma::GpuDeviceLease gpu_lease;
    m_schema();
    return 0;
}

/**
 * @brief Full numerical Hessian calculation using four-point finite difference
 *
 * Educational Note: This implements the second derivative formula:
 * H_ij = ∂²E/∂x_i∂x_j ≈ [E(x_i+δ,x_j+δ) - E(x_i-δ,x_j+δ) - E(x_i+δ,x_j-δ) + E(x_i-δ,x_j-δ)] / (4δ²)
 *
 * This is the most accurate but computationally expensive method, requiring
 * 4 energy evaluations per Hessian element.
 */
void HessianThread::Numerical()
{
    m_geom_ip_jp = m_molecule.Coords();
    m_geom_im_jp = m_molecule.Coords();
    m_geom_ip_jm = m_molecule.Coords();
    m_geom_im_jm = m_molecule.Coords();

    m_geom_ip_jp(m_i, m_xi) += m_d;
    m_geom_ip_jp(m_j, m_xj) += m_d;

    m_geom_im_jp(m_i, m_xi) -= m_d;
    m_geom_im_jp(m_j, m_xj) += m_d;

    m_geom_ip_jm(m_i, m_xi) += m_d;
    m_geom_ip_jm(m_j, m_xj) -= m_d;

    m_geom_im_jm(m_i, m_xi) -= m_d;
    m_geom_im_jm(m_j, m_xj) -= m_d;

    EnergyCalculator energy(m_method, m_controller);
    energy.setVerbosity(0); // Silent mode for Hessian sub-calculations - set BEFORE initialization
    energy.setParameter(m_parameter);
    energy.setMolecule(m_molecule.getMolInfo());

    const double d2 = 1.0 / (4.0 * m_d * m_d); // Finite difference coefficient
    // Educational Note: Factor 1/(4δ²) comes from the four-point finite difference formula

    energy.updateGeometry(m_geom_ip_jp);
    double energy_ip_jp = energy.CalculateEnergy(false);

    energy.updateGeometry(m_geom_im_jp);
    double energy_im_jp = energy.CalculateEnergy(false);

    energy.updateGeometry(m_geom_ip_jm);
    double energy_ip_jm = energy.CalculateEnergy(false);

    energy.updateGeometry(m_geom_im_jm);
    double energy_im_jm = energy.CalculateEnergy(false);
    // Apply four-point finite difference formula for second derivative
    m_dd = d2 * (energy_ip_jp - energy_im_jp - energy_ip_jm + energy_im_jm);

    // Numerical stability check
    if (std::isnan(m_dd) || std::isinf(m_dd)) {
        CurcumaLogger::error("Numerical instability in Hessian element calculation: NaN or Inf detected");
        m_dd = 0.0; // Set to zero for safety
    }

    // Educational Note: This computes one element H_ij of the Hessian matrix
    // The result is in atomic units (Hartree/Bohr²)
}
/**
 * @brief Seminumerical Hessian calculation using gradient finite differences
 *
 * Educational Note: This implements the mixed derivative formula:
 * H_ij = ∂²E/∂x_i∂x_j ≈ [∇E(x_i+δ) - ∇E(x_i-δ)] / (2δ)
 *
 * More efficient than full numerical (2 gradient vs 4 energy evaluations per element)
 * but requires the energy method to provide accurate gradients.
 */
void HessianThread::Seminumerical()
{
    m_geom_ip_jp = m_molecule.Coords();
    m_geom_im_jp = m_molecule.Coords();

    m_geom_ip_jp(m_i, m_xi) += m_d;
    EnergyCalculator energy(m_method, m_controller);
    energy.setVerbosity(0); // Silent mode for Hessian sub-calculations - set BEFORE initialization
    energy.setParameter(m_parameter);
    energy.setMolecule(m_molecule.getMolInfo());

    energy.updateGeometry(m_geom_ip_jp);
    energy.CalculateEnergy(true);
    Matrix gradientp = energy.Gradient();

    m_geom_im_jp(m_i, m_xi) -= m_d;

    energy.updateGeometry(m_geom_im_jp);
    energy.CalculateEnergy(true);
    Matrix gradientm = energy.Gradient();
    m_gradient = (gradientp - gradientm) / (2.0 * m_d); // Central difference for gradient
}

void HessianThread::Threaded()
{
    m_hessian = Eigen::MatrixXd::Zero(3 * m_molecule.AtomCount(), 3 * m_molecule.AtomCount());

    EnergyCalculator energy(m_method, m_controller);
    energy.setVerbosity(0); // Silent mode for Hessian sub-calculations - set BEFORE initialization
    energy.setParameter(m_parameter);
    energy.setMolecule(m_molecule.getMolInfo());
    for (int i : m_atoms) {
        for (int xi = 0; xi < 3; ++xi) {

            m_geom_ip_jp = m_molecule.Coords();
            m_geom_im_jp = m_molecule.Coords();
            m_geom_ip_jp(i, xi) += m_d;

            energy.updateGeometry(m_geom_ip_jp);
            energy.CalculateEnergy(true);
            Matrix gradientp = energy.Gradient();

            m_geom_im_jp(i, xi) -= m_d;

            energy.updateGeometry(m_geom_im_jp);
            energy.CalculateEnergy(true);
            Matrix gradientm = energy.Gradient();
            m_gradient = (gradientp - gradientm) / (2.0 * m_d); // Central difference for gradient

            for (int j = 0; j < m_gradient.rows(); ++j) {
                for (int k = 0; k < m_gradient.cols(); ++k) {
                    m_hessian(3 * i + xi, 3 * j + k) = m_gradient(j, k);
                }
            }
        }
    }
}

Hessian::Hessian(const std::string& method, const json& controller, bool silent)
    : Hessian(method, ConfigManager("hessian", controller), silent)
{
    // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md H-2): ConfigManager keeps only scalar
    // top-level keys, so method sub-scopes (xtb, gfnff, eeq_solver, ...) handed in by
    // executeHessian were dropped before the displacement workers built their EnergyCalculators
    // (-scf_threshold changed the frequencies by exactly 0). Re-attach them.
    for (const std::string& scope : MethodFactory::methodParameterScopes()) {
        if (controller.contains(scope) && controller[scope].is_object())
            m_controller[scope] = controller[scope];
    }
}

Hessian::Hessian(const json& controller, bool silent)
    : Hessian(ConfigManager("hessian", controller), silent)
{
}

Hessian::Hessian(const std::string& method, const ConfigManager& config, bool silent)
    : CurcumaMethod(json{}, config.exportConfig(), silent)
{
    UpdateController(config.exportConfig());
    m_controller = MergeJson(m_defaults, config.exportConfig());
    m_threads = m_controller.value("threads", m_threads);
    m_method = method;
    m_scale_functions = [](double eigenvalue_sqrt) -> double {
        // No additive offset. The historic "+ 47.349 cm-1" was an empirical patch that
        // compensated the missing Eh/Ang^2 -> Eh/Bohr^2 conversion in ConvertHessian();
        // with that conversion in place the formula is exact. Claude Generated (Sep 2026).
        return eigenvalue_sqrt * CurcumaUnit::Energy::HARTREE_TO_WAVENUMBER / std::sqrt(CurcumaUnit::Constants::AMU_TO_AU);
    };
}

Hessian::Hessian(const ConfigManager& config, bool silent)
    : CurcumaMethod(json{}, config.exportConfig(), silent)
{
    UpdateController(config.exportConfig());
    m_controller = MergeJson(m_defaults, config.exportConfig());
    m_threads = m_controller.value("threads", m_threads);
    m_scale_functions = [](double eigenvalue_sqrt) -> double {
        // No additive offset. The historic "+ 47.349 cm-1" was an empirical patch that
        // compensated the missing Eh/Ang^2 -> Eh/Bohr^2 conversion in ConvertHessian();
        // with that conversion in place the formula is exact. Claude Generated (Sep 2026).
        return eigenvalue_sqrt * CurcumaUnit::Energy::HARTREE_TO_WAVENUMBER / std::sqrt(CurcumaUnit::Constants::AMU_TO_AU);
    };
}
Hessian::~Hessian()
{
}
void Hessian::LoadControlJson()
{
    m_controller = MergeJson(m_defaults, m_controller);

    // Use canonical parameter names from ParameterRegistry (not old aliases)
    // .value() provides safe access with fallback defaults instead of throwing
    m_hess_calc = m_controller.value("calculate", true);
    m_hess_read = m_controller.value("read", false);
    m_write_file = outputPath(m_controller.value("write_file", std::string("hessian.out")));
    m_read_file = m_controller.value("read_file", std::string("hessian.json"));
    m_read_xyz = m_controller.value("read_xyz", std::string(""));

    if (m_hess_read) {
        m_hess_calc = false;
    }

    m_freq_scale = m_controller.value("freq_scale", 1.0);
    m_thermo = m_controller.value("thermo", 298.15);
    m_freq_cutoff = m_controller.value("freq_cutoff", 50.0);
    m_finite_diff_step = m_controller.value("finite_diff_step", 5e-3);
    m_verbosity = m_controller.value("verbosity", 1);
    m_hess = m_controller.value("hess", 1);
    m_method = m_controller.value("method", std::string("gfnff"));
    m_threads = m_controller.value("threads", 1);
    m_analytic = m_controller.value("analytic", false);
    m_cphf_threshold = m_controller.value("cphf_threshold", 1e-10);
    m_cphf_max_iterations = m_controller.value("cphf_max_iterations", 100);

    // Ensure method and threads are in m_controller for downstream code (HessianThread, etc.)
    m_controller["method"] = m_method;
    m_controller["threads"] = m_threads;

    // Initialize CurcumaLogger with verbosity level
    CurcumaLogger::set_verbosity(m_verbosity);
}

void Hessian::setMolecule(const Molecule& molecule)
{
    m_molecule = molecule;
    m_atoms_j.resize(m_molecule.AtomCount());
    m_atoms_i.resize(m_molecule.AtomCount());

    for (int i = 0; i < m_molecule.AtomCount(); ++i) {
        m_atoms_i[i] = i;
        m_atoms_j[i] = i;
    }
}

void Hessian::LoadMolecule(const std::string& file)
{
    m_molecule = Files::LoadFile(file);
    m_atom_count = m_molecule.AtomCount();
    m_atoms_j.resize(m_atom_count);
    m_atoms_i.resize(m_atom_count);

    for (int i = 0; i < m_atom_count; ++i) {
        m_atoms_i[i] = i;
        m_atoms_j[i] = i;
    }
}

void Hessian::LoadHessian(const std::string& file)
{
    if (file.compare("hessian") == 0) {
        std::ifstream f(file);
        m_hessian = Matrix::Ones(3 * m_atom_count, 3 * m_atom_count);
        int row = 0, column = 0;
        for (std::string line; getline(f, line);) {
            if (line.compare("$hessian") == 0)
                continue;
            StringList entries = Tools::SplitString(line);
            for (int i = 0; i < entries.size(); ++i) {
                if (!Tools::isDouble(entries[i]))
                    continue;
                m_hessian(row, column) = std::stod(entries[i]) / CurcumaUnit::Legacy::au / CurcumaUnit::Legacy::au; // Convert from Å⁻² to Bohr⁻²
                column++;
                if (column == 3 * m_atom_count) {
                    column = 0;
                    row++;
                }
            }
        }
    } else {
        // will be json file
    }
}

void Hessian::start()
{
    // Claude Generated (Oct 2026): with -scf_precond (native xTB) the preconditioner M is built once at the
    // reference geometry by this calculator, before the workers start; the workers' XTB objects take it over
    // (XTB::adoptSharedPreconditioner, process-wide, alive while this object lives) instead of each building
    // its own M at its first displaced geometry. Without -scf_precond nothing happens here.
    std::unique_ptr<EnergyCalculator> precond_owner;
    if (m_hess_calc) {
        auto precond_of = [](const json& j) -> std::string {
            if (j.contains("xtb") && j["xtb"].is_object() && j["xtb"].contains("scf_precond") && j["xtb"]["scf_precond"].is_string())
                return j["xtb"]["scf_precond"].get<std::string>();
            if (j.contains("scf_precond") && j["scf_precond"].is_string())
                return j["scf_precond"].get<std::string>();
            return "none";
        };
        // GPU runs: no extra calculator (it would hold a device context during the whole Hessian); the workers then
        // build their own M as before.
        // Only the native xTB methods have the preconditioner (MethodFactory maps exactly "gfn1"/"gfn2" to NativeXtbMethod).
        std::string method_lc = m_method;
        std::transform(method_lc.begin(), method_lc.end(), method_lc.begin(), ::tolower);
        const bool native_xtb = (method_lc == "gfn1" || method_lc == "gfn2");
        if (native_xtb && precond_of(m_controller) != "none" && !curcuma::GpuDevicePool::instance().active()) {
            // Mark the reference calculator and the workers (all built from m_controller) for sharing M; internal key.
            if (!m_controller.contains("xtb") || !m_controller["xtb"].is_object()) m_controller["xtb"] = json::object();
            m_controller["xtb"]["_scf_precond_share"] = true;
            precond_owner = std::make_unique<EnergyCalculator>(m_method, m_controller);
            precond_owner->setVerbosity(0);
            precond_owner->setParameter(m_parameter);
            precond_owner->setMolecule(m_molecule.getMolInfo());
            precond_owner->CalculateEnergy(false);
            CurcumaLogger::set_verbosity(m_verbosity);
        }
    }
    if (m_hess_calc) {

        if (m_analytic && CalculateHessianAnalytic()) {
            // analytic RHF Hessian (Nov 2026); m_hessian is in Eh/Angstrom^2 like the numerical paths
        } else if (m_hess == 1) {
            CalculateHessianThreaded();
        } else if (m_hess == 2) {
            CalculateHessianNumerical();
        } else {
            CalculateHessianSemiNumerical();
        }
    } else {
        LoadMolecule(m_read_xyz);
        LoadHessian(m_read_file);
    }
    // Claude Generated (Sep 2026): the displacement workers build their own EnergyCalculators,
    // whose save/restore of the process-wide logger level interleaves when several run at once
    // (CLAUDE.md Known Issue #3) and can leave it at 0 - the frequencies were then computed but
    // never printed with -threads > 1. Re-assert the level at the pool boundary, as the MD/opt
    // pool helpers do.
    CurcumaLogger::set_verbosity(m_verbosity);

    m_frequencies = ConvertHessian(m_hessian);


    auto hessian2 = ProjectHessian(m_hessian);
    auto projected = ConvertHessian(hessian2);
    if (m_verbosity >= 1)
        PrintVibrations(m_frequencies, projected);
}

Matrix Hessian::ProjectHessian(const Matrix& hessian)
{
    Matrix D = Eigen::MatrixXd::Random(3 * m_molecule.AtomCount(), 3 * m_molecule.AtomCount());
    Eigen::RowVector3d ex = { 1, 0, 0 };
    Eigen::RowVector3d ey = { 0, 1, 0 };
    Eigen::RowVector3d ez = { 0, 0, 1 };

    for (int i = 0; i < 3 * m_molecule.AtomCount(); ++i) {
        D(i, 0) = int(i % 3 == 0);
        D(i, 2) = int((i + 1) % 3 == 0);
        D(i, 1) = int((i + 2) % 3 == 0);
    }

    for (int i = 0; i < m_molecule.AtomCount(); ++i) {
        auto dx = ex.cross(m_molecule.Atom(i).second);
        auto dy = ey.cross(m_molecule.Atom(i).second);
        auto dz = ez.cross(m_molecule.Atom(i).second);

        D(3 * i, 3) = dx(0);
        D(3 * i + 1, 3) = dx(1);
        D(3 * i + 2, 3) = dx(2);

        D(3 * i, 4) = dy(0);
        D(3 * i + 1, 4) = dy(1);
        D(3 * i + 2, 4) = dy(2);

        D(3 * i, 5) = dz(0);
        D(3 * i + 1, 5) = dz(1);
        D(3 * i + 2, 5) = dz(2);
    }

    Eigen::MatrixXd XtX = D.transpose() * D;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(XtX);
    Eigen::MatrixXd S = es.operatorInverseSqrt();
    Matrix R = D * S;
    Matrix f = R.transpose() * hessian * R;
    for (int i = 0; i < 3 * m_molecule.AtomCount(); ++i) {
        for (int j = 0; j < 3 * m_molecule.AtomCount(); ++j) {
            if (i < 6 || j < 6)
                f(i, j) = 0;
        }
    }
    return f;
}

/**
 * @brief Apply mass-weighting and diagonalize Hessian to get frequencies
 *
 * Educational Background:
 * The Hessian matrix H contains force constants in Cartesian coordinates.
 * To obtain vibrational frequencies, we need to:
 *
 * 1. Mass-weight the Hessian: H'_ij = H_ij / √(m_i * m_j)
 *    This accounts for the kinetic energy in the vibrational equation of motion
 *
 * 2. Diagonalize: H'φ_k = λ_kφ_k
 *    Eigenvalues λ_k are frequency², eigenvectors φ_k are normal modes
 *
 * 3. Convert to frequencies: ω_k = √|λ_k| (in atomic units)
 *    Negative eigenvalues indicate imaginary frequencies (unstable geometry)
 *
 * Physical interpretation:
 * - Eigenvalues > 0: Real vibrational frequencies
 * - Eigenvalues ≈ 0: Translation/rotation modes (should be ~6 for non-linear molecules)
 * - Eigenvalues < 0: Imaginary frequencies (saddle point, unstable geometry)
 *
 * @param hessian Hessian matrix to be mass-weighted and diagonalized
 * @return Vector of eigenvalues (frequency² in atomic units)
 */
Vector Hessian::ConvertHessian(Matrix& hessian)
{
    Vector vector;

    // Unit conversion Eh/Ang^2 -> Eh/Bohr^2 (Claude Generated, Sep 2026).
    // The finite-difference Hessian is built as (G(x+d) - G(x-d)) / 2d from
    // EnergyCalculator::Gradient() (Eh/Angstrom, see gfnff_method.cpp/xtb_native.cpp)
    // with the molecule's Cartesian coordinates, which are Angstrom — so it comes out
    // in Eh/Ang^2. The frequency formula below expects atomic units, hence the au^2
    // factor: d^2E/dBohr^2 = d^2E/dAng^2 * (Ang/Bohr)^2.
    //
    // Without it every frequency was too high, and the "+ 47.349 cm-1" offset in
    // m_scale_functions papered over part of that. Measured on H2O against xtb 6.7.1
    // before the fixes: gfn1 2863.8/6690.5/6890.8 and gfn2 3023.4/6635.5/6636.8, i.e.
    // a factor 1/au = 1.8897 too high; gfnff 2290.7/5044.2/5047.9, a factor
    // sqrt(1/au) = 1.3747 — GFN-FF also returned its gradient in Eh/Bohr back then,
    // so one of the two Angstrom/Bohr factors cancelled for it and one did not.
    //
    // With both corrected, curcuma reproduces xtb 6.7.1 on H2O to <= 0.13 percent:
    //   gfn1  1490.4/3515.4/3621.4  vs xtb 1490.57/3515.28/3626.07
    //   gfn2  1574.9/3486.3/3487.0  vs xtb 1574.99/3486.05/3491.64
    //   gfnff 1631.9/3635.0/3637.6  vs xtb 1632.01/3634.77/3637.31
    // Guarded by the ctest `gradient_unit_contract` (test_cases/scripts/check_gradient_units.py).
    //
    // A Hessian READ from file (ReadHessian) is divided by au^2 on input, so this
    // factor cancels there and such a file is taken as Eh/Bohr^2 — the usual
    // convention for an ORCA/Turbomole $hessian block. That path is not covered by a
    // test here.
    hessian *= CurcumaUnit::Legacy::au * CurcumaUnit::Legacy::au;

    // Apply mass-weighting: H'_ij = H_ij / sqrt(m_i * m_j)
    for (int i = 0; i < m_molecule.AtomCount() * 3; i++) {
        for (int j = 0; j < m_molecule.AtomCount() * 3; j++) {
            double mass_factor = 1.0 / sqrt(Elements::AtomicMass[m_molecule.Atoms()[i / 3]] * Elements::AtomicMass[m_molecule.Atoms()[j / 3]]);
            hessian(i, j) *= mass_factor;
        }
    }

    // Numerical stability checks before diagonalization
    if (m_verbosity >= 3) {
        // Check for NaN or Inf in Hessian matrix
        bool hasNaN = false, hasInf = false;
        for (int i = 0; i < hessian.rows() && !hasNaN && !hasInf; ++i) {
            for (int j = 0; j < hessian.cols() && !hasNaN && !hasInf; ++j) {
                if (std::isnan(hessian(i, j)))
                    hasNaN = true;
                if (std::isinf(hessian(i, j)))
                    hasInf = true;
            }
        }
        if (hasNaN)
            CurcumaLogger::error("NaN values detected in Hessian matrix!");
        if (hasInf)
            CurcumaLogger::error("Infinite values detected in Hessian matrix!");
    }

    // Diagonalize mass-weighted Hessian to obtain eigenvalues (ω²) and eigenvectors (normal modes)
    Eigen::SelfAdjointEigenSolver<Geometry> diag_I;
    diag_I.compute(hessian);

    // Check diagonalization success
    if (diag_I.info() != Eigen::Success) {
        CurcumaLogger::error("Hessian diagonalization failed! Check matrix conditioning.");
        return Vector::Zero(hessian.rows());
    }

    // Educational Note: Eigenvalues are ω² in atomic units
    // To get frequencies in cm⁻¹: ν = (1/2π) * √(λ) * conversion_factor
    return diag_I.eigenvalues();
}

void Hessian::PrintVibrationsPlain(const Vector& eigenvalues)
{
    Vector eigval = eigenvalues.cwiseSqrt();
    CurcumaLogger::success("\nVibrational Frequencies (cm" SYM_INV "):");

    std::ostringstream freq_output;
    for (int i = 0; i < m_molecule.AtomCount() * 3; ++i) {
        if (i % 6 == 0 && i > 0)
            freq_output << "\n";
        freq_output << std::fixed << std::setprecision(1) << m_scale_functions(eigval(i)) << " ";
    }
    CurcumaLogger::success(freq_output.str());
}

void Hessian::PrintVibrations(Vector& eigenvalues, const Vector& projected)
{
    Vector eigval = eigenvalues.cwiseSqrt();
    CurcumaLogger::success("\nVibrational Frequencies (cm" SYM_INV "):");

    if (m_verbosity >= 2) {
        CurcumaLogger::info("Legend: (i)=imaginary, (*)=negative/zero eigenvalue, unmarked=normal mode");
    }

    std::ostringstream freq_output;
    int real_modes = 0, imaginary_modes = 0, zero_modes = 0;

    for (int i = 0; i < m_molecule.AtomCount() * 3; ++i) {
        if (i % 6 == 0 && i > 0)
            freq_output << "\n";

        if (projected(i) < 0) {
            freq_output << std::fixed << std::setprecision(1) << m_scale_functions(sqrt(std::abs(eigenvalues(i)))) << "(i) ";
            imaginary_modes++;
        } else {
            if (projected(i) < 1e-10) {
                freq_output << std::fixed << std::setprecision(6) << projected(i) << "(*) ";
                zero_modes++;
            } else {
                if (eigenvalues(i) < 0) {
                    freq_output << std::fixed << std::setprecision(1) << m_scale_functions(sqrt(std::abs(eigenvalues(i)))) << "(*) ";
                } else {
                    freq_output << std::fixed << std::setprecision(1) << m_scale_functions(eigval(i)) << " ";
                    real_modes++;
                }
            }
        }
    }
    CurcumaLogger::success(freq_output.str());

    if (m_verbosity >= 2) {
        CurcumaLogger::param("Real vibrational modes", std::to_string(real_modes));
        CurcumaLogger::param("Zero/translational modes", std::to_string(zero_modes));
        if (imaginary_modes > 0)
            CurcumaLogger::warn("Imaginary frequencies found: " + std::to_string(imaginary_modes) + " (indicates saddle point or incorrect geometry)");
    }
}

void Hessian::CalculateHessianThreaded()
{
    m_hessian = Eigen::MatrixXd::Zero(3 * m_molecule.AtomCount(), 3 * m_molecule.AtomCount());

    CxxThreadPool* pool = new CxxThreadPool;
    pool->setActiveThreadCount(m_threads);
    if (m_verbosity == 0) {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::None);
    } else {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::Continously); // Always disable for cleaner output
        CurcumaLogger::info("Starting Hessian calculation using method: " + m_method);
        CurcumaLogger::param("Calculation method", (m_hess == 1 ? "Threaded seminumerical" : (m_hess == 2 ? "Full numerical" : "Seminumerical")));
        CurcumaLogger::param("Number of threads", std::to_string(m_threads));
        CurcumaLogger::param("Finite difference step", std::to_string(m_finite_diff_step) + " Bohr (" + std::to_string(m_finite_diff_step * CurcumaUnit::Length::BOHR_TO_ANGSTROM) + " Å)");
    }

    std::vector<int> atoms;
    if (m_threads > m_molecule.AtomCount())
        m_threads = m_molecule.AtomCount();
    if (m_method.compare("gfnff") == 0) {
        m_threads = 1;
        CurcumaLogger::warn("GFN-FF enforces single thread approach for numerical stability");
    } else if (curcuma::GpuDevicePool::instance().active()) {
        // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md G2-16): one displacement worker per
        // GPU slot at least (each worker leases its device, HessianThread::execute); the default
        // -threads 1 used to leave every GPU but device 0 idle.
        m_threads = std::min(std::max(m_threads, curcuma::GpuDevicePool::instance().capacity()),
                             static_cast<int>(m_molecule.AtomCount()));
    }
    std::vector<std::vector<int>> threads(m_threads);
    pool->setActiveThreadCount(m_threads);   // m_threads may have changed above (atom count, GFN-FF, GPU slots)

    for (int i = 0; i < m_molecule.AtomCount(); ++i) {
        atoms.push_back(i);
        threads[i % m_threads].push_back(i);
    }

    for (int i = 0; i < threads.size(); ++i) {
        HessianThread* thread = new HessianThread(m_controller, 0, 0, 0, 0, true);
        thread->setMethod(m_method);
        thread->setMolecule(m_molecule);
        thread->setParameter(m_parameter);
        thread->setIndices(threads[i]);
        pool->addThread(thread);
    }

    pool->StaticPool();
    pool->StartAndWait();
    int i = 0;
    for (auto* t : pool->getFinishedThreads()) {
        HessianThread* thread = static_cast<HessianThread*>(t);
        m_hessian += thread->getHessian();
        ++i;
    }

    delete pool;

    // Symmetrize Hessian matrix and check for numerical errors (threaded method)
    double max_asymmetry = 0.0;
    int asymmetric_elements = 0;

    for (int i = 0; i < m_molecule.AtomCount(); ++i) {
        for (int j = 0; j < m_molecule.AtomCount(); ++j) {
            for (int xi = 0; xi < 3; ++xi) {
                for (int xj = 0; xj < 3; ++xj) {
                    int idx_ij = 3 * i + xi;
                    int idx_ji = 3 * j + xj;

                    double h_ij = m_hessian(idx_ij, idx_ji);
                    double h_ji = m_hessian(idx_ji, idx_ij);

                    // Check symmetry before averaging
                    double asymmetry = std::abs(h_ij - h_ji);
                    if (asymmetry > max_asymmetry)
                        max_asymmetry = asymmetry;
                    if (asymmetry > 1e-8)
                        asymmetric_elements++;

                    // Symmetrize by averaging
                    double symmetric_value = (h_ij + h_ji) / 2.0;
                    m_hessian(idx_ij, idx_ji) = symmetric_value;
                    m_hessian(idx_ji, idx_ij) = symmetric_value;
                }
            }
        }
    }

    // Report symmetry analysis
    if (m_verbosity >= 2) {
        CurcumaLogger::param("Maximum asymmetry", std::to_string(max_asymmetry) + " Eh/Bohr" SYM_SQ);
        if (asymmetric_elements > 0) {
            CurcumaLogger::param("Asymmetric elements", std::to_string(asymmetric_elements));
        }
        if (max_asymmetry > 1e-6) {
            CurcumaLogger::warn("Significant Hessian asymmetry detected - may indicate numerical issues");
        }
    }
}

/**
 * @brief Analytic Hessian for -method hf (closed-shell RHF), Claude Generated (Nov 2026)
 *
 * One SCF with gradient at the reference geometry (tight orbital convergence), then
 * QMEngine::computeHessian: second-derivative integrals contracted with the density plus the orbital response
 * from the coupled-perturbed HF equations (Pople et al. 1979; derivation in qm_hessian.cpp and
 * docs/QM_HF_HESSIAN.md). The engine returns Eh/Bohr^2; this class keeps m_hessian in Eh/Angstrom^2 (the unit of
 * the finite-difference paths, converted by ConvertHessian), hence the division by au^2 (au = Bohr in Angstrom).
 * @return false when the method is not hf or the analytic code refuses the case; the caller then runs the
 *         numerical Hessian.
 */
bool Hessian::CalculateHessianAnalytic()
{
    std::string method_lc = m_method;
    std::transform(method_lc.begin(), method_lc.end(), method_lc.begin(), ::tolower);
    if (method_lc != "hf") {
        CurcumaLogger::warn("-hessian.analytic: available for -method hf only, not '" + m_method
                            + "'; using the numerical Hessian");
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    EnergyCalculator energy(m_method, m_controller);
    energy.setVerbosity(0);
    energy.setParameter(m_parameter);
    energy.setMolecule(m_molecule.getMolInfo());
    energy.CalculateEnergy(true);
    CurcumaLogger::set_verbosity(m_verbosity);
    if (energy.Error()) {
        CurcumaLogger::warn("-hessian.analytic: reference calculation failed (" + energy.ErrorMessage()
                            + "); using the numerical Hessian");
        return false;
    }
    auto* qm = dynamic_cast<QMMethod*>(energy.Interface());
    if (!qm || !qm->engine()) {
        CurcumaLogger::warn("-hessian.analytic: method object is not the native QM engine; using the numerical Hessian");
        return false;
    }
    qmhess::HessianOptions opt;
    opt.cphf_threshold = m_cphf_threshold;
    opt.cphf_max_iterations = m_cphf_max_iterations;
    qmhess::HessianInfo info;
    Matrix hb;
    if (!qm->engine()->computeHessian(opt, hb, info)) {
        CurcumaLogger::warn(info.error + "; using the numerical Hessian");
        return false;
    }
    const double au = CurcumaUnit::Legacy::au;
    m_hessian = hb / (au * au);  // Eh/Bohr^2 -> Eh/Angstrom^2
    const double t_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (m_verbosity >= 1) {
        CurcumaLogger::result(fmt::format("Analytic RHF Hessian (closed shell, CPHF): {:.1f} ms", t_ms));
        CurcumaLogger::param("CPHF iterations (max over 3N)", std::to_string(info.cphf_iterations));
        CurcumaLogger::param("CPHF max residual", fmt::format("{:.2e} Eh", info.cphf_residual));
        CurcumaLogger::param("Response J/K builds", std::to_string(info.jk_builds));
        CurcumaLogger::param("Maximum asymmetry", fmt::format("{:.2e} Eh/Bohr^2 (before symmetrisation)", info.max_asymmetry));
        CurcumaLogger::param("Time", fmt::format("{:.1f} ms (SCF + gradient + Hessian; 1e {:.1f}, 2e {:.1f}, CPHF {:.1f})",
                                                  t_ms, info.t_1e_ms, info.t_2e_ms, info.t_cphf_ms));
    }
    return true;
}

void Hessian::CalculateHessianNumerical()
{
    m_hessian = Eigen::MatrixXd::Ones(3 * m_molecule.AtomCount(), 3 * m_molecule.AtomCount());

    CxxThreadPool* pool = new CxxThreadPool;
    pool->setActiveThreadCount(m_threads);
    if (m_verbosity == 0) {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::None);
    } else {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::Continously);
        CurcumaLogger::info("Starting full numerical Hessian calculation");
        CurcumaLogger::param("Total energy evaluations", std::to_string(m_molecule.AtomCount() * m_molecule.AtomCount() * 9));
        CurcumaLogger::param("Finite difference step", std::to_string(m_finite_diff_step) + " Bohr");
    }

    for (/*const auto i : m_atoms_i */ int i = 0; i < m_molecule.AtomCount(); ++i) {
        for (/*const auto j : m_atoms_j */ int j = 0; j < m_molecule.AtomCount(); ++j) {
            for (int xi = 0; xi < 3; ++xi)
                for (int xj = 0; xj < 3; ++xj) {
                    HessianThread* thread = new HessianThread(m_controller, i, j, xi, xj, true);
                    thread->setMolecule(m_molecule);
                    thread->setParameter(m_parameter);
                    pool->addThread(thread);
                }
        }
    }
    pool->DynamicPool(2);
    pool->StartAndWait();
    for (auto* t : pool->getFinishedThreads()) {
        HessianThread* thread = static_cast<HessianThread*>(t);
        m_hessian(3 * thread->I() + thread->XI(), 3 * thread->J() + thread->XJ()) *= thread->DD();
    }

    delete pool;
}

void Hessian::CalculateHessianSemiNumerical()
{
    m_hessian = Eigen::MatrixXd::Zero(3 * m_molecule.AtomCount(), 3 * m_molecule.AtomCount());

    CxxThreadPool* pool = new CxxThreadPool;
    pool->setActiveThreadCount(m_threads);
    if (m_verbosity == 0) {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::None);
    } else {
        pool->setProgressBar(CxxThreadPool::ProgressBarType::Continously);
        CurcumaLogger::info("Starting seminumerical Hessian calculation");
        CurcumaLogger::param("Total gradient evaluations", std::to_string(m_molecule.AtomCount() * 3 * 2));
        CurcumaLogger::param("Finite difference step", std::to_string(m_finite_diff_step) + " Bohr");
    }

    for (/*auto int i : m_atoms_i */ int i = 0; i < m_molecule.AtomCount(); ++i) {
        for (int xi = 0; xi < 3; ++xi) {
            HessianThread* thread = new HessianThread(m_controller, i, 0, xi, 0, false);
            thread->setMolecule(m_molecule);
            thread->setParameter(m_parameter);
            pool->addThread(thread);
        }
    }
    pool->DynamicPool(2);
    pool->StartAndWait();

    for (auto* t : pool->getFinishedThreads()) {
        HessianThread* thread = static_cast<HessianThread*>(t);
        int i = thread->I();
        int xi = thread->XI();
        Matrix gradient = thread->Gradient();
        for (int j = 0; j < gradient.rows(); ++j) {
            for (int k = 0; k < gradient.cols(); ++k) {
                m_hessian(3 * i + xi, 3 * j + k) = thread->Gradient()(j, k);
            }
        }
    }

    // Symmetrize Hessian matrix (seminumerical method)
    double max_asymmetry = 0.0;

    for (int i = 0; i < m_molecule.AtomCount(); ++i) {
        for (int j = 0; j < m_molecule.AtomCount(); ++j) {
            for (int xi = 0; xi < 3; ++xi) {
                for (int xj = 0; xj < 3; ++xj) {
                    int idx_ij = 3 * i + xi;
                    int idx_ji = 3 * j + xj;

                    double h_ij = m_hessian(idx_ij, idx_ji);
                    double h_ji = m_hessian(idx_ji, idx_ij);

                    // Check symmetry
                    double asymmetry = std::abs(h_ij - h_ji);
                    if (asymmetry > max_asymmetry)
                        max_asymmetry = asymmetry;

                    // Symmetrize by averaging
                    double symmetric_value = (h_ij + h_ji) / 2.0;
                    m_hessian(idx_ij, idx_ji) = symmetric_value;
                    m_hessian(idx_ji, idx_ij) = symmetric_value;
                }
            }
        }
    }

    // Report symmetry for seminumerical method
    if (m_verbosity >= 2) {
        CurcumaLogger::param("Matrix symmetry check", "Max asymmetry: " + std::to_string(max_asymmetry) + " Eh/Bohr" SYM_SQ);
    }
    delete pool;
}
