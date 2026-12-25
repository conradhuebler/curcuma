/*
 * < Unified Energy and Gradient Calculator Implementation >
 * Copyright (C) 2022 - 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * Claude Generated: Big-Bang refactoring to unified ComputationalMethod interface
 */

#include "energycalculator.h"
#include "src/core/gpu_fallback.h"
#include "energy_calculators/ff_methods/forcefield_method.h"
#include "energy_calculators/ff_methods/gfnff.h"  // N2: GFNFF::updateCell in setUnitCell()
#include "energy_calculators/qm_methods/native_xtb_method.h"  // WP-PERIODIC-XTB P4: virial and cell update of gfn1/gfn2
#include "energy_calculators/qm_methods/qm_method.h"  // QM_PERIODIC V1: virial and cell update of the native hf/DFT
#include "gpu_device_pool.h"
#include "energy_calculators/gpu_plugin.h"
#include "src/tools/general.h"
#include "src/core/curcuma_logger.h"
#include "config_manager.h"
#include <algorithm>

#include <iostream>
#include <cmath>
#include <fmt/format.h>

// =================================================================================
// Constructors and Initialization
// =================================================================================

// JSON-based constructors (backward compatible) - delegate to ConfigManager versions
// WP6/CLI plumbing fix (May 2026): inject method-specific sub-scopes (gfnff,
// eeq_solver, xtb, …) into m_controller after ConfigManager initialization, then
// rebuild the method. ConfigManager("energycalculator", controller) only carries
// the energycalculator scope; method-specific sub-objects are otherwise dropped
// before reaching MethodFactory.
// The scope list lives in MethodFactory::methodParameterScopes() (single source of truth).


bool EnergyCalculator::isMethodScope(const std::string& key)
{
    for (const std::string& scope : MethodFactory::methodParameterScopes()) {
        if (key == scope)
            return true;
    }
    return false;
}

EnergyCalculator::EnergyCalculator(const std::string& method, const json& controller)
    : m_method_name(method)
    , m_basename("")
    , m_energy(0.0)
{
    // D-1 (Claude Generated): pass the raw controller so method sub-scopes that
    // ConfigManager would strip are re-merged BEFORE the single createMethod —
    // the previous reattachMethodScopes() path built the method a second time.
    initializeCommonFromConfig(ConfigManager("energycalculator", controller), &controller);
}

EnergyCalculator::EnergyCalculator(const std::string& method, const json& controller, const std::string& basename)
    : m_method_name(method)
    , m_basename(basename)
    , m_energy(0.0)
{
    initializeCommonFromConfig(ConfigManager("energycalculator", controller), &controller);
}

// ConfigManager-based constructors (new, preferred) - Claude Generated: Phase 3C
EnergyCalculator::EnergyCalculator(const std::string& method, const ConfigManager& config)
    : m_method_name(method)
    , m_basename("")
    , m_energy(0.0)
{
    initializeCommonFromConfig(config);
}

EnergyCalculator::EnergyCalculator(const std::string& method, const ConfigManager& config, const std::string& basename)
    : m_method_name(method)
    , m_basename(basename)
    , m_energy(0.0)
{
    initializeCommonFromConfig(config);
}

EnergyCalculator::~EnergyCalculator() {
    // Smart pointers handle cleanup automatically
    // No need for manual method cleanup
}

// Claude Generated: Phase 3C - ConfigManager-based initialization
void EnergyCalculator::initializeCommonFromConfig(const ConfigManager& config, const json* raw_controller) {
    // Only show initialization info if verbosity is high enough
    if (getEffectiveVerbosity() >= 2) {
        CurcumaLogger::info("Initializing EnergyCalculator (ConfigManager)");
        CurcumaLogger::param("method", m_method_name);
    }

    if (getEffectiveVerbosity() >= 3) {
        CurcumaLogger::info("=== EnergyCalculator Initialization Debug (ConfigManager) ===");
        CurcumaLogger::param("method_name", m_method_name);
        CurcumaLogger::param("basename", m_basename);
        CurcumaLogger::param("verbosity_override", m_verbosity_override);
    }

    // Store configuration
    m_controller = config.exportConfig();  // Export for compatibility with existing code

    // D-1 (Claude Generated): re-attach method sub-scopes that the "energycalculator"
    // ConfigManager strips (gfnff, xtb, eeq_solver, …) so createMethod below sees them
    // on the first (and only) build. Previously this was a post-construction
    // reattachMethodScopes() that rebuilt the whole method a second time.
    if (raw_controller && raw_controller->is_object()) {
        for (const std::string& scope : MethodFactory::methodParameterScopes()) {
            if (raw_controller->contains(scope) && !m_controller.contains(scope))
                m_controller[scope] = (*raw_controller)[scope];
        }
    }

    if (getEffectiveVerbosity() >= 3) {
        CurcumaLogger::param_table(m_controller, "EnergyCalculator Configuration");
    }

    // Extract common parameters from ConfigManager
    if (m_controller.contains("param_file")) {
        m_parameter["param_file"] = m_controller["param_file"];
        if (getEffectiveVerbosity() >= 2) {
            CurcumaLogger::param("param_file", m_controller["param_file"].get<std::string>());
        }
    }

    if (m_controller.contains("geometry_file")) {
        m_geometry_file = m_controller["geometry_file"];
        if (getEffectiveVerbosity() >= 2) {
            CurcumaLogger::param("geometry_file", m_geometry_file);
        }
    }

    if (!m_basename.empty()) {
        m_geometry_file = m_basename + ".xyz";
        if (getEffectiveVerbosity() >= 2) {
            CurcumaLogger::param("auto_geometry_file", m_geometry_file);
        }
    }

    // Extract multiplicity and other settings
    m_mult = (m_controller.contains("multi") && !m_controller["multi"].is_null()) ? m_controller.value("multi", 1) : 1;
    if (getEffectiveVerbosity() >= 2) {
        CurcumaLogger::param("multiplicity", m_mult);
    }

    if (getEffectiveVerbosity() >= 3) {
        CurcumaLogger::info("Creating computational method using MethodFactory...");
    }

    // Create computational method using factory
    if (!createMethod(m_method_name, m_controller)) {
        m_error = true;
        // Keep the factory's reason (unknown name, missing provider, ...) visible to the user.
        if (m_error_message.empty())
            m_error_message = fmt::format("Failed to create method: {}", m_method_name);
        CurcumaLogger::error("Failed to create computational method: " + m_method_name
                             + " -- " + m_error_message);
        return;
    }

    CurcumaLogger::success("EnergyCalculator initialized successfully");
    CurcumaLogger::param("actual_method", m_method_name);
}

// Backward compatible wrapper - delegates to ConfigManager version
void EnergyCalculator::initializeCommon(const json& controller) {
    initializeCommonFromConfig(ConfigManager("energycalculator", controller), &controller);
}

bool EnergyCalculator::createMethod(const std::string& method_name, const json& config) {
    CurcumaLogger::info("Creating computational method");
    CurcumaLogger::param("requested_method", method_name);
    m_requested_method_name = method_name;
    
    try {
        // Prepare configuration for method creation
        json method_config = config;
        method_config["method"] = method_name;

        // Claude Generated (Sep 2026, multi-GPU case A): a batch worker holding a GPU lease
        // pins its method to the leased device (see src/core/gpu_device_pool.h).
        if (curcuma::leasedGpuDevice() >= 0) {
            method_config["gpu_device"] = curcuma::leasedGpuDevice();
        } else if (!method_config.contains("gpu_device")
                   && curcuma::GpuDevicePool::instance().active()) {
            // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md G2-2): a single calculation
            // with -gpu_devices runs on the first listed device, not on device 0 - otherwise
            // "-gpu_devices 2,3" still put the calculation (and all its dense matrices) on 0.
            // gpu_device_auto tells the backends this was not an explicit -gpu_device.
            const auto devs = curcuma::GpuDevicePool::instance().devices();
            if (!devs.empty()) {
                method_config["gpu_device"] = devs.front();
                method_config["gpu_device_auto"] = true;
            }
        }
        method_config["multiplicity"] = m_mult;
        
        // Add geometry file for parameter caching
        if (!m_geometry_file.empty()) {
            method_config["geometry_file"] = m_geometry_file;
        }
        if (!m_basename.empty()) {
            method_config["basename"] = m_basename;
        }
        
        if (getEffectiveVerbosity() >= 3) {
            CurcumaLogger::info("Method configuration prepared:");
            CurcumaLogger::param_table(method_config, "Method Configuration");
        }
        
        // Use MethodFactory to create appropriate method
        CurcumaLogger::info("Calling MethodFactory::create...");
        m_method = MethodFactory::create(method_name, method_config);
        
        if (!m_method) {
            handleMethodError("method creation via factory");
            return false;
        }
        
        // Store actual method name (may differ from input due to resolution)
        m_method_name = m_method->getMethodName();
        
        // Configure threading if specified
        if (config.contains("threads")) {
            int threads = config["threads"];
            m_method->setThreadCount(threads);
        }
        
        ClearError();

        // Track GPU fallback: user explicitly requested a GPU backend (cuda/rocm/
        // vulkan) whose plugin is not present. "auto" is best-effort and never
        // warns. Claude Generated (June 2026): generalised from CUDA-only.
        {
            std::string gpu_req = config.value("gpu", "none");
            std::transform(gpu_req.begin(), gpu_req.end(), gpu_req.begin(), ::tolower);
            const bool explicit_gpu = (gpu_req == "cuda" || gpu_req == "rocm" || gpu_req == "vulkan" || gpu_req == "sycl");
            // Sep 2026: every GPU backend is a dlopen plugin (libcurcuma_<backend>.so next to
            // the executable), so availability is a runtime probe, not a compile-time macro.
            const bool have_backend = explicit_gpu && gpu_plugin::available(gpu_req);
            if (explicit_gpu && !have_backend) {
                m_gpu_fallback = true;
            }
        }

        return true;
        
    } catch (const MethodCreationException& e) {
        m_error = true;
        m_error_message = fmt::format("Method creation failed: {}", e.what());
        return false;
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("method creation: {}", e.what()));
        return false;
    }
}

// =================================================================================
// Molecular Setup and Geometry Management
// =================================================================================

void EnergyCalculator::setMolecule(const Mol& mol) {
    CurcumaLogger::info("Setting molecule in EnergyCalculator");
    CurcumaLogger::param("atoms", mol.m_number_atoms);
    CurcumaLogger::param("charge", mol.m_charge);
    CurcumaLogger::param("spin", mol.m_spin);
    
    if (!m_method) {
        CurcumaLogger::error("No computational method available for setMolecule");
        handleMethodError("no method available for setMolecule");
        return;
    }
    
    try {
        m_mol = mol;
        m_atoms = mol.m_number_atoms;
        
        // Initialize gradient matrix
        m_gradient = Matrix::Zero(m_atoms, 3);
        
        if (getEffectiveVerbosity() >= 3) {
            CurcumaLogger::info("Calling computational method setMolecule...");
        }
        
        // Claude Generated (Nov 2026, A3b): the GPU GFN-FF paths (CUDA, ROCm, Vulkan) have no minimum image
        // (device pair builders, EEQ matrix), so a periodic cell would give a wrong energy without a message.
        // Swap to the CPU method BEFORE the device setup; counted GPU fallback, -gpu_strict true stops here.
        bool periodic_cpu_swap = MethodFactory::periodicCellNeedsCpu(mol, *m_method);
        // Claude Generated (Nov 2026, WP-PERIODIC-XTB P5): the native gfn1/gfn2 device paths (CUDA, ROCm, Vulkan)
        // build S/H0, gamma and the multipoles without lattice images, so a cell on the GPU would be the vacuum
        // energy without a message. Same pattern as the GFN-FF guard: counted fallback to the CPU method.
        if (!periodic_cpu_swap && mol.m_has_pbc) {
            std::string gpu = m_controller.is_object() ? m_controller.value("gpu", std::string("none")) : std::string("none");
            std::string name = m_requested_method_name;
            std::transform(gpu.begin(), gpu.end(), gpu.begin(), ::tolower);
            std::transform(name.begin(), name.end(), name.begin(), ::tolower);
            // WP-PERIODIC-XTB G1: CUDA keeps its backend (host-built periodic matrices, device-resident SCF,
            // XtbGpuComputationalMethod sets XTB::setPeriodicDeviceScf); ROCm too since Nov 24, 2026 (ROCm parity A3,
            // XtbHipComputationalMethod); Vulkan is not ported and swaps.
            if (gpu != "none" && gpu != "cuda" && gpu != "rocm" && !gpu.empty() && (name == "gfn1" || name == "gfn2")) {
                CurcumaLogger::warn("periodic cell set: the native " + name + " " + gpu + " path has no lattice images, using the CPU");
                curcuma::reportGpuFallback("native xTB: periodic cell set, " + gpu + " path has no lattice images, calculation on the CPU",
                                           fmt::format("{} atoms", mol.m_number_atoms));
                periodic_cpu_swap = true;
            }
        }
        if (periodic_cpu_swap) {
            json cpu_config = m_controller;
            cpu_config["gpu"] = "none";
            if (!createMethod(m_requested_method_name, cpu_config)) {
                CurcumaLogger::error("Failed to create the CPU method after the GPU fallback (periodic cell)");
                handleMethodError("createMethod for CPU method after GPU fallback (periodic cell)");
                return;
            }
        }

        // Set molecule in computational method
        if (!m_method->setMolecule(mol)) {
            CurcumaLogger::error("Failed to set molecule in computational method");
            handleMethodError("setMolecule in computational method");
            return;
        }
        
        // Claude Generated (Oct 2026): a GPU GFN-FF wrapper does not apply the CPU charge rule
        // frag_charge_model ensemble (net charge on several fragments). It says so after its setup
        // (requestsCpuFallback()); the calculation then runs on the CPU method, counted like every
        // other GPU fallback (-gpu_strict true stops here). -gfnff.frag_charge_model reference keeps
        // the GPU, with the same rule on both sides.
        if (m_method->requestsCpuFallback()) {
            json cpu_config = m_controller;
            cpu_config["gpu"] = "none";
            const std::string why = m_method->cpuFallbackReason();
            curcuma::reportGpuFallback(!why.empty() ? why
                                       : "GFN-FF: charged system with several fragments needs frag_charge_model ensemble, "
                                         "calculation on the CPU",
                                       // Nov 2026: the solvent hint only where the reason is the solvent (rev, cation, ... give their own);
                                       // the reference hint only for the charge rule (GPU frag-charge placement text)
                                       !why.empty() ? (why.find("olv") != std::string::npos
                                                           ? fmt::format("{} atoms; -gfnff.solvent none keeps the GPU", mol.m_number_atoms)
                                                           : fmt::format("{} atoms", mol.m_number_atoms))
                                                    : fmt::format("{} atoms, charge {}; -gfnff.frag_charge_model reference keeps the GPU",
                                                                  mol.m_number_atoms, mol.m_charge));
            if (!createMethod(m_requested_method_name, cpu_config) || !m_method->setMolecule(mol)) {
                CurcumaLogger::error("Failed to set molecule in the CPU method after the GPU fallback");
                handleMethodError("setMolecule in CPU method after GPU fallback");
                return;
            }
            CurcumaLogger::info(!why.empty() ? why + " - CPU method used"
                : std::string("GFN-FF: charged system with several fragments, GPU path does not apply frag_charge_model "
                              "ensemble - CPU method used (-gfnff.frag_charge_model reference keeps the GPU)"));
        }

        m_initialized = true;
        ClearError();

        if (getEffectiveVerbosity() >= 1) {
            CurcumaLogger::success(fmt::format("Molecule set: {} atoms, method: {}", m_atoms, m_method_name));
        }

    } catch (const std::exception& e) {
        // Claude Generated (Nov 2026): print the set-up error itself; before, only the later generic
        // "CalculateEnergy called before proper initialization" reached the terminal.
        CurcumaLogger::error(fmt::format("Method set-up failed: {}", e.what()));
        handleMethodError(fmt::format("setMolecule: {}", e.what()));
    }
}

void EnergyCalculator::updateGeometry(const double* coord) {
    if (!m_initialized) {
        handleMethodError("updateGeometry called before setMolecule");
        return;
    }
    
    try {
        // Convert coordinates to Matrix format
        Matrix geometry = Matrix::Zero(m_atoms, 3);
        convertCoordinates(coord, geometry);
        
        // Update in computational method
        if (!m_method->updateGeometry(geometry)) {
            handleMethodError("updateGeometry in computational method");
            return;
        }
        
        // Store updated geometry
        m_mol.m_geometry = geometry;
        ClearError();
        
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("updateGeometry: {}", e.what()));
    }
}

void EnergyCalculator::updateGeometry(const std::vector<double>& geometry) {
    if (!m_initialized) {
        handleMethodError("updateGeometry called before setMolecule");
        return;
    }
    
    try {
        // Convert coordinates to Matrix format
        Matrix coord_matrix = Matrix::Zero(m_atoms, 3);
        convertCoordinates(geometry, coord_matrix);
        
        // Update in computational method
        if (!m_method->updateGeometry(coord_matrix)) {
            handleMethodError("updateGeometry in computational method");
            return;
        }
        
        // Store updated geometry
        m_mol.m_geometry = coord_matrix;
        ClearError();
        
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("updateGeometry: {}", e.what()));
    }
}

void EnergyCalculator::updateGeometry(const Matrix& geometry) {
    if (!m_initialized) {
        handleMethodError("updateGeometry called before setMolecule");
        return;
    }
    
    try {
        // Update in computational method
        if (!m_method->updateGeometry(geometry)) {
            handleMethodError("updateGeometry in computational method");
            return;
        }
        
        // Store updated geometry
        m_mol.m_geometry = geometry;
        ClearError();
        
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("updateGeometry: {}", e.what()));
    }
}

void EnergyCalculator::updateGeometry(const Eigen::VectorXd& geometry) {
    if (!m_initialized) {
        handleMethodError("updateGeometry called before setMolecule");
        return;
    }
    
    try {
        // Convert coordinates to Matrix format
        Matrix coord_matrix = Matrix::Zero(m_atoms, 3);
        convertCoordinates(geometry, coord_matrix);
        
        // Update in computational method
        if (!m_method->updateGeometry(coord_matrix)) {
            handleMethodError("updateGeometry in computational method");
            return;
        }
        
        // Store updated geometry
        m_mol.m_geometry = coord_matrix;
        ClearError();
        
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("updateGeometry: {}", e.what()));
    }
}

// =================================================================================
// Energy and Gradient Calculations
// =================================================================================

double EnergyCalculator::CalculateEnergy(bool gradient)
{
    if (getEffectiveVerbosity() >= 2) {
        CurcumaLogger::info("Starting energy calculation");
        CurcumaLogger::param("gradient", gradient);
        CurcumaLogger::param("method", m_method ? m_method->getMethodName() : "null");
    }

    if (!m_initialized || !m_method) {
        if (m_error && !m_error_message.empty())  // Claude Generated (Nov 2026): the reason of the failed set-up
            CurcumaLogger::error(m_error_message);
        CurcumaLogger::error("CalculateEnergy called before proper initialization");
        CurcumaLogger::param("initialized", m_initialized);
        CurcumaLogger::param("method_available", m_method != nullptr);
        handleMethodError("CalculateEnergy called before proper initialization");
        return 0.0;
    }
    
    try {
        ClearError();

        if (getEffectiveVerbosity() >= 3) {
            CurcumaLogger::info("Calling computational method calculateEnergy...");
        }

        // Temporarily override the verbosity for the submodule calculation. Claude
        // Generated (Sep 2026): this must act on the per-THREAD level (llm-core WP4 made
        // the thread override shadow the process default), otherwise a run whose thread
        // level is set (every CurcumaMethod sets it) sees no effect here at all — the
        // MD path then either floods (calculator at the run's level) or, when a nested
        // silent helper left the thread level at 0, mutes the run's own messages.
        const int saved_thread_verbosity = CurcumaLogger::thread_verbosity();
        const int saved_warn_floor = CurcumaLogger::thread_warn_floor();
        if (m_verbosity_override >= 0) {
            CurcumaLogger::set_thread_verbosity(m_verbosity_override);
        }
        if (m_warn_verbosity >= 0) {
            CurcumaLogger::set_thread_warn_floor(m_warn_verbosity);
        }

        // Perform calculation using computational method
        m_energy = m_method->calculateEnergy(gradient);

        // Restore the thread level that was in force before the call
        CurcumaLogger::set_thread_verbosity(saved_thread_verbosity);
        CurcumaLogger::set_thread_warn_floor(saved_warn_floor);

        if (getEffectiveVerbosity() >= 3) {
            CurcumaLogger::info("Energy calculation completed");
        }

        // Check for method-specific errors
        if (m_method->hasError()) {
            CurcumaLogger::error("Method reported error after calculation");
            CurcumaLogger::error("Method error: " + m_method->getErrorMessage());
            m_error = true;
            m_error_message = fmt::format("Method error: {}", m_method->getErrorMessage());
            return 0.0;
        }
        
        // Get gradient if requested
        if (gradient) {
            m_method->copyGradientTo(m_gradient);
        }
        // Claude Generated (Dec 4, 2026, docs/REV_GFNFF_REACT_GPU.md): CURCUMA_ENERGY_TRACE=1 prints the energy and the
        // largest gradient component of every call at full precision on stderr (CPU/GPU trajectory comparison; the MD
        // status line and CSV carry 6 decimals). Output only, read once.
        {
            static const bool etrace = [] { const char* e = std::getenv("CURCUMA_ENERGY_TRACE"); return e && *e && *e != '0'; }();
            if (etrace) {
                double gmax = 0.0;
                if (gradient && m_gradient.size() > 0)
                    gmax = m_gradient.cwiseAbs().maxCoeff();
                fmt::print(stderr, "ETRACE {:.15e} {:.15e}\n", m_energy, gmax);
                if (std::getenv("CURCUMA_ENERGY_TRACE")[0] == '2')   // per-term split as well (one JSON line)
                    fmt::print(stderr, "ETERMS {}\n", m_method->getEnergyDecomposition().dump());
            }
        }

        // Check for NaN/Inf values.
        // Claude Generated (Jul 2026, F1): distinguish energy-NaN (fatal — return 0.0)
        // from gradient-only-NaN (energy is still valid). Previously ANY NaN in energy OR
        // gradient returned 0.0, which lied to the caller: a single near-collinear angle
        // produced a NaN gradient but a finite, correct energy, and the 0.0 substitution
        // made optimizers/MD converge against a fabricated energy with no diagnostic.
        // Now: energy-NaN -> return 0.0 + error (unchanged); gradient-NaN-only -> return
        // the finite m_energy + error log, so the energy is honest and the caller can
        // detect the invalid gradient via hasError()/m_containsNaN.
        const bool energy_nan = std::isnan(m_energy) || std::isinf(m_energy);
        bool grad_nan = false;
        if (gradient && m_gradient.size() > 0) {
            for (int i = 0; i < m_gradient.rows() && !grad_nan; ++i)
                for (int j = 0; j < m_gradient.cols(); ++j)
                    if (std::isnan(m_gradient(i, j)) || std::isinf(m_gradient(i, j))) {
                        grad_nan = true;
                        break;
                    }
        }
        // Claude Generated (Jul 2026): rate-limit both messages. A line search re-enters the same
        // pathological geometry up to max_line_search times, so ONE bad structure in a batch printed
        // 20 identical lines; a ConfSearch cycle drowned in them. The state (m_containsNaN, m_error)
        // is set every time regardless -- only the printing is throttled.
        if (energy_nan) {
            m_containsNaN = true;
            ++m_nan_energy_reports;
            if (m_nan_energy_reports == 1 || getEffectiveVerbosity() >= 2)
                CurcumaLogger::error(fmt::format(
                    "NaN/Inf in {} energy - returning 0.0",
                    m_method_name));
            else if (m_nan_energy_reports == 2)
                CurcumaLogger::warn(fmt::format(
                    "NaN/Inf in {} energy: further occurrences on this structure are silent "
                    "(raise -verbosity to 2 to see them all)",
                    m_method_name));
            handleMethodError("NaN values detected in energy");
            return 0.0;
        }
        if (grad_nan) {
            m_containsNaN = true;
            ++m_nan_gradient_reports;
            if (m_nan_gradient_reports == 1 || getEffectiveVerbosity() >= 2)
                CurcumaLogger::error(fmt::format(
                    "NaN/Inf in {} gradient - energy {:.8f} Eh is finite and returned, "
                    "but the gradient is invalid (optimization/MD should abort or restart)",
                    m_method_name, m_energy));
            // Do NOT substitute 0.0 for a valid energy. Mark error state so callers
            // checking hasError()/m_containsNaN can refuse to use the gradient.
            m_error = true;
            m_error_message = "NaN/Inf in gradient (energy finite)";
        }

        const int energy_min = m_is_iterative ? 2 : 1;
        if (getEffectiveVerbosity() >= energy_min) {
            CurcumaLogger::energy_abs(m_energy, fmt::format("{} Final Energy", m_method_name));
        }

        // Final warning if GPU was requested but fell back to CPU
        if (m_gpu_fallback && !m_gpu_fallback_warned) {
            CurcumaLogger::warn("Calculation completed on CPU. The requested -gpu backend "
                                "was not compiled into this build.");
            m_gpu_fallback_warned = true;
        }

        return m_energy;
        
    } catch (const std::exception& e) {
        handleMethodError(fmt::format("CalculateEnergy: {}", e.what()));
        return 0.0;
    }
}

const Matrix& EnergyCalculator::Gradient() const {
    // Return cached gradient by reference (populated in CalculateEnergy).
    // Claude Generated (March 2026): Returns const ref instead of copy to
    // avoid heap allocation — CUDA corrupts C++ heap metadata.
    return m_gradient;
}

Eigen::MatrixXd EnergyCalculator::NumGrad() {
    if (!m_initialized || !m_method) {
        return Eigen::MatrixXd::Zero(1, 3);
    }

    try {
        // Numerical gradient calculation using finite differences
        // Claude Generated (Feb 21, 2026): Added verbosity output for debugging
        Eigen::MatrixXd gradient = Eigen::MatrixXd::Zero(m_atoms, 3);
        double dx = 1e-5; // Step size in Angstrom (更适合 Bohr units)

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("EnergyCalculator::NumGrad - Computing numerical gradient");
            CurcumaLogger::param("step_size", fmt::format("{:.2e} Angstrom", dx));
            CurcumaLogger::param("n_atoms", std::to_string(m_atoms));
            CurcumaLogger::param("n_evaluations", std::to_string(2 * m_atoms * 3));
        }

        double E1, E2;
        Matrix current_geometry = m_mol.m_geometry;

        for (int i = 0; i < m_atoms; ++i) {
            for (int j = 0; j < 3; ++j) {
                // Forward step
                Matrix geom_forward = current_geometry;
                geom_forward(i, j) += dx;
                updateGeometry(geom_forward);
                E1 = CalculateEnergy(false);

                // Backward step
                Matrix geom_backward = current_geometry;
                geom_backward(i, j) -= dx;
                updateGeometry(geom_backward);
                E2 = CalculateEnergy(false);

                // Central difference
                gradient(i, j) = (E1 - E2) / (2 * dx);
            }
        }

        // Restore original geometry
        updateGeometry(current_geometry);

        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::result_fmt("Numerical gradient computed: norm = {:.6e}", gradient.norm());
        }

        return gradient;

    } catch (const std::exception& e) {
        handleMethodError(fmt::format("numerical gradient: {}", e.what()));
        return Eigen::MatrixXd::Zero(m_atoms, 3);
    }
}

// =================================================================================
// Property Access Methods
// =================================================================================

Vector EnergyCalculator::Charges() const {
    if (!m_method) {
        return Vector::Zero(m_atoms);
    }
    
    try {
        return m_method->getCharges();
    } catch (const std::exception& e) {
        return Vector::Zero(m_atoms);
    }
}

Position EnergyCalculator::Dipole() const {
    if (!m_method) {
        return Position{0.0, 0.0, 0.0};
    }
    
    try {
        return m_method->getDipole();
    } catch (const std::exception& e) {
        return Position{0.0, 0.0, 0.0};
    }
}

std::vector<std::vector<double>> EnergyCalculator::BondOrders() const {
    if (!m_method) {
        return std::vector<std::vector<double>>{{}};
    }
    
    try {
        Vector bond_orders = m_method->getBondOrders();
        // Convert Vector to nested vector format for compatibility
        std::vector<std::vector<double>> result;
        if (bond_orders.size() > 0) {
            result.push_back(std::vector<double>(bond_orders.data(), 
                                               bond_orders.data() + bond_orders.size()));
        }
        return result;
    } catch (const std::exception& e) {
        return std::vector<std::vector<double>>{{}};
    }
}

Vector EnergyCalculator::Energies() const {
    if (!m_method) {
        return Vector{};
    }
    
    try {
        return m_method->getOrbitalEnergies();
    } catch (const std::exception& e) {
        return Vector{};
    }
}

Vector EnergyCalculator::OrbitalOccuptations() const {
    if (!m_method) {
        return Vector{};
    }
    
    try {
        return m_method->getOrbitalOccupations();
    } catch (const std::exception& e) {
        return Vector{};
    }
}

int EnergyCalculator::NumElectrons() const {
    if (!m_method) {
        return 0;
    }
    
    try {
        return m_method->getNumElectrons();
    } catch (const std::exception& e) {
        return 0;
    }
}

// =================================================================================
// Error Handling and Status
// =================================================================================

std::string EnergyCalculator::ErrorMessage() const {
    if (m_method && m_method->hasError()) {
        return fmt::format("EnergyCalculator: {} | Method: {}", 
                          m_error_message, m_method->getErrorMessage());
    }
    return m_error_message;
}

void EnergyCalculator::ClearError() {
    m_error = false;
    m_error_message.clear();
    m_containsNaN = false;
    
    if (m_method) {
        m_method->clearError();
    }
}

// =================================================================================
// Configuration and Parameters
// =================================================================================

void EnergyCalculator::setGeometryFile(const std::string& filename) {
    m_geometry_file = filename;
    if (m_method) {
        json params = m_method->getParameters();
        params["geometry_file"] = filename;
        m_method->setParameters(params);
    }
}

void EnergyCalculator::setBasename(const std::string& basename) {
    m_basename = basename;
    m_geometry_file = basename + ".xyz";
}

void EnergyCalculator::setThreadCount(int threads) {
    if (m_method) {
        m_method->setThreadCount(threads);
    }
}

std::string EnergyCalculator::getMethodName() const {
    if (m_method) {
        return m_method->getMethodName();
    }
    return m_method_name;
}

bool EnergyCalculator::isThreadSafe() const {
    if (m_method) {
        return m_method->isThreadSafe();
    }
    return false;
}

// =================================================================================
// Static Methods
// =================================================================================

void EnergyCalculator::PrintAvailableMethods() {
    MethodFactory::printAvailableMethods();
}

// =================================================================================
// Advanced Features
// =================================================================================

bool EnergyCalculator::SaveToFile(const std::string& filename) const {
    if (!m_method) {
        return false;
    }
    
    try {
        return m_method->saveToFile(filename);
    } catch (const std::exception& e) {
        return false;
    }
}

json EnergyCalculator::GetMethodInfo() const {
    json info;
    info["method_name"] = m_method_name;
    info["initialized"] = m_initialized;
    info["has_error"] = m_error;
    info["error_message"] = m_error_message;
    info["atom_count"] = m_atoms;
    info["last_energy"] = m_energy;
    info["contains_nan"] = m_containsNaN;
    
    if (m_method) {
        info["thread_safe"] = m_method->isThreadSafe();
        info["has_gradient"] = m_method->hasGradient();
        info["method_parameters"] = m_method->getParameters();
    }
    
    return info;
}

// =================================================================================
// Submodule Verbosity Control (Claude Generated)
// =================================================================================

void EnergyCalculator::setVerbosity(int level)
{
    m_verbosity_override = level;
}

void EnergyCalculator::resetVerbosity()
{
    m_verbosity_override = -1;
}

int EnergyCalculator::getEffectiveVerbosity() const
{
    return (m_verbosity_override >= 0) ? m_verbosity_override : CurcumaLogger::get_verbosity();
}

void EnergyCalculator::setWarmStart(bool on)
{
    if (m_method) m_method->setWarmStart(on);
}

void EnergyCalculator::resetWarmStart()
{
    if (m_method) m_method->resetWarmStart();
}

void EnergyCalculator::setIterativeMode(bool on)
{
    m_is_iterative = on;
    if (m_method) m_method->setIterativeMode(on);
}

// =================================================================================
// Internal Helper Methods
// =================================================================================

void EnergyCalculator::handleMethodError(const std::string& operation) {
    m_error = true;
    m_error_message = fmt::format("EnergyCalculator error during {}", operation);
}

bool EnergyCalculator::checkForNaN(double energy, const Matrix& gradient) {
    // Check energy for NaN
    if (std::isnan(energy) || std::isinf(energy)) {
        return true;
    }
    
    // Check gradient for NaN if provided
    if (gradient.size() > 0) {
        for (int i = 0; i < gradient.rows(); ++i) {
            for (int j = 0; j < gradient.cols(); ++j) {
                if (std::isnan(gradient(i, j)) || std::isinf(gradient(i, j))) {
                    return true;
                }
            }
        }
    }
    
    return false;
}

void EnergyCalculator::convertCoordinates(const double* coord, Matrix& geometry) {
    for (int i = 0; i < m_atoms; ++i) {
        geometry(i, 0) = coord[3 * i + 0];
        geometry(i, 1) = coord[3 * i + 1];
        geometry(i, 2) = coord[3 * i + 2];
    }
}

void EnergyCalculator::convertCoordinates(const std::vector<double>& coord, Matrix& geometry) {
    for (int i = 0; i < m_atoms; ++i) {
        geometry(i, 0) = coord[3 * i + 0];
        geometry(i, 1) = coord[3 * i + 1];
        geometry(i, 2) = coord[3 * i + 2];
    }
}

void EnergyCalculator::convertCoordinates(const Eigen::VectorXd& coord, Matrix& geometry) {
    for (int i = 0; i < m_atoms; ++i) {
        geometry(i, 0) = coord[3 * i + 0];
        geometry(i, 1) = coord[3 * i + 1];
        geometry(i, 2) = coord[3 * i + 2];
    }
}

// Claude Generated: Energy component getter methods for regression testing (Nov 2025)
// These delegate to the ComputationalMethod interface (which now has virtual methods)
double EnergyCalculator::getBondEnergy() const {
    return m_method ? m_method->getBondEnergy() : 0.0;
}

double EnergyCalculator::getAngleEnergy() const {
    return m_method ? m_method->getAngleEnergy() : 0.0;
}

double EnergyCalculator::getDihedralEnergy() const {
    return m_method ? m_method->getDihedralEnergy() : 0.0;
}

double EnergyCalculator::getInversionEnergy() const {
    return m_method ? m_method->getInversionEnergy() : 0.0;
}

double EnergyCalculator::getVdWEnergy() const {
    return m_method ? m_method->getVdWEnergy() : 0.0;
}

double EnergyCalculator::getRepulsionEnergy() const {
    return m_method ? m_method->getRepulsionEnergy() : 0.0;
}

double EnergyCalculator::getDispersionEnergy() const {
    return m_method ? m_method->getDispersionEnergy() : 0.0;
}

double EnergyCalculator::getCoulombEnergy() const {
    return m_method ? m_method->getCoulombEnergy() : 0.0;
}

double EnergyCalculator::getNonBondedEnergy() const {
    return getVdWEnergy() + getRepulsionEnergy();
}

json EnergyCalculator::getEnergyDecomposition() const {
    if (m_method) {
        return m_method->getEnergyDecomposition();
    }
    // Return zero JSON if method not initialized
    json energy_json = {
        {"Bond", 0.0},
        {"Angle", 0.0},
        {"Torsion", 0.0},
        {"Inversion", 0.0},
        {"Dispersion", 0.0},
        {"Coulomb", 0.0},
        {"HBond", 0.0},
        {"XBond", 0.0},
        {"ATM", 0.0},
        {"BATM", 0.0}
    };
    return energy_json;
}

// WP-S2 (May 2026): per-step diagnostics forwarders for MDDiagnosticsWriter
Vector EnergyCalculator::CN() const
{
    return m_method ? m_method->getCN() : Vector{};
}

int EnergyCalculator::HBCount() const
{
    return m_method ? m_method->getHBCount() : 0;
}

int EnergyCalculator::XBCount() const
{
    return m_method ? m_method->getXBCount() : 0;
}

// Claude Generated (Nov 2026, A6): asked after setMolecule(), so a GPU GFN-FF with a cell has already been
// replaced by the CPU method (periodicCellNeedsCpu) and answers through it.
bool EnergyCalculator::hasPeriodicEnergy() const
{
    return m_method && m_method->hasPeriodicEnergy();
}

bool EnergyCalculator::hasSkewedGfnffCell() const
{
    const GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr;
    return ff && ff->hasSkewedCell();
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2; WP-PERIODIC-XTB P4 for gfn1/gfn2)
void EnergyCalculator::setUnitCell(const Eigen::Matrix3d& cell_angstrom)
{
    GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr;
    if (ff && hasPeriodicEnergy()) {
        ff->updateCell(cell_angstrom);  // throws (instance unchanged) when a cutoff no longer fits below L_min/2
        m_mol.m_unit_cell = cell_angstrom;
        return;
    }
    // G1: through the virtual xtbInstance() (CPU wrapper and the GPU adapters in the plugins), not a dynamic_cast
    if (auto* xtb = m_method ? m_method->xtbInstance() : nullptr; xtb && hasPeriodicEnergy()) {
        std::string err;
        if (!xtb->updateCell(cell_angstrom, err))
            throw std::runtime_error("EnergyCalculator::setUnitCell: " + err);
        m_mol.m_unit_cell = cell_angstrom;
        return;
    }
    // QM_PERIODIC V1 (Nov 2026): the native hf/lda/pbe/b3lyp with a cell (QMMethod is a core class, no plugin ABI change)
    if (auto* qm = dynamic_cast<QMMethod*>(m_method.get()); qm && hasPeriodicEnergy()) {
        std::string err;
        if (!qm->updateCell(cell_angstrom, err)) throw std::runtime_error("EnergyCalculator::setUnitCell: " + err);
        m_mol.m_unit_cell = cell_angstrom;
        return;
    }
    throw std::runtime_error("EnergyCalculator::setUnitCell: only a periodic native CPU energy (gfnff with a unit cell "
                             "and coulomb_ewald, gfn1/gfn2 or hf/lda/pbe/b3lyp with a unit cell) can change its cell");
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB P4)
void EnergyCalculator::setWantVirial(bool want)
{
    if (GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr) {
        ff->setWantVirial(want);   // throws when the GFN-FF set-up has no virial (ATM, ALPB, ...)
        return;
    }
    if (auto* xtb = m_method ? m_method->xtbInstance() : nullptr) {
        if (want && !hasPeriodicEnergy())
            throw std::runtime_error("virial: the native " + m_requested_method_name + " has no cell, no atomic virial");
        xtb->setWantVirial(want);
        return;
    }
    if (auto* qm = dynamic_cast<QMMethod*>(m_method.get())) {  // QM_PERIODIC V1
        if (want && !hasPeriodicEnergy())
            throw std::runtime_error("virial: the native " + m_requested_method_name + " has no cell, no atomic virial");
        qm->engine()->setWantVirial(want);
        return;
    }
    if (want)
        throw std::runtime_error("virial: no atomic virial for method " + m_requested_method_name);
}

bool EnergyCalculator::virialValid() const
{
    if (const GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr) return ff->virialValid();
    if (const auto* xtb = m_method ? m_method->xtbInstance() : nullptr) return xtb->virialValid();
    if (const auto* qm = dynamic_cast<const QMMethod*>(m_method.get())) return qm->engine()->virialValid();  // V1
    return false;
}

Eigen::Matrix3d EnergyCalculator::virial() const
{
    if (const GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr) return ff->virial();
    if (const auto* xtb = m_method ? m_method->xtbInstance() : nullptr) return xtb->virial();
    if (const auto* qm = dynamic_cast<const QMMethod*>(m_method.get())) return qm->engine()->virial();  // V1
    return Eigen::Matrix3d::Zero();
}

std::pair<std::string, double> EnergyCalculator::largestActiveCutoffBohr() const
{
    if (const GFNFF* ff = m_method ? m_method->gfnffInstance() : nullptr) return ff->largestActiveCutoffBohr();
    return { std::string("none"), 0.0 };
}

// WP-P1 (May 2026): per-phase timing forwarders for MDDiagnosticsWriter
json EnergyCalculator::LastPrepTiming() const
{
    return m_method ? m_method->getLastPrepTiming() : json{};
}

json EnergyCalculator::StreamTimings() const
{
    return m_method ? m_method->getStreamTimings() : json{};
}

void EnergyCalculator::setForcePhaseTiming(bool on)
{
    if (m_method) m_method->setForcePhaseTiming(on);
}