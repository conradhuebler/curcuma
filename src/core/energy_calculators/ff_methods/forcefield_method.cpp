/*
 * < ForceField Method Wrapper Implementation >
 * Copyright (C) 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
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

#include "forcefield_method.h"
#include <fstream>
#include "src/core/citation_registry.h"
#include "src/tools/general.h"
#include "src/core/curcuma_logger.h"
#include "src/core/config_manager.h"
#include "src/core/units.h"
#include "src/core/energy_calculators/method_factory.h"
#include "external_charges.h"

#include <algorithm>
#include <chrono>

#include <fmt/format.h>
#include <iostream>
#include <thread>

// =================================================================================
// Constructor and Configuration
// =================================================================================

ForceFieldMethod::ForceFieldMethod(const std::string& method_name, const json& config)
    : m_method_name(normalizeMethodName(method_name))
    , m_forcefield(nullptr)
    , m_calculation_done(false)
    , m_last_energy(0.0)
{
    CurcumaLogger::info("Creating ForceFieldMethod");
    CurcumaLogger::param("input_method", method_name);
    CurcumaLogger::param("normalized_method", m_method_name);
    
    if (!validateMethodName(m_method_name)) {
        CurcumaLogger::error("Unsupported ForceField method: " + method_name);
        m_has_error = true;
        m_error_message = fmt::format("Unsupported ForceField method: {}", method_name);
        return;
    }
    
    // Merge with default configuration for this method
    json default_config = getDefaultConfigForMethod(m_method_name);
    m_parameters = MergeJson(default_config, config);
    
    if (CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::param_comparison_table(default_config, config, "ForceField Method Configuration");
    }
    
    // Initialize ForceField
    CurcumaLogger::info("Initializing underlying ForceField engine...");
    if (!initializeForceField()) {
        CurcumaLogger::error("Failed to initialize ForceField engine");
        return;
    }
    
    // External atomic charges (Claude Generated, Nov 2026): throws on an invalid option, like GFNFF's constructor
    initExternalChargeOptions(config);

    CurcumaLogger::success("ForceFieldMethod created successfully");
}

// =================================================================================
// External atomic charges (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md)
//
// UFF/QMDFF/UFF-D3 have no charge model and, before this switch, no Coulomb term (the "esps" list of
// ForceFieldGenerator was never evaluated). charge_source file|method supplies atomic charges and switches
// on E_C = s sum_(i<j) q_i q_j / r_ij over the vdW pair list (1-2, 1-3, 1-4 excluded; ForceField::
// setCoulombCharges). The options are those of GFN-FF (shared block in gfnff.h, same file reader and
// checks in external_charges.cpp). With charge_source method the charges are recomputed at every geometry
// and the force lacks dq/dx (not the gradient of the energy along a path).
// =================================================================================

std::string ForceFieldMethod::ownerName() const
{
    std::string n = m_method_name;
    std::transform(n.begin(), n.end(), n.begin(), [](unsigned char c) { return std::toupper(c); });
    return n;
}

void ForceFieldMethod::initExternalChargeOptions(const json& config)
{
    // Shared GFN-FF block: the flat CLI flags are routed to controller["gfnff"]; the dotted form is -gfnff.<name>.
    auto opt = [&](const char* key) -> json {
        if (config.contains("gfnff") && config["gfnff"].is_object() && config["gfnff"].contains(key))
            return config["gfnff"][key];
        if (config.contains(key))
            return config[key];
        return json();
    };
    auto str = [&](const char* key, const std::string& fallback) {
        const json v = opt(key);
        return v.is_string() ? v.get<std::string>() : fallback;
    };
    auto lower = [](std::string v) {
        std::transform(v.begin(), v.end(), v.begin(), [](unsigned char c) { return std::tolower(c); });
        return v;
    };
    const std::string owner = ownerName();
    const std::string src = lower(str("charge_source", "eeq"));   // fallback == PARAM default (gfnff.h)
    if (src == "eeq")
        return;
    if (src != "file" && src != "method")
        throw std::runtime_error(fmt::format("{}: unknown charge_source '{}' (eeq | file | method)", owner, src));
    if (m_method_name == "cg" || m_method_name == "cg-lj")
        throw std::runtime_error(fmt::format("{}: external charges are not available for the coarse-grained model "
                                             "(beads carry no atomic charges); use uff, uff-d3 or qmdff", owner));
    const std::string scope = lower(str("charge_scope", "all"));
    if (scope == "phase1")
        throw std::runtime_error(fmt::format("{}: charge_scope phase1 has no meaning here (no topology charges; "
                                             "the charges enter only the Coulomb term: all | phase2 | coulomb)", owner));
    if (scope != "all" && scope != "phase2" && scope != "coulomb")
        throw std::runtime_error(fmt::format("{}: unknown charge_scope '{}' (all | phase2 | coulomb)", owner, scope));
    m_charge_file = str("charge_file", "");
    m_charges_method_name = str("charges_method", "gfn2");
    {
        const json v = opt("charges_rescale");
        m_charges_rescale = v.is_boolean() ? v.get<bool>() : (v.is_string() ? (lower(v.get<std::string>()) == "true") : false);
        const json f = opt("charges_frame");
        m_charges_frame = f.is_number_integer() ? f.get<int>() : -1;
    }
    if (src == "file" && m_charge_file.empty())
        throw std::runtime_error(fmt::format("{}: charge_source file needs charge_file <path>", owner));
    if (src == "method") {
        const std::string m = lower(m_charges_method_name);
        if (m.find("gfnff") != std::string::npos || m == "uff" || m == "uff-d3" || m == "qmdff" || m == "cg" || m == "cg-lj")
            throw std::runtime_error(fmt::format("charges_method '{}' is a force field; use a QM method (gfn2, gfn1)", m_charges_method_name));
        if (m == "gfn2" || m == "gfn1")
            m_charge_kind = "Mulliken charges of native " + m + " (q = n0 - n, minimal-basis populations)";
        else
            m_charge_kind = "ComputationalMethod::getCharges() of " + m + " (type not documented in curcuma)";
        json cfg = config;
        cfg["method"] = m_charges_method_name;
        cfg["gpu"] = "none";
        m_charge_method = MethodFactory::create(m_charges_method_name, cfg);
        if (!m_charge_method)
            throw std::runtime_error(fmt::format("charges_method '{}' could not be created", m_charges_method_name));
    }
    m_charge_source = src;
    // The parameter cache would carry the charge-dependent "esps" list of another charge set: off.
    m_parameters["parameter_caching"] = false;
    if (m_forcefield)
        m_forcefield->setParameterCaching(false);
}

bool ForceFieldMethod::updateMethodCharges(bool initial)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int saved = CurcumaLogger::get_verbosity();
    if (saved < 3)
        CurcumaLogger::set_verbosity(0);   // the side method's SCF output is not part of the force-field log
    m_charge_method->calculateEnergy(false);
    CurcumaLogger::set_verbosity(saved);
    const bool failed = m_charge_method->hasError();
    Vector q = m_charge_method->getCharges();
    const double dt = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    m_charge_method_ms += dt;
    ++m_charge_method_calls;
    if (failed) {
        m_has_error = true;
        m_error_message = fmt::format("charges_method {} failed: {}", m_charges_method_name, m_charge_method->getErrorMessage());
        CurcumaLogger::error(m_error_message);
        return false;
    }
    if (q.size() == 0 || (q.array() == 0.0).all()) {
        m_has_error = true;
        m_error_message = fmt::format("charges_method {} returned no atomic charges (getCharges() empty or all zero)",
                                      m_charges_method_name);
        CurcumaLogger::error(m_error_message);
        return false;
    }
    try {
        ExternalCharges::checkChargeVector(q, m_molecule.m_number_atoms, m_molecule.m_charge, m_charges_rescale,
                                           ownerName(), "charges_method " + m_charges_method_name);
    } catch (const std::exception& e) {
        m_has_error = true;
        m_error_message = e.what();
        CurcumaLogger::error(m_error_message);
        return false;
    }
    m_ext_charges = q;
    if (!initial)
        m_forcefield->setCoulombCharges(m_ext_charges);
    m_charge_geometry_dirty = false;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("{} charges_method {}: evaluation {} took {:.1f} ms (mean {:.1f} ms), sum {:+.6f} e",
            ownerName(), m_charges_method_name, m_charge_method_calls, dt, m_charge_method_ms / m_charge_method_calls, q.sum()));
    return true;
}

bool ForceFieldMethod::prepareExternalCharges(const Mol& mol)
{
    const std::string owner = ownerName();
    try {
        if (m_charge_source == "file") {
            std::vector<std::vector<double>> q2_lists, q1_lists;
            ExternalCharges::readChargeFile(m_charge_file, q2_lists, q1_lists, m_charge_kind);
            size_t idx = 0;
            if (q2_lists.size() > 1) {
                if (m_charges_frame < 0)
                    throw std::runtime_error(fmt::format(
                        "charge_file '{}' holds {} charge lists (one per structure) but this run has no structure index; "
                        "use it with a multi-structure -sp input", m_charge_file, q2_lists.size()));
                if (static_cast<size_t>(m_charges_frame) >= q2_lists.size())
                    throw std::runtime_error(fmt::format("charge_file '{}' holds {} charge lists, structure {} has none",
                                                         m_charge_file, q2_lists.size(), m_charges_frame + 1));
                idx = static_cast<size_t>(m_charges_frame);
            }
            if (!q1_lists.empty() && CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::warn(fmt::format("{}: \"charges_phase1\" in '{}' ignored (one charge set: the Coulomb term)", owner, m_charge_file));
            Vector q = Eigen::Map<const Vector>(q2_lists[idx].data(), q2_lists[idx].size());
            ExternalCharges::checkChargeVector(q, mol.m_number_atoms, mol.m_charge, m_charges_rescale, owner, "charges");
            m_ext_charges = q;
        } else {
            if (!m_charge_method->setMolecule(mol)) {
                m_has_error = true;
                m_error_message = "charges_method " + m_charges_method_name + ": setMolecule failed";
                CurcumaLogger::error(m_error_message);
                return false;
            }
            if (!updateMethodCharges(true))
                return false;
        }
    } catch (const std::exception& e) {
        m_has_error = true;
        m_error_message = e.what();
        CurcumaLogger::error(e.what());
        return false;
    }
    return true;
}

bool ForceFieldMethod::initializeForceField() {
    try {
        // Generate ForceField controller from parameters
        json controller = generateForceFieldController();
        
        // Create ForceField instance
        m_forcefield = std::make_unique<ForceField>(controller);
        
        if (!m_forcefield) {
            handleForceFieldError("ForceField creation");
            return false;
        }
        
        // Configure threading
        if (m_parameters.contains("threads")) {
            int threads = m_parameters["threads"];
            setThreadCount(threads);
        }
        
        // Configure parameter caching
        if (m_parameters.contains("parameter_caching")) {
            bool caching = m_parameters["parameter_caching"];
            m_forcefield->setParameterCaching(caching);
        }
        
        clearError();
        return true;
        
    } catch (const std::exception& e) {
        handleForceFieldError(fmt::format("initialization: {}", e.what()));
        return false;
    }
}

json ForceFieldMethod::generateForceFieldController() const {
    json controller;
    
    // Core ForceField parameters
    controller["threads"] = m_parameters.value("threads", 1);
    controller["gradient"] = m_parameters.value("gradient", 1);
    controller["method"] = m_method_name;
    
    // Parameter file handling
    if (m_parameters.contains("param_file")) {
        controller["param_file"] = m_parameters["param_file"];
    } else {
        controller["param_file"] = "none";  // Will trigger auto-generation
    }
    
    // Parameter caching
    if (m_parameters.contains("parameter_caching")) {
        controller["parameter_caching"] = m_parameters["parameter_caching"];
    }
    
    // Geometry file (for parameter auto-naming)
    if (m_parameters.contains("geometry_file")) {
        controller["geometry_file"] = m_parameters["geometry_file"];
    }
    
    // Method-specific parameters
    if (m_method_name == "uff-d3") {
        controller["d3_correction"] = true;
    }
    // Coarse-grained input (Sep 2026): cg_default / cg_per_atom / pair_interactions / bonds
    // either inline in the method config or from a JSON file (-load_ff_json FILE).
    auto scoped = [&](const char* key) -> json {
        if (m_parameters.contains(key)) return m_parameters[key];
        if (m_parameters.contains("forcefield") && m_parameters["forcefield"].is_object()
            && m_parameters["forcefield"].contains(key))
            return m_parameters["forcefield"][key];
        return json();
    };
    const json ff_file = scoped("load_ff_json");
    if (ff_file.is_string() && ff_file.get<std::string>() != "none" && !ff_file.get<std::string>().empty()) {
        std::ifstream in(ff_file.get<std::string>());
        if (!in)
            throw std::runtime_error("ForceFieldMethod: cannot read -load_ff_json file '" + ff_file.get<std::string>() + "'");
        json extra = json::parse(in);
        for (auto& [k, v] : extra.items())
            if (k != "method") controller[k] = v;
    }
    for (const char* key : {"cg_default", "cg_per_atom", "pair_interactions"}) {
        const json v = scoped(key);
        if (!v.is_null()) controller[key] = v;
    }

    return controller;
}

// =================================================================================
// Core ComputationalMethod Interface Implementation
// =================================================================================

bool ForceFieldMethod::setMolecule(const Mol& mol) {
    if (!m_forcefield) {
        handleForceFieldError("ForceField not initialized");
        return false;
    }

    try {
        // Validate molecule for ForceField
        if (!ForceFieldMethodUtils::isMoleculeSuitableForFF(mol)) {
            m_has_error = true;
            m_error_message = "Molecule is not suitable for ForceField calculations";
            return false;
        }

        m_molecule = mol;
        m_calculation_done = false;
        clearError();

        // External charges (Claude Generated, Nov 2026): loaded/computed first; the generator gets them as
        // partial charges (its exported "esps" list), the energy term is switched on after generation.
        Mol gen_mol = mol;
        if (m_charge_source != "eeq") {
            if (!prepareExternalCharges(mol))
                return false;
            gen_mol.m_partial_charges = m_ext_charges;
        }

        // Set molecule in ForceField
        m_forcefield->setMolecule(gen_mol);

        // Generate parameters if needed
        if (!generateParametersIfNeeded(gen_mol)) {
            CurcumaLogger::error("Failed to generate ForceField parameters");
            handleForceFieldError("parameter generation");
            return false;
        }

        if (m_charge_source != "eeq") {
            m_forcefield->setCoulombCharges(m_ext_charges);
            if (CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::result(fmt::format("{}: external charges active - source {} ({}), scope coulomb",
                    ownerName(), m_charge_source, m_charge_source == "file" ? m_charge_file : m_charges_method_name));
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::info(ownerName() + " external charges (docs/EXTERNAL_CHARGES.md):");
                CurcumaLogger::param("  kind", m_charge_kind);
                CurcumaLogger::param("  sum", fmt::format("{:+.6f} e", m_ext_charges.sum()));
                CurcumaLogger::param("  Coulomb pairs", fmt::format("{} (vdW pair list; 1-2, 1-3, 1-4 excluded)", m_forcefield->coulombPairCount()));
                CurcumaLogger::param("  gradient", std::string(m_charge_source == "method"
                    ? "fixed-charge force, dq/dx of the method charges NOT included (approximation; energy not conserved in MD)"
                    : "exact for the constant charges (no charge response)"));
            }
        }

        m_initialized = true;

        return true;

    } catch (const std::exception& e) {
        handleForceFieldError(fmt::format("setMolecule: {}", e.what()));
        return false;
    }
}

bool ForceFieldMethod::updateGeometry(const Matrix& geometry) {
    if (!m_initialized || !m_forcefield) {
        handleForceFieldError("ForceField not initialized - call setMolecule first");
        return false;
    }
    
    try {
        m_molecule.m_geometry = geometry;
        m_calculation_done = false;
        clearError();

        // Update geometry in ForceField
        m_forcefield->UpdateGeometry(geometry);

        if (m_charge_method) {   // charge_source method (Claude Generated, Nov 2026)
            m_charge_method->updateGeometry(geometry);
            m_charge_geometry_dirty = true;
            if (!m_charge_motion_warned) {
                m_charge_motion_warned = true;
                CurcumaLogger::warn(fmt::format("{} charge_source method ({}) with a moving geometry: the charges are "
                    "recomputed at every step, but the force has no dq/dx term - it is not the gradient of the energy "
                    "along the path (MD: energy not conserved; optimisation: approximate force)", ownerName(), m_charges_method_name));
            }
        }

        return true;
        
    } catch (const std::exception& e) {
        handleForceFieldError(fmt::format("updateGeometry: {}", e.what()));
        return false;
    }
}

double ForceFieldMethod::calculateEnergy(bool gradient)
{
    if (!m_initialized || !m_forcefield) {
        handleForceFieldError("ForceField not initialized - call setMolecule first");
        return 0.0;
    }
    
    try {
        clearError();

        if (m_charge_method && m_charge_geometry_dirty && !updateMethodCharges(false))
            return 0.0;

        CitationRegistry::cite("uff");
        // Perform ForceField calculation
        m_last_energy = m_forcefield->Calculate(gradient);

        if (gradient) {
            m_last_gradient = m_forcefield->Gradient();
        }
        
        m_calculation_done = true;
        return m_last_energy;
        
    } catch (const std::exception& e) {
        handleForceFieldError(fmt::format("energy calculation: {}", e.what()));
        return 0.0;
    }
}

// =================================================================================
// Property Access Methods
// =================================================================================

Matrix ForceFieldMethod::getGradient() const {
    if (!m_calculation_done || !m_forcefield) {
        return Matrix::Zero(m_initialized ? m_molecule.m_number_atoms : 1, 3);
    }
    
    try {
        return m_forcefield->Gradient();
    } catch (const std::exception& e) {
        return m_last_gradient;  // Return cached gradient if direct access fails
    }
}

Vector ForceFieldMethod::getCharges() const {
    // ForceField methods typically don't provide charges
    // Return zero vector for consistency
    if (!m_initialized) {
        return Vector::Zero(1);
    }
    if (m_charge_source != "eeq" && m_ext_charges.size() == m_molecule.m_number_atoms)
        return m_ext_charges;   // charge_source file|method (Nov 2026)
    return Vector::Zero(m_molecule.m_number_atoms);
}

Vector ForceFieldMethod::getBondOrders() const {
    // ForceField methods don't provide bond orders
    return Vector{};
}

Position ForceFieldMethod::getDipole() const {
    // ForceField methods typically don't provide dipole moments
    return Position{0.0, 0.0, 0.0};
}

// =================================================================================
// Method Information and Configuration
// =================================================================================

void ForceFieldMethod::setThreadCount(int threads) {
    m_thread_count = std::max(1, threads);
    m_parameters["threads"] = m_thread_count;
    if (m_charge_method)
        m_charge_method->setThreadCount(threads);
    
    // ForceField doesn't have a direct setThreadCount method
    // Threading is configured via constructor - would need to recreate FF
    // For now, store for future calculations
    
    if (threads > 1 && m_parameters.value("parameter_caching", true)) {
        // Warn about parameter caching with threading (always visible to user)
        CurcumaLogger::warn("Consider disabling parameter caching for multi-threaded calculations");
    }
}

void ForceFieldMethod::setParameters(const json& params) {
    m_parameters = MergeJson(m_parameters, params);
    updateForceFieldConfig();
}

json ForceFieldMethod::getParameters() const {
    // Include current ForceField parameters if available
    json current_params = m_parameters;
    
    if (m_forcefield && m_forcefield->hasParameters()) {
        current_params["ff_parameters"] = m_forcefield->exportCurrentParameters();
    }
    
    return current_params;
}

bool ForceFieldMethod::hasError() const {
    return m_has_error;
}

void ForceFieldMethod::clearError() {
    m_has_error = false;
    m_error_message.clear();
}

std::string ForceFieldMethod::getErrorMessage() const {
    return m_error_message;
}

// =================================================================================
// ForceField-specific Methods
// =================================================================================

void ForceFieldMethod::setParameterCaching(bool enable) {
    m_parameters["parameter_caching"] = enable;
    if (m_forcefield) {
        m_forcefield->setParameterCaching(enable);
    }
}

bool ForceFieldMethod::loadParametersFromFile(const std::string& filename) {
    if (!m_forcefield) {
        handleForceFieldError("ForceField not initialized");
        return false;
    }
    
    try {
        bool success = m_forcefield->loadParametersFromFile(filename);
        if (success) {
            m_parameters["param_file"] = filename;
            m_calculation_done = false;  // Parameters changed
        }
        return success;
    } catch (const std::exception& e) {
        handleForceFieldError(fmt::format("parameter loading: {}", e.what()));
        return false;
    }
}

bool ForceFieldMethod::saveParametersToFile(const std::string& filename) const {
    if (!m_forcefield) {
        return false;
    }
    
    try {
        return m_forcefield->saveParametersToFile(filename);
    } catch (const std::exception& e) {
        return false;
    }
}

json ForceFieldMethod::exportCurrentParameters() const {
    if (!m_forcefield) {
        return json{};
    }
    
    try {
        return m_forcefield->exportCurrentParameters();
    } catch (const std::exception& e) {
        return json{};
    }
}

bool ForceFieldMethod::hasParameters() const {
    return m_forcefield && m_forcefield->hasParameters();
}

bool ForceFieldMethod::tryLoadAutoParameters(const std::string& method) {
    if (!m_forcefield) {
        return false;
    }
    
    std::string method_to_use = method.empty() ? m_method_name : method;
    return m_forcefield->tryLoadAutoParameters(method_to_use);
}

bool ForceFieldMethod::autoSaveParameters() const {
    if (!m_forcefield) {
        return false;
    }
    
    return m_forcefield->autoSaveParameters();
}

void ForceFieldMethod::printParameterSummary() const {
    if (m_forcefield) {
        m_forcefield->printParameterSummary();
    } else {
        fmt::print("ForceField not initialized - no parameters available\n");
    }
}

void ForceFieldMethod::setParameterFile(const std::string& filename) {
    m_parameters["param_file"] = filename;
    if (m_forcefield) {
        m_forcefield->setParameterFile(filename);
        m_calculation_done = false;  // Parameters might change
    }
}

// =================================================================================
// Static Utility Methods
// =================================================================================

std::vector<std::string> ForceFieldMethod::getSupportedMethods() {
    // Claude Generated (Sep 2026): gfnff has its own engine (GFNFF), "d3" is rejected by
    // MethodFactory; ForceField evaluates only these three through FFWorkspace.
    return {"uff", "uff-d3", "qmdff", "cg", "cg-lj"};
}

bool ForceFieldMethod::isMethodSupported(const std::string& method_name) {
    auto supported = getSupportedMethods();
    std::string normalized = method_name;
    std::transform(normalized.begin(), normalized.end(), normalized.begin(), ::tolower);
    
    return std::find(supported.begin(), supported.end(), normalized) != supported.end();
}

// =================================================================================
// Private Helper Methods
// =================================================================================

void ForceFieldMethod::updateForceFieldConfig() {
    // Would need to recreate ForceField for major configuration changes
    // For now, update parameters that can be changed on the fly
    
    if (m_forcefield) {
        if (m_parameters.contains("parameter_caching")) {
            bool caching = m_parameters["parameter_caching"];
            m_forcefield->setParameterCaching(caching);
        }
        
        if (m_parameters.contains("param_file")) {
            std::string param_file = m_parameters["param_file"];
            m_forcefield->setParameterFile(param_file);
        }
    }
}

void ForceFieldMethod::handleForceFieldError(const std::string& operation) {
    m_has_error = true;
    m_error_message = fmt::format("ForceField error during {}", operation);
}

bool ForceFieldMethod::validateMethodName(const std::string& method_name) const {
    return isMethodSupported(method_name);
}

json ForceFieldMethod::getDefaultConfigForMethod(const std::string& method_name) {
    json config = {
        { "threads", ForceFieldMethodUtils::getOptimalThreadCount() },
        { "gradient", true },
        { "parameter_caching", true },
        { "param_file", "none" },
    };

    // Method-specific defaults
    if (method_name == "uff-d3") {
        config["d3_correction"] = true;
    } else if (method_name == "qmdff") {
        config["qmdff_version"] = "latest";
    }

    return config;
}

std::string ForceFieldMethod::normalizeMethodName(const std::string& method_name) const {
    std::string normalized = method_name;
    std::transform(normalized.begin(), normalized.end(), normalized.begin(), ::tolower);
    return normalized;
}

bool ForceFieldMethod::generateParametersIfNeeded(const Mol& mol) {
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("Checking if ForceField parameters need to be generated");
    }
    // Coarse-grained (Sep 2026): no UFF typing/generator, the pair list comes straight from
    // cg_default / cg_per_atom / pair_interactions in the controller (-load_ff_json FILE).
    if (m_method_name == "cg" || m_method_name == "cg-lj") {
        try {
            m_forcefield->setParameter(generateForceFieldController());
        } catch (const std::exception& e) {
            handleForceFieldError(fmt::format("CG parameter generation: {}", e.what()));
            return false;
        }
        return true;
    }

    // Check if parameters are already set
    if (m_forcefield->hasParameters()) {
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("ForceField parameters already available - skipping generation");
        }
        return true;
    }

    // Claude Generated (Dec 2025): Try to load from cache BEFORE expensive generation
    // This avoids costly EEQ calculations and topology analysis for cached molecules
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("Attempting to load parameters from cache before generation...");
    }

    if (m_forcefield->tryLoadAutoParameters(m_method_name)) {
        if (CurcumaLogger::get_verbosity() >= 1) {
            CurcumaLogger::success("[OK] Loaded parameters from cache - skipping generation");
        }
        return true;
    }

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::warn("Cache load failed or not available - will generate parameters");
    }

    // Cache not found or load failed - proceed with generation
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("No cached parameters found - generating new parameters");
    }
    CurcumaLogger::info("Generating ForceField parameters using ForceFieldGenerator");
    CurcumaLogger::param("method", m_method_name);
    
    try {
        // Create generator configuration
        json generator_config = m_parameters;
        generator_config["method"] = m_method_name;

        // Claude Generated: Create ConfigManager for ForceFieldGenerator (Phase 3B)
        ConfigManager ff_config("forcefield", generator_config);

        // Create ForceFieldGenerator
        ForceFieldGenerator generator(ff_config);
        generator.setMolecule(mol);
        
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("Calling ForceFieldGenerator::Generate()...");
        }
        
        // Generate parameters
        generator.Generate();
        
        // Get generated parameters
        json generated_params = generator.getParameter();
        
        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("ForceField parameter generation completed");
            CurcumaLogger::param("bonds", static_cast<int>(generated_params.value("bonds", json::array()).size()));
            CurcumaLogger::param("angles", static_cast<int>(generated_params.value("angles", json::array()).size()));
            CurcumaLogger::param("dihedrals", static_cast<int>(generated_params.value("dihedrals", json::array()).size()));
        }
        
        // Apply parameters to ForceField
        m_forcefield->setParameter(generated_params);
        
        CurcumaLogger::success("ForceField parameters generated and applied successfully");
        return true;
        
    } catch (const std::exception& e) {
        CurcumaLogger::error("ForceField parameter generation failed: " + std::string(e.what()));
        return false;
    }
}

// =================================================================================
// Utility Functions
// =================================================================================

namespace ForceFieldMethodUtils {
    
    bool validateForceFieldConfig(const json& config) {
        // Check thread count
        if (config.contains("threads")) {
            int threads = config["threads"];
            if (threads < 1 || threads > 64) {
                return false;
            }
        }
        
        // Check parameter file exists if specified
        if (config.contains("param_file")) {
            std::string param_file = config["param_file"];
            if (param_file != "none" && !std::filesystem::exists(param_file)) {
                return false;
            }
        }
        
        return true;
    }
    
    int getOptimalThreadCount() {
        unsigned int hw_threads = std::thread::hardware_concurrency();
        if (hw_threads == 0) {
            return 1;  // Fallback
        }
        
        // Use 75% of available threads for optimal performance
        return std::max(1u, static_cast<unsigned int>(hw_threads * 0.75));
    }
    
    std::string generateParameterFileName(const std::string& geometry_file) {
        return ForceField::generateParameterFileName(geometry_file);
    }
    
    bool isMoleculeSuitableForFF(const Mol& mol) {
        // Basic validation for ForceField suitability
        if (mol.m_number_atoms < 2) {
            return false;  // Need at least 2 atoms
        }

        if (mol.m_number_atoms > 10000) {
            return false;  // Very large systems might have performance issues
        }

        // Check for reasonable geometry (no NaN or infinite coordinates)
        for (int i = 0; i < mol.m_number_atoms; ++i) {
            for (int j = 0; j < 3; ++j) {
                double coord = mol.m_geometry(i, j);
                if (std::isnan(coord) || std::isinf(coord)) {
                    return false;
                }
            }
        }

        return true;
    }
    
    double estimateMemoryUsage(const Mol& mol, int threads) {
        // Rough estimate of memory usage in MB
        int natoms = mol.m_number_atoms;

        // Base memory for molecule data
        double base_memory = natoms * 0.001;  // ~1 KB per atom

        // Threading overhead
        double thread_memory = threads * 0.1;  // ~100 KB per thread

        // Force field matrices and parameters
        double ff_memory = natoms * natoms * 0.00001;  // Distance matrices etc.

        return base_memory + thread_memory + ff_memory;
    }
}

// =================================================================================
// Energy Decomposition (JSON output)
// =================================================================================

json ForceFieldMethod::getEnergyDecomposition() const {
    json energy_json;

    if (!m_forcefield) {
        // Return zero JSON if ForceField not initialized
        energy_json = {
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

    // Get all energy components from ForceField. UFF/QMDFF have no Coulomb, H-/X-bond
    // or three-body dispersion terms; the keys are kept (as 0.0) for consumers that read
    // the same layout from GFN-FF (curcumaopt, simplemd).
    energy_json["Bond"] = m_forcefield->BondEnergy();
    energy_json["Angle"] = m_forcefield->AngleEnergy();
    energy_json["Torsion"] = m_forcefield->DihedralEnergy();
    energy_json["Inversion"] = m_forcefield->InversionEnergy();
    energy_json["Dispersion"] = m_forcefield->DispersionEnergy();
    energy_json["Coulomb"] = m_forcefield->CoulombEnergy();   // external charges only (Nov 2026), else 0.0
    // Claude Generated (Jul 2026, kept on the merge): Repulsion and VdW were missing although both
    // accessors exist and are non-zero for UFF/QMDFF -- without them the decomposition does not sum
    // to the total energy, which breaks any analysis attributing differences to structure (ConfGen).
    energy_json["Repulsion"] = m_forcefield->RepulsionEnergy();
    energy_json["VdW"] = m_forcefield->VdWEnergy();
    energy_json["HBond"] = 0.0;
    energy_json["XBond"] = 0.0;
    energy_json["ATM"] = 0.0;
    energy_json["BATM"] = 0.0;

    return energy_json;
}

// Claude Generated: Energy component getter methods (Nov 2025)
double ForceFieldMethod::getBondEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->BondEnergy();
}

double ForceFieldMethod::getAngleEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->AngleEnergy();
}

double ForceFieldMethod::getDihedralEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->DihedralEnergy();
}

double ForceFieldMethod::getInversionEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->InversionEnergy();
}

double ForceFieldMethod::getVdWEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->VdWEnergy();
}

double ForceFieldMethod::getRepulsionEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->RepulsionEnergy();
}

double ForceFieldMethod::getDispersionEnergy() const {
    if (!m_forcefield) return 0.0;
    return m_forcefield->DispersionEnergy();
}

