/*
 * < Method Factory for Computational Methods >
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

#pragma once

#include "computational_method.h"
#include "json.hpp"

#include <memory>
#include <string>
#include <vector>
#include <map>
#include <functional>

using json = nlohmann::json;

/**
 * @brief Factory for creating computational methods with priority-based resolution
 * 
 * This factory implements the method resolution logic from the original 
 * EnergyCalculator::SwitchMethod(), maintaining the hierarchical priority
 * system where methods like "gfn2" can be provided by multiple libraries
 * (TBLite > Ulysses > XTB) based on compilation flags and availability.
 * 
 * Claude Generated: Big-Bang refactoring of EnergyCalculator method dispatch
 */
/**
 * @brief One row of the method table (Claude Generated, Sep 2026).
 *
 * Adding a computational method = adding one row to MethodFactory::methodTable()
 * (plus the ComputationalMethod subclass and its PARAM block). The factory, the
 * `--methods` listing, getMethodInfo() and the availability checks all read this table.
 */
struct MethodDescriptor {
    std::vector<std::string> names;                       ///< primary name + aliases (lower-case)
    std::string family;                                   ///< listing group, e.g. "Native QM"
    std::string description;                              ///< one line for `curcuma --methods`
    std::function<bool()> available;                      ///< compiled in / reachable at runtime
    std::vector<std::pair<std::string, std::function<bool()>>> providers; ///< priority order
    std::function<std::unique_ptr<ComputationalMethod>(const std::string& name, const json& config)> create;
};

class MethodFactory {
public:
    /**
     * @brief Create computational method based on method name and configuration
     * @param method_name Method identifier (e.g., "gfn2", "eht", "uff", "cgfnff")
     * @param config JSON configuration for the method
     * @return Unique pointer to computational method or nullptr on failure
     */
    static std::unique_ptr<ComputationalMethod> create(
        const std::string& method_name, 
        const json& config = json{}
    );
    
    /**
     * @brief Get list of available methods based on compilation flags
     * @return Vector of available method names
     */
    static std::vector<std::string> getAvailableMethods();
    
    /**
     * @brief Check if specific method is available
     * @param method_name Method to check
     * @return true if method can be created
     */
    static bool isMethodAvailable(const std::string& method_name);
    
    /**
     * @brief Get information about method resolution
     * @param method_name Method to query
     * @return JSON with resolution details (provider, priority, etc.)
     */
    static json getMethodInfo(const std::string& method_name);
    
    /**
     * @brief Print available methods and their providers (for debugging)
     */
    static void printAvailableMethods();
    
    /// The method table (see MethodDescriptor). One row per method family.
    static const std::vector<MethodDescriptor>& methodTable();
    /// Row for a lower-case method name (alias-aware), nullptr if unknown.
    static const MethodDescriptor* findMethod(const std::string& lower_name);
    /// JSON sub-scope names carrying method-specific parameters (controller["gfnff"], ...):
    /// the single source of truth for EnergyCalculator / opt / MD / ConfSearch forwarding.
    static const std::vector<std::string>& methodParameterScopes();
    /**
     * @brief JSON parameter scope that carries the parameters of a method ("xtb", "tblite", "ulysses", ...).
     * Claude Generated (Oct 16, 2026). Used by the CLI to route a flat flag that several modules register
     * (e.g. -electronic_temperature: tblite, ulysses, xtb) to the module of the selected -method instead of
     * leaving it in the command module, where no method reads it.
     * Since Oct 31, 2026 the value is MethodCatalogEntry::route_scope (method_catalog.cpp), the single source
     * for help, routing and the unread-parameter warning: gfn1/gfn2, xtb-gfn1/2, xtb-gfnff -> "xtb"; tblite-*,
     * ipea1 -> "tblite"; Ulysses names -> "ulysses"; eht -> "eht"; native NDDO -> "scf"; native QM -> "qm";
     * "" for the force fields, d3/d4 and ORCA.
     */
    static std::string parameterScopeForMethod(const std::string& method_name);
    /// Claude Generated (Oct 2026): true when the method reads the shared registry module "scf"
    /// (scf_parameters.h): a catalog row of the method has a group of module "scf" (method_catalog.cpp).
    static bool readsSharedScfScope(const std::string& method_name);
    /**
     * @brief Resolve the shared "scf" scope of a method config in place. Claude Generated (Oct 2026).
     * Rewrites aliases in config["scf"] to their canonical names (max_iterations -> scf_max_iterations)
     * and drops the "method default" markers (0, -1, "auto"), so a reader can treat a present key as
     * set. For the external wrappers it copies scf_max_iterations / scf_damping onto their own names
     * (tblite.max_iterations, tblite.damping, xtb.max_iterations, ulysses.max_iterations) unless that
     * scope sets them itself; for xtb-gfn1/2 it also copies the xtb-scope max_iterations,
     * electronic_temperature and spin into the tblite scope, which the TBLite provider reads.
     */
    static void applySharedScfScope(json& config, const std::string& method_name);

    /**
     * @brief True if `method` is a GFN-FF method from a GPU plugin (CUDA/ROCm/Vulkan). Claude Generated (Nov 2026).
     * The plugin wrappers derive from ComputationalMethod directly and expose their GFNFF object through
     * gfnffInstance(); the CPU class GFNFFComputationalMethod is the only other method that does.
     */
    static bool isGpuGfnffMethod(const ComputationalMethod& method);
    /**
     * @brief Periodic cell on a GPU GFN-FF method: warn, count the GPU fallback, return true. Claude Generated (Nov 2026).
     * Without -gfnff.gpu_periodic true the device paths are not used with a cell (CUDA has the opt-in periodic hybrid,
     * S1-S3/A1, docs/WP-PERIODIC-NONBONDED.md; ROCm refuses a cell in its setMolecule()), so the caller must replace
     * the method by the CPU one before its setMolecule(). Under -gpu_strict the counted fallback ends the run (exit 3).
     * False, with no output, without a cell, with gpu_periodic, or for any other method. Native gfn1/gfn2 with a cell
     * on ROCm/Vulkan are handled in EnergyCalculator::setMolecule().
     */
    static bool periodicCellNeedsCpu(const Mol& mol, const ComputationalMethod& method);

    // Provider availability (compile flags + runtime probes); public so table rows can use them.
    static bool hasOrca();
    static bool hasTBLite();
    static bool hasXTB();
    static bool hasUlysses();
    static bool hasGFNFF();
    static bool hasD3();
    static bool hasD4();
    static std::unique_ptr<ComputationalMethod> createXTBExplicit(const std::string& method, const json& config);

private:
    // =================================================================================
    // Priority-based Method Resolution (from original SwitchMethod logic)
    // =================================================================================
    
    /**
     * @brief Create GFN2 method with priority: TBLite > Ulysses > XTB > Native
     */
    static std::unique_ptr<ComputationalMethod> createGFN2(const json& config);
    
    /**
     * @brief Create GFN1 method with priority: TBLite > XTB > Native
     */
    static std::unique_ptr<ComputationalMethod> createGFN1(const json& config);
    
    /**
     * @brief Create IPEA1 method (TBLite only)
     */
    static std::unique_ptr<ComputationalMethod> createIPEA1(const json& config);
    static std::unique_ptr<ComputationalMethod> createGFNFF(const json& config);

    // =================================================================================
    // Explicit Method Creation (single provider)
    // =================================================================================

    /**
     * @brief Create Extended Hückel Theory method
     */
    static std::unique_ptr<ComputationalMethod> createEHT(const json& config);
    static std::unique_ptr<ComputationalMethod> createForceField(const json& config);
    
    /**
     * @brief Create explicit Ulysses method (ugfn2, pm3, am1, etc.)
     */
    static std::unique_ptr<ComputationalMethod> createUlyssesExplicit(const std::string& method, const json& config);
    
    /**
     * @brief Create explicit XTB method (xtb-gfn1, xtb-gfn2, gfnff)
     */
    
    /**
     * @brief Create DFT-D3 dispersion correction
     */
    static std::unique_ptr<ComputationalMethod> createDFTD3(const json& config);
    
    /**
     * @brief Create DFT-D4 dispersion correction
     */
    static std::unique_ptr<ComputationalMethod> createDFTD4(const json& config);

    // ORCA external method (runtime check, no compilation flag)
    static std::unique_ptr<ComputationalMethod> createOrca(const std::string& method, const json& config);

    // =================================================================================
    // Compilation Flag Checks (from original isCompiled logic)
    // =================================================================================

    static bool checkCompilationFlag(const std::string& flag);  // native-gfnff addition
    
    static bool isUlyssesMethod(const std::string& method);
    static bool matchesMethodList(const std::string& method, const std::vector<std::string>& method_list);
    
    // =================================================================================
    // Method Lists (from original EnergyCalculator)
    // =================================================================================
    
    static const std::vector<std::string> m_ff_methods;      // {"uff", "uff-d3", "qmdff", "cgfnff"}
    static const std::vector<std::string> m_tblite_methods;  // {"ipea1", "gfn1", "gfn2"}
    static const std::vector<std::string> m_xtb_methods;     // {"gfnff", "xtb-gfn1", "xtb-gfn2"}
    static const std::vector<std::string> m_ulysses_methods; // {"ugfn2", "GFN2L", "pm3", "PM3PDDG", ...}
    static const std::vector<std::string> m_d3_methods;      // {"d3"}
    static const std::vector<std::string> m_d4_methods;      // {"d4"}
};

/**
 * @brief Exception thrown when method creation fails
 */
class MethodCreationException : public std::runtime_error {
public:
    explicit MethodCreationException(const std::string& message) 
        : std::runtime_error(message) {}
};

/**
 * @brief Utility macros for method availability checking
 */
#define CURCUMA_HAS_TBLITE() MethodFactory::hasTBLite()
#define CURCUMA_HAS_XTB() MethodFactory::hasXTB()  
#define CURCUMA_HAS_ULYSSES() MethodFactory::hasUlysses()
#define CURCUMA_HAS_GFNFF() MethodFactory::hasGFNFF()
#define CURCUMA_HAS_D3() MethodFactory::hasD3()
#define CURCUMA_HAS_D4() MethodFactory::hasD4()