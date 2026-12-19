/*
 * < Method Factory Implementation >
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
 *
 */
#include "src/tools/general.h"
#include "src/tools/string_similarity.h"

#include "method_factory.h"
#include "src/core/key_normalize.h"
#include "src/core/curcuma_logger.h"
#include "src/core/parameter_registry.h"
#include "src/core/gpu_fallback.h"

// Method implementations
#include "ff_methods/forcefield_method.h"
#include "ff_methods/gfnff_method.h"
#include "ff_methods/alpb_solvation.h"
#include "src/core/solvation/solvent_names.h"
#include "src/core/solvation/ddcosmo.h"
#include "src/core/solvation/cpcmx.h"

#include <filesystem>
#include "qm_methods/qm_method.h"    // Claude Generated: native QM engine (hf/lda/pbe/b3lyp)
#include "qm_methods/hf3c_method.h"  // Claude Generated: native HF-3c composite (Sep 2026)
#include "qm_methods/mp2_method.h"   // Claude Generated: native canonical MP2 (WP11, Oct 2026)
#include "qm_methods/ccsd_method.h"  // Claude Generated: native canonical RCCSD (WP13, Oct 2026)
#include "qm_methods/lmp2_method.h"  // Claude Generated: native local PNO-RI-MP2 (WP15, Oct 2026)
#include "qm_methods/double_hybrid_method.h"  // Claude Generated: native double hybrids (WP12, Oct 2026)
#include "qm_methods/dispersion_method.h"
#include "qm_methods/eht_method.h"
#include "qm_methods/external_gfnff_method.h"
#include "qm_methods/native_xtb_method.h"
#include "qm_methods/xtb_pair_method.h"
#include "hybrid_method.h"
#include "qm_methods/gfnff_method.h"
#include "qm_methods/nddo_method.h"
#include "ml_methods/deltaml_method.h"
// CUDA GPU methods are loaded at runtime from libcurcuma_cuda.so via gpu_plugin (so the
// cuBLAS/cuSOLVER runtime never touches the CPU startup path). No CUDA headers here.
#include "gpu_plugin.h"
#include "method_catalog.h"   // Claude Generated (Oct 2026): routing scope per method
#ifdef USE_TBLITE
#include "qm_methods/tblite_method.h"
#endif
#include "qm_methods/ulysses_method.h"
#include "qm_methods/xtb_method.h"
#include "qm_methods/orca_method.h"

#include <iostream>
#include <algorithm>
#include <fmt/format.h>

using namespace std;

// =================================================================================
// Method Lists
// =================================================================================

const std::vector<std::string> MethodFactory::m_ff_methods = {
    "uff", "uff-d3", "d3", "qmdff", "gfnff", "gfnff-fast"
};

const std::vector<std::string> MethodFactory::m_tblite_methods = {
    "ipea1"
};

const std::vector<std::string> MethodFactory::m_xtb_methods = {
    "xtb-gfnff", "xtb-gfn1", "xtb-gfn2"
};

const std::vector<std::string> MethodFactory::m_ulysses_methods = {
    // Claude Generated: Complete Ulysses methods with correction mode support
    "ugfn2", "pm6", "am1", "pm3", "mndo", "mndod", "rm1", "pm3pddg", "mndopddg", "pm3bp",
    // D3H4X correction modes
    "pm6-d3h4x", "am1-d3h4x", "pm3-d3h4x", "mndo-d3h4x", "mndod-d3h4x",
    "rm1-d3h4x", "pm3pddg-d3h4x", "mndopddg-d3h4x", "pm3bp-d3h4x",
    // D3H+ correction modes
    "pm6-d3h+", "am1-d3h+", "pm3-d3h+", "mndo-d3h+", "mndod-d3h+",
    "rm1-d3h+", "pm3pddg-d3h+", "mndopddg-d3h+", "pm3bp-d3h+"
};

const std::vector<std::string> MethodFactory::m_d3_methods = {
    "d3"
};

const std::vector<std::string> MethodFactory::m_d4_methods = {
    "d4"
};

// =================================================================================
// Compilation Flag Checks
// =================================================================================

bool MethodFactory::hasTBLite() {
#ifdef USE_TBLITE
    return true;
#else
    return false;
#endif
}

bool MethodFactory::hasXTB() {
#ifdef USE_XTB
    return true;
#else
    return false;
#endif
}

bool MethodFactory::hasUlysses() {
#ifdef USE_ULYSSES
    return true;
#else
    return false;
#endif
}

bool MethodFactory::hasD3() {
#ifdef USE_D3
    return true;
#else
    return false;
#endif
}

bool MethodFactory::hasGFNFF() {
#ifdef USE_GFNFF
    return true;
#else
    return false;
#endif
}

bool MethodFactory::hasD4() {
#ifdef USE_D4
    return true;
#else
    return false;
#endif
}

// Claude Generated: Deduplicated compilation flag check
bool MethodFactory::checkCompilationFlag(const std::string& flag) {
    if (flag == "USE_TBLITE") return hasTBLite();
    if (flag == "USE_XTB") return hasXTB();
    if (flag == "USE_ULYSSES") return hasUlysses();
    if (flag == "USE_GFNFF") return hasGFNFF();
    if (flag == "USE_D3") return hasD3();
    if (flag == "USE_D4") return hasD4();
    return false;
}

// =================================================================================
// Method Classification Helpers
// =================================================================================

bool MethodFactory::isUlyssesMethod(const std::string& method) {
    return std::find(m_ulysses_methods.begin(), m_ulysses_methods.end(), method)
        != m_ulysses_methods.end();
}

// =================================================================================
// Priority-Based Method Creation (multiple providers with fallback chains)
// =================================================================================

// AP3 (2026-04-25): Native xTB is now the canonical gfn2 provider.
// For other providers use explicit names: "ipea1" (TBLite), "ugfn2" (Ulysses), "xtb-gfn2" (XTB).
// Claude Generated (2026-06): resolve the -gpu mode for the native xTB path across all
// compiled GPU backends. Returns the backend name ("cuda"/"rocm"/"vulkan") only when it
// was requested AND this build supports it; "auto" picks the first compiled backend
// (priority cuda > rocm > vulkan); otherwise warns and returns "none" (CPU). The gfnff
// dispatch in create() follows the same scheme.
// Resolve the requested GPU mode for the native-xTB / GFN-FF paths at RUN time
// (Claude Generated, Sep 2026): every backend is a loadable plugin (libcurcuma_cuda.so,
// libcurcuma_rocm.so, libcurcuma_vulkan.so), so "was it built?" is answered by trying to
// load the library, not by compile-time flags in the core. Returns "none" when the user
// asked for the CPU, the backend name when its plugin is present, and warns + "none"
// otherwise.
static std::string resolveGpuMode(const json& config, const char* label) {
    std::string gpu_mode = config.value("gpu", std::string("none"));
    std::transform(gpu_mode.begin(), gpu_mode.end(), gpu_mode.begin(), ::tolower);
    if (gpu_mode.empty() || gpu_mode == "none" || gpu_mode == "cpu")
        return "none";
    if (gpu_mode == "auto") {   // removed Oct 26, 2026 (operator decision): the backend is always named
        CurcumaLogger::warn(std::string(label) + ": -gpu auto was removed; name the backend (-gpu cuda|rocm|vulkan) or omit -gpu "
            "for the CPU. Using CPU.");
        curcuma::reportGpuFallback(std::string(label) + ": -gpu auto was removed, calculation on the CPU", gpu_mode);
        return "none";
    }
    const auto& known = gpu_plugin::knownBackends();
    if (std::find(known.begin(), known.end(), gpu_mode) == known.end()) {
        CurcumaLogger::warn(std::string(label) + ": unknown -gpu value '" + gpu_mode
            + "' (use cuda|rocm|vulkan|cpu). Using CPU.");
        curcuma::reportGpuFallback(std::string(label) + ": unknown -gpu value, calculation on the CPU", gpu_mode);
        return "none";
    }
    if (!gpu_plugin::available(gpu_mode)) {
        // Claude Generated (Nov 2026, S0): the plugin exists but was refused (ABI version or Eigen alignment differs
        // from this executable); the loader has already printed why, so do not claim it is missing.
        const std::string rejected = gpu_plugin::rejectionReason(gpu_mode);
        if (!rejected.empty()) {
            curcuma::reportGpuFallback(std::string(label) + ": GPU plugin built from another source state (ABI/variant check), "
                                       "calculation on the CPU", rejected);
            return "none";
        }
        std::string upper = gpu_mode;
        std::transform(upper.begin(), upper.end(), upper.begin(), ::toupper);
        CurcumaLogger::warn(std::string(label) + ": GPU acceleration requested (-gpu " + gpu_mode
            + ") but the plugin libcurcuma_" + gpu_mode + ".so is not present. Falling back to CPU.");
        CurcumaLogger::warn("To build it: cmake -DUSE_" + upper + "=ON (the plugin is placed next to the curcuma executable)");
        curcuma::reportGpuFallback(std::string(label) + ": GPU plugin not present, calculation on the CPU",
                                   "libcurcuma_" + gpu_mode + ".so");
        return "none";
    }
    return gpu_mode;
}

// One dispatch for gfn1/gfn2 on any GPU backend; falls back to the CPU engine when the
// plugin refuses (no device, construction error).
namespace { void validateNativeSolvation(const std::string& host, const json& cfg); }   // defined below (same unnamed namespace)

static std::unique_ptr<ComputationalMethod> createNativeXtbAny(curcuma::xtb::MethodType mt,
                                                               const char* label, const json& config) {
    validateNativeSolvation(mt == curcuma::xtb::MethodType::GFN1 ? "gfn1" : "gfn2", config);
    const std::string gpu = resolveGpuMode(config, label);
    if (gpu != "none") {
        CurcumaLogger::info(std::string(label) + ": using native xTB on GPU (" + gpu + ")");
        if (auto m = gpu_plugin::createNativeXtb(gpu, static_cast<int>(mt), config))
            return m;
        CurcumaLogger::warn(std::string(label) + ": the " + gpu + " plugin did not provide a backend; using CPU");
        curcuma::reportGpuFallback(std::string(label) + ": GPU plugin declined, calculation on the CPU", gpu);
    }
    CurcumaLogger::info(std::string(label) + ": using native xTB implementation");
    return std::make_unique<NativeXtbMethod>(mt, config);
}

std::unique_ptr<ComputationalMethod> MethodFactory::createGFN2(const json& config) {
    return createNativeXtbAny(curcuma::xtb::MethodType::GFN2, "GFN2", config);
}

// AP3 (2026-04-25): Native xTB is now the canonical gfn1 provider.
// For other providers use explicit names: "xtb-gfn1" (XTB), "ipea1" (TBLite).
std::unique_ptr<ComputationalMethod> MethodFactory::createGFN1(const json& config) {
    return createNativeXtbAny(curcuma::xtb::MethodType::GFN1, "GFN1", config);
}

std::unique_ptr<ComputationalMethod> MethodFactory::createIPEA1(const json& config) {
    // TBLite only
#ifdef USE_TBLITE
    CurcumaLogger::info("IPEA1: using TBLite");
    return std::make_unique<TBLiteMethod>("ipea1", config);
#else
    throw MethodCreationException(
        "Method 'ipea1' requires TBLite which was not compiled (cmake .. -DUSE_TBLITE=ON)");
#endif
}

std::unique_ptr<ComputationalMethod> MethodFactory::createGFNFF(const json& config) {
    // Priority for "xtb-gfnff" method: External GFN-FF > XTB
    // Note: This is for the "xtb-gfnff" method name only.
    // The "gfnff" method is handled in create() with GPU dispatch support.
#ifdef USE_GFNFF
    CurcumaLogger::info("GFN-FF: trying External GFN-FF (priority 1)");
    try {
        auto method = std::make_unique<ExternalGFNFFMethod>(config);
        if (method) {
            CurcumaLogger::success("GFN-FF resolved to External GFN-FF");
            return method;
        }
    } catch (const std::exception& e) {
        CurcumaLogger::warn("External GFN-FF failed: " + std::string(e.what()));
    }
#endif
    if (hasXTB()) {
        CurcumaLogger::info("GFN-FF: trying XTB (fallback)");
        try {
            auto method = std::make_unique<XTBMethod>("gfnff", config);
            if (method) {
                CurcumaLogger::success("GFN-FF resolved to XTB");
                return method;
            }
        } catch (const std::exception& e) {
            CurcumaLogger::warn("XTB failed: " + std::string(e.what()));
        }
    }
    CurcumaLogger::info("GFN-FF: using native implementation");
    return std::make_unique<GFNFFComputationalMethod>("gfnff", config);
}

// =================================================================================
// Explicit Method Creation (single provider)
// =================================================================================

std::unique_ptr<ComputationalMethod> MethodFactory::createXTBExplicit(const std::string& method, const json& config) {
    if (!hasXTB()) {
        CurcumaLogger::error_fmt("Method '{}' requires XTB which was not compiled in this build", method);
        CurcumaLogger::error("To enable, reconfigure CMake: cmake .. -DUSE_XTB=ON");
        throw MethodCreationException(fmt::format(
            "Method '{}' unavailable - XTB not compiled (flag: USE_XTB)", method));
    }
    return std::make_unique<XTBMethod>(method, config);
}

std::unique_ptr<ComputationalMethod> MethodFactory::createUlyssesExplicit(const std::string& method, const json& config) {
    if (!hasUlysses()) {
        CurcumaLogger::error_fmt("Method '{}' requires Ulysses which was not compiled in this build", method);
        CurcumaLogger::error("To enable, reconfigure CMake: cmake .. -DUSE_ULYSSES=ON");
        throw MethodCreationException(fmt::format(
            "Method '{}' unavailable - Ulysses not compiled (flag: USE_ULYSSES)", method));
    }
    return std::make_unique<UlyssesMethod>(method, config);
}

std::unique_ptr<ComputationalMethod> MethodFactory::createDFTD3(const json& config) {
    if (!hasD3()) {
        CurcumaLogger::error("Method 'd3' requires DFT-D3 which was not compiled in this build");
        CurcumaLogger::error("To enable, reconfigure CMake: cmake .. -DUSE_D3=ON");
        throw MethodCreationException("Method 'd3' unavailable - DFT-D3 not compiled (flag: USE_D3)");
    }
    return std::make_unique<DispersionMethod>("d3", config);
}

std::unique_ptr<ComputationalMethod> MethodFactory::createDFTD4(const json& config) {
    if (!hasD4()) {
        CurcumaLogger::error("Method 'd4' requires DFT-D4 which was not compiled in this build");
        CurcumaLogger::error("To enable, reconfigure CMake: cmake .. -DUSE_D4=ON");
        throw MethodCreationException("Method 'd4' unavailable - DFT-D4 not compiled (flag: USE_D4)");
    }
    return std::make_unique<DispersionMethod>("d4", config);
}

// =================================================================================
// ORCA Method Creation (runtime availability check)
// =================================================================================

std::unique_ptr<ComputationalMethod> MethodFactory::createOrca(const std::string& method, const json& config) {
    if (!hasOrca()) {
        CurcumaLogger::error("Method '" + method + "' requires ORCA which was not found in PATH");
        CurcumaLogger::error("Please install ORCA and ensure the 'orca' executable is accessible.");
        throw MethodCreationException(
            "Method '" + method + "' unavailable - ORCA executable not found in PATH");
    }
    CurcumaLogger::success("Method '" + method + "' resolved to ORCA");
    return std::make_unique<OrcaMethod>(method, config);
}

bool MethodFactory::hasOrca() {
    return OrcaMethod::isAvailable();
}

// =================================================================================
// Main Factory Method - Direct if/else dispatch (GCC 15 compatible, no lambdas)
// =================================================================================

/*
 * ARCHITECTURAL DECISION RECORD: Computational Method Factory
 *
 * CONTEXT: Multiple computational method providers with overlapping capabilities
 * - TBLite: Modern, fastest GFN methods (gfn1, gfn2, ipea1)
 * - XTB: Established, stable implementation (gfn1, gfn2, gfnff)
 * - Ulysses: Legacy semi-empirical methods (PM3, AM1, ugfn2)
 * - Native: Educational implementations (EHT, GFN1, GFN2, PM3, MNDO, AM1, PM6, gfnff)
 * - Force Fields: UFF, QMDFF with performance optimizations
 *
 * DECISION: Direct if/else dispatch with priority-based fallback functions
 * - No registry lambdas (avoids GCC 15 brace-init with std::function issue)
 * - Method resolution: explicit names > hierarchical priorities > error
 * - Educational focus: clear method resolution visible in debug output
 * - API preservation: maintains EnergyCalculator compatibility
 *
 * RUNTIME BEHAVIOR:
 * - "gfn1"/"gfn2" → native curcuma xTB (NativeXtbMethod), the canonical provider
 * - "xtb-gfn1"/"xtb-gfn2" → external GFN: TBLite > external XTB binary (like xtb-gfnff)
 * - "tblite-gfn1"/"tblite-gfn2" → TBLite explicitly; "ipea1" → TBLite iPEA1
 * - "eht"  → direct EHTMethod creation (always available)
 * - "pm3"  → native PM3Method (always available, no external deps)
 * - "mndo" → native MNDOMethod (always available, no external deps)
 * - "am1"  → native AM1Method (always available, no external deps)
 * - "pm6"  → native PM6Method (always available, no external deps)
 * - "uff"  → ForceFieldMethod with threading support
 * - "gfnff"→ createGFNFF() tries External > XTB > Native chain
 */
// =================================================================================
// Method table (Claude Generated, Sep 2026)
//
// One row per method family. create(), getAvailableMethods(), getMethodInfo() and
// printAvailableMethods() are all driven by this table, so adding a method means
// adding ONE row here (plus the ComputationalMethod subclass and its PARAM block).
// Providers are listed in priority order; a method is "available" when at least one
// provider is compiled in / reachable.
// =================================================================================

namespace {

// Claude Generated (Oct 2026): the one place that fixes which EEQ solver a native GFN-FF run uses.
// Precedence: a non-auto eeq_solver.solve_method, then a non-auto gfnff.solve_method, then a non-auto gfnff-level `solve`, then auto
// (the registry default of solve_method is "auto", so an explicit `-gfnff.solve lu` must beat it;
// if both are set to different non-auto names, eeq_solver.solve_method wins). The name is parsed
// strictly (a typo is an error), a method the chosen device cannot run is an error (no silent
// substitute), and the canonical name is written back to eeq_solver.solve_method so that the CPU
// solver and the GPU path read the same value.
void fixEEQSolverChoice(json& cfg, const std::string& gpu)
{
    // The CLI puts `-gfnff.solve X` under cfg["gfnff"] and `-eeq_solver.solve_method X` under
    // cfg["eeq_solver"]; a flat config may also carry the gfnff keys at the top. Look in all of them.
    auto str_at = [](const json& j, const char* k) -> std::string {
        return (j.is_object() && j.contains(k) && j[k].is_string()) ? j[k].get<std::string>() : std::string();
    };
    const json empty = json::object();
    const json& gf = (cfg.contains("gfnff") && cfg["gfnff"].is_object()) ? cfg["gfnff"] : empty;
    const json& ee_top = cfg.contains("eeq_solver") ? cfg["eeq_solver"] : empty;
    const json& ee_gf = gf.contains("eeq_solver") ? gf["eeq_solver"] : empty;
    std::string name = "auto";
    // Oct 2026: solve_method is a gfnff PARAM now (module eeq_solver merged into gfnff), so the
    // flat -solve_method and -gfnff.solve_method land in the gfnff scope; the old
    // -eeq_solver.solve_method spelling still lands in the eeq_solver scope and wins.
    for (const std::string& cand : { str_at(cfg, "solve"), str_at(gf, "solve"),
                                     str_at(cfg, "solve_method"), str_at(gf, "solve_method"),
                                     str_at(ee_top, "solve_method"), str_at(ee_gf, "solve_method") }) {
        if (!cand.empty() && cand != "auto")
            name = cand;                       // later (eeq_solver) entries win over the gfnff alias
    }
    EEQSolveMethod m = EEQSolveMethod::Auto;
    try {
        m = EEQSolver::parseSolveMethod(name);
    } catch (const std::invalid_argument& e) {
        CurcumaLogger::error(e.what());
        throw MethodCreationException(e.what());
    }
    if (gpu != "none" && !EEQSolver::gpuSupports(m, gpu)) {
        const std::string msg = fmt::format(
            "EEQ solver '{}' has no device implementation for -gpu {} yet; on the GPU use: {} "
            "(or run on the CPU without -gpu)", EEQSolver::methodName(m), gpu, EEQSolver::gpuMethodNames(gpu));
        CurcumaLogger::error(msg);
        throw MethodCreationException(msg);
    }
    cfg["eeq_solver"]["solve_method"] = EEQSolver::methodName(m);
    if (gf.contains("eeq_solver") && cfg["gfnff"]["eeq_solver"].is_object())
        cfg["gfnff"]["eeq_solver"]["solve_method"] = EEQSolver::methodName(m);
}

// Claude Generated (Nov 2026): a solvent request that cannot be honoured is an error, not a gas-phase run.
// Checks name, model and reference state of the native solvation for gfn1, gfn2 and gfnff before the calculator is
// built (the solvent name accepts any case and the xtb aliases, see solvent_names.h).
void validateNativeSolvation(const std::string& host, const json& cfg)
{
    const char* scope = (host == "gfnff") ? "gfnff" : "xtb";
    auto find = [&](const char* key) -> const json* {
        if (cfg.contains(scope) && cfg[scope].is_object() && cfg[scope].contains(key)) return &cfg[scope][key];
        if (cfg.contains(key)) return &cfg[key];
        return nullptr;
    };
    auto fail = [&](const std::string& msg) {
        CurcumaLogger::error(msg);
        throw MethodCreationException(msg);
    };
    if (host == "gfnff") {
        // GFN-FF has ALPB only (gbsa maps to ALPB with a warning); the other models were silently ignored before.
        if (const json* m = find("solvent_model"); m && m->is_string()) {
            std::string sm = m->get<std::string>();
            std::transform(sm.begin(), sm.end(), sm.begin(), [](unsigned char c) { return std::tolower(c); });
            if (sm == "cosmo" || sm == "cpcm" || sm == "cpcmx")
                fail("solvent_model '" + sm + "' is not available for GFN-FF (alpb or gbsa, which runs ALPB); use gfn1/gfn2");
        }
    }
    int code = 0;   // 0 = not given
    if (host != "gfnff") {
        if (const json* m = find("solvent_model")) {
            if (m->is_string()) {
                code = curcuma::xtb::solventModelCode(m->get<std::string>());
                if (code < 0) fail("Unknown solvent_model '" + m->get<std::string>() + "' (alpb, gbsa, cosmo, cpcm, cpcmx or none)");
            } else if (m->is_number()) {
                code = static_cast<int>(std::lround(m->get<double>()));
            }
        }
    }
    const json* sv = find("solvent");
    std::string solvent;
    if (sv && sv->is_string()) solvent = sv->get<std::string>();
    else if (sv && sv->is_number()) solvent = sv->dump();
    double eps = -1.0;
    if (const json* e = find("solvent_epsilon"); e && e->is_number()) eps = e->get<double>();

    // CPCM-X (code 5, Nov 2026): a solvent of the CPCM-X database (names of CPCM-X data.f90), the database directory
    // must exist, single points on the CPU only (no gradient, no GPU path, no large_system_mode), gsolv only.
    if (code == 5) {
        if (curcuma::solvation::isGasPhase(solvent))
            fail("solvent_model cpcmx needs a solvent (-xtb.solvent <name>, e.g. water, hexane, acetonitrile)");
        const std::string name = curcuma::solvation::cpcmx::solventName(solvent);
        if (name.empty())
            fail(fmt::format("Unknown CPCM-X solvent '{}' (known: {})", solvent, curcuma::solvation::cpcmx::knownSolvents()));
        std::string db;
        if (const json* d = find("cpcmx_db"); d && d->is_string()) db = d->get<std::string>();
        std::vector<std::string> tried;
        const std::string dir = curcuma::solvation::cpcmx::findDatabase(db, &tried);
        if (dir.empty()) {
            std::string list;
            for (const auto& t : tried) list += (list.empty() ? "" : ", ") + t;
            fail("CPCM-X solvent database not found (tried: " + (list.empty() ? std::string("nothing") : list)
                 + "); set -xtb.cpcmx_db <dir> or CURCUMA_CPCMX_DB to a directory with the CPCM-X DB/xtb/<solvent>.cosmo "
                   "files (github.com/grimme-lab/CPCM-X, LGPL-3.0)");
        }
        if (!std::filesystem::exists(std::filesystem::path(dir) / (name + ".cosmo")))
            fail("CPCM-X solvent '" + name + "' is not in the database (missing " + (std::filesystem::path(dir) / (name + ".cosmo")).string() + ")");
        if (const json* st = find("solvent_state")) {
            curcuma::solvation::SolutionState s;
            if (st->is_string() && (!curcuma::solvation::parseSolutionState(st->get<std::string>(), s)
                                    || s != curcuma::solvation::SolutionState::GSolv))
                fail("solvent_state '" + st->get<std::string>() + "' is not available for solvent_model cpcmx (CPCM-X applies its own state correction)");
        }
        if (cfg.contains("gpu") && cfg["gpu"].is_string() && cfg["gpu"].get<std::string>() != "none" && !cfg["gpu"].get<std::string>().empty())
            fail("solvent_model cpcmx runs on the CPU only; remove -gpu");
        return;
    }

    // Native ddCOSMO (Nov 2026): a solvent name with an ALPB set, a number (dielectric constant) or solvent_epsilon > 0;
    // only the gsolv state (xtb applies no state shift to COSMO). Native CPCM (code 1, tblite's model on the same solver):
    // a name from tblite's solvent table, a number or solvent_epsilon; gsolv only (tblite rejects other states for CPCM).
    if (code == 4 || code == 1) {
        const bool cpcm = (code == 1);
        const char* tag = cpcm ? "cpcm" : "cosmo";
        if (curcuma::solvation::isGasPhase(solvent) && !(eps > 0.0)) return;
        const auto model = cpcm ? DdCosmoSolvation::Model::TbliteCpcm : DdCosmoSolvation::Model::XtbCosmo;
        if (!(eps > 0.0) && !DdCosmoSolvation::solventAvailable(host, solvent, model))
            fail(fmt::format("Unknown solvent '{}' for native {} {} ({}, a dielectric constant, or -xtb.solvent_epsilon)",
                             solvent, host, cpcm ? "CPCM" : "COSMO",
                             cpcm ? "a solvent of tblite's solvent table" : "a solvent with an ALPB parameter set"));
        if (const json* st = find("solvent_state")) {
            curcuma::solvation::SolutionState s;
            if (st->is_string() && (!curcuma::solvation::parseSolutionState(st->get<std::string>(), s)
                                    || s != curcuma::solvation::SolutionState::GSolv))
                fail("solvent_state '" + st->get<std::string>() + "' is not available for solvent_model " + tag + " (gsolv only)");
        }
        return;
    }
    if (solvent.empty() || curcuma::solvation::isGasPhase(solvent)) return;
    const bool alpb = (code != 2);
    std::string known;
    if (!ALPBSolvation::solventAvailable(host, alpb, solvent, &known))
        fail(fmt::format("Unknown solvent '{}' for native {} {} (names are case-insensitive; available: {})", solvent, host,
                         alpb ? "ALPB" : "GBSA", known));
    if (const json* st = find("solvent_state")) {
        curcuma::solvation::SolutionState s;
        if (st->is_string() && !curcuma::solvation::parseSolutionState(st->get<std::string>(), s))
            fail("Unknown solvent_state '" + st->get<std::string>() + "' (gsolv, bar1M or reference)");
    }
}

// Native GFN-FF with the optional GPU back-ends (-gpu cuda|rocm|vulkan|auto).
std::unique_ptr<ComputationalMethod> createNativeGfnff(const std::string& method, const json& config)
{
    validateNativeSolvation("gfnff", config);
    json gfnff_config = config;
    if (method == "gfnff-fast") {
        gfnff_config["static_charges"] = true;
        gfnff_config["static_cn"] = true;
        CurcumaLogger::warn("Method 'gfnff-fast': NON-POLARIZING fast GFN-FF - EEQ charges and "
            "CN/D4 are frozen after the first geometry for speed. Valid for equilibrium dynamics "
            "/ relaxation of pre-equilibrated systems only; NOT for charge transfer, ionic "
            "dynamics, large conformational change, or reactions. See docs/GFNFF_FAST_WP.md.");
    }
    const std::string gpu = resolveGpuMode(gfnff_config, "GFN-FF");
    fixEEQSolverChoice(gfnff_config, gpu);
    // Claude Generated (Nov 2026): the diagnostic factors hb_scale, repulsion_scale, dispersion_scale and coulomb_scale
    // exist only in the CPU workspace (FFWorkspace::calcHydrogenBondsScaled, calcTermScaled, postProcess); the GPU kernels
    // would ignore them, so any value other than 1.0 runs on the CPU (counted fallback, -gpu_strict stops).
    auto scaleFactor = [&gfnff_config](const char* key) {
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key)
            && gfnff_config["gfnff"][key].is_number())
            return gfnff_config["gfnff"][key].get<double>();
        if (gfnff_config.contains(key) && gfnff_config[key].is_number())
            return gfnff_config[key].get<double>();
        return 1.0;
    };
    std::string cpu_only_scale;
    for (const char* key : { "hb_scale", "repulsion_scale", "dispersion_scale", "coulomb_scale" })
        if (scaleFactor(key) != 1.0)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("{} = {}", key, scaleFactor(key));
    for (const char* key : { "hb_scale_inside", "hb_scale_cross", "hb_scale_outside" })
        if (scaleFactor(key) != 1.0)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("{} = {}", key, scaleFactor(key));
    if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("xbond")
        && gfnff_config["gfnff"]["xbond"].is_boolean() && !gfnff_config["gfnff"]["xbond"].get<bool>())
        cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("xbond = false");
    if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("hb_basicity_scale")
        && gfnff_config["gfnff"]["hb_basicity_scale"].is_string() && !gfnff_config["gfnff"]["hb_basicity_scale"].get<std::string>().empty())
        cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("hb_basicity_scale");
    if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("pair_repulsion")
        && gfnff_config["gfnff"]["pair_repulsion"].is_string() && !gfnff_config["gfnff"]["pair_repulsion"].get<std::string>().empty())
        cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("pair_repulsion");
    if (gpu != "none" && !cpu_only_scale.empty()) {
        CurcumaLogger::warn("GFN-FF: " + cpu_only_scale + " is implemented on the CPU only; using CPU");
        curcuma::reportGpuFallback("GFN-FF: a term-scale factor != 1 (" + cpu_only_scale + ") is not applied by the GPU path, calculation on the CPU", gpu);
    } else if (gpu != "none") {
        CurcumaLogger::info("GFN-FF: using GPU acceleration (" + gpu + ")");
        if (auto m = gpu_plugin::createGfnff(gpu, gfnff_config))
            return m;   // the plugin logs why when it declines (e.g. Vulkan: shaders not ported)
        // Claude Generated (Sep 2026, G2-11): a warning and a counted fallback, not info - an
        // invalid -gpu_device or a failed device init ended up here silently at verbosity 1.
        CurcumaLogger::warn("GFN-FF: the " + gpu + " plugin did not provide a backend; using CPU");
        curcuma::reportGpuFallback("GFN-FF: GPU plugin declined, calculation on the CPU", gpu);
    }
    CurcumaLogger::info("GFN-FF: using CPU implementation");
    return std::make_unique<GFNFFComputationalMethod>("gfnff", gfnff_config);
}

// External GFN1/GFN2 through TBLite (preferred) or the xtb binary.
std::unique_ptr<ComputationalMethod> createExternalGfn(const std::string& method, const json& config)
{
    const std::string gfn = (method == "xtb-gfn2") ? "gfn2" : "gfn1";
    if (MethodFactory::hasTBLite()) {
        CurcumaLogger::success("Method '" + method + "' resolved to TBLite " + gfn);
#ifdef USE_TBLITE
        return std::make_unique<TBLiteMethod>(gfn, config);
#endif
    }
    if (MethodFactory::hasXTB()) {
        CurcumaLogger::success("Method '" + method + "' resolved to external XTB " + gfn);
        return MethodFactory::createXTBExplicit(method, config);
    }
    throw MethodCreationException("Method '" + method + "' requires TBLite or XTB "
        "(cmake .. -DUSE_TBLITE=ON or -DUSE_XTB=ON)");
}

std::unique_ptr<ComputationalMethod> createTbliteExplicit(const std::string& method, const json& config)
{
#ifdef USE_TBLITE
    const std::string gfn = (method == "tblite-gfn2") ? "gfn2" : "gfn1";
    CurcumaLogger::info("TBLite " + gfn + ": using TBLite explicitly");
    return std::make_unique<TBLiteMethod>(gfn, config);
#else
    (void)config;
    throw MethodCreationException("Method '" + method
        + "' requires TBLite which was not compiled (cmake .. -DUSE_TBLITE=ON)");
#endif
}

auto always = []() { return true; };

} // namespace

// New method => add a row to this table AND to the method catalog (method_catalog.cpp: names, status, gradient,
// GPU, parameter groups); see docs/METHODS_OVERVIEW.md. ctest method_catalog_consistency fails otherwise.
const std::vector<MethodDescriptor>& MethodFactory::methodTable()
{
    static const std::vector<MethodDescriptor> table = {
        // ---- native QM (no external dependencies) ----
        { {"gfn2"}, "Quantum Methods (native)", "GFN2-xTB, native SCF (canonical; -gpu cuda|rocm|vulkan)",
          always, {{"Native xTB", always}},
          [](const std::string&, const json& c) { return createGFN2(c); } },
        { {"gfn2-pairs"}, "Quantum Methods (native)", "GFN2-xTB as pair decomposition of separate molecules (approximation, parallel, CPU)",
          always, {{"Native xTB", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<PairXtbMethod>(curcuma::xtb::MethodType::GFN2, c); } },
        { {"gfn2-in-gfnff"}, "Quantum Methods (native)", "GFN2-xTB region inside a GFN-FF system (subtractive QM/MM, mechanical embedding; -xtb.hybrid_qm_atoms)",
          always, {{"Native xTB + GFN-FF", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<HybridMethod>(curcuma::xtb::MethodType::GFN2, c); } },
        { {"gfn1-in-gfnff"}, "Quantum Methods (native)", "GFN1-xTB region inside a GFN-FF system (subtractive QM/MM, mechanical embedding; -xtb.hybrid_qm_atoms)",
          always, {{"Native xTB + GFN-FF", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<HybridMethod>(curcuma::xtb::MethodType::GFN1, c); } },
        { {"gfn1-pairs"}, "Quantum Methods (native)", "GFN1-xTB as pair decomposition of separate molecules (approximation, parallel, CPU)",
          always, {{"Native xTB", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<PairXtbMethod>(curcuma::xtb::MethodType::GFN1, c); } },
        { {"gfn1"}, "Quantum Methods (native)", "GFN1-xTB, native SCF (canonical; -gpu cuda|rocm|vulkan)",
          always, {{"Native xTB", always}},
          [](const std::string&, const json& c) { return createGFN1(c); } },
        { {"eht"}, "Quantum Methods (native)", "Extended Hueckel theory",
          always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<EHTMethod>(c); } },
        { {"pm3"}, "Quantum Methods (native)", "PM3 (NDDO)", always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<NDDOMethod>(NDDOMethodType::PM3, c); } },
        { {"mndo"}, "Quantum Methods (native)", "MNDO (NDDO)", always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<NDDOMethod>(NDDOMethodType::MNDO, c); } },
        { {"am1"}, "Quantum Methods (native)", "AM1 (NDDO)", always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<NDDOMethod>(NDDOMethodType::AM1, c); } },
        { {"pm6"}, "Quantum Methods (native)", "PM6 (NDDO)", always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> { return std::make_unique<NDDOMethod>(NDDOMethodType::PM6, c); } },
        // Claude Generated: native ab-initio QM engine. Each level is its own method
        // name; it is fixed here, never a parameter. Shared settings live in -qm.*
        // (the pre-Sep-2026 -dft.* scope is still merged).
        { {"hf", "lda", "pbe", "b3lyp", "tpss", "scan", "pbe-d4", "b3lyp-d4", "tpss-d4", "scan-d4"}, "Quantum Methods (native)",
          "Native ab-initio QM: hf = closed-shell RHF (validated vs ORCA); lda/pbe/b3lyp = closed-shell Kohn-Sham with analytic gradient (b3lyp VWN per -qm.vwn_variant, default vwn5); tpss/scan = closed-shell meta-GGA (WP11); -d4 = + native DFT-D4 (EEQ, ATM; energy and gradient, CPU; WP12 stage 4)",
          always, {{"Native", always}},
          [](const std::string& name, const json& c) -> std::unique_ptr<ComputationalMethod> {
              // WP12 stage 4 (Oct 2026): "<functional>-d4" = the functional plus native DFT-D4
              const bool d4 = name.size() > 3 && name.compare(name.size() - 3, 3, "-d4") == 0;
              const std::string m = d4 ? name.substr(0, name.size() - 3) : name;
              const QMFunctional f = (m == "hf")    ? QMFunctional::HF
                                    : (m == "lda")   ? QMFunctional::LDA
                                    : (m == "pbe")   ? QMFunctional::PBE
                                    : (m == "tpss")  ? QMFunctional::TPSS
                                    : (m == "scan")  ? QMFunctional::SCAN
                                                     : QMFunctional::B3LYP;
              CurcumaLogger::success("Method '" + name + "' resolved to native QM engine");
              return std::make_unique<QMMethod>(f, c, d4); } },
        // Claude Generated (Sep 2026): native HF-3c = HF/MINIX + D3(BJ) + gCP + SRB.
        // The external ORCA HF-3c is reachable as "orca-hf-3c".
        { {"hf-3c", "hf3c"}, "Quantum Methods (native)",
          "Native HF-3c (HF/MINIX + D3BJ + gCP + SRB; H-Ne, closed shell, energy only)",
          always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method 'hf-3c' resolved to native HF-3c");
              return std::make_unique<HF3CMethod>(c); } },
        // Claude Generated (Oct 2026, WP11): canonical closed-shell MP2 on the native RHF; energy only.
        { {"mp2", "scs-mp2", "sos-mp2"}, "Quantum Methods (native)",
          "Native canonical RMP2 / SCS-MP2 / SOS-MP2 on the native RHF (no RI; H-Rn with def2-ECP for Rb-Rn, closed shell; -qm.frozen_core)",
          always, {{"Native", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method '" + m + "' resolved to native canonical MP2");
              return std::make_unique<MP2Method>(m, c); } },
        // Claude Generated (Oct 2026): RI-MP2 on the native RHF (aux -qm.ri_mp2_aux, default def2-universal-JKFIT).
        { {"ri-mp2", "scs-ri-mp2", "sos-ri-mp2"}, "Quantum Methods (native)",
          "Native RI-MP2 / SCS / SOS on the native RHF (aux def2-universal-JKFIT by default, a JK set as correlation fitting basis; def2-<X>-RIFIT = def2-<X>/C via -qm.ri_mp2_aux; H-Rn with def2-ECP for Rb-Rn, closed shell, energy only)",
          always, {{"Native", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method '" + m + "' resolved to native RI-MP2");
              return std::make_unique<MP2Method>(m, c); } },
        // Claude Generated (Oct 2026, WP12 stage 1): double hybrids = hybrid KS SCF + scaled PT2 on the KS orbitals
        // (+ D3(BJ) for the -d3bj names); table and sources in qm_methods/double_hybrid_method.cpp; energy only.
        { {"b2plyp", "b2plyp-d3bj", "b2gp-plyp", "b2gp-plyp-d3bj", "dsd-blyp", "dsd-blyp-d3bj", "dsd-pbep86",
           "dsd-pbep86-d3bj", "dsd-pbeb95-d3bj", "revdsd-pbep86", "revdsd-pbep86-d4", "b2plyp-d4", "b2gp-plyp-d4"},
          "Quantum Methods (native)",
          "Native double hybrids (KS hybrid + c_os/c_ss PT2 with RI, -qm.dh_pt2; D3(BJ) for -d3bj names, native D4 (EEQ, ATM) for -d4 names; H-Rn with def2-ECP for Rb-Rn, closed shell, analytic gradient)",
          always, {{"Native", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method '" + m + "' resolved to native double hybrid");
              return std::make_unique<DoubleHybridMethod>(m, c); } },
        // Claude Generated (Oct 2026, WP13): canonical closed-shell CCSD on the native RHF; energy only.
        { {"ccsd"}, "Quantum Methods (native)",
          "Native canonical RCCSD on the native RHF (exact integrals, no RI; H-Rn with def2-ECP for Rb-Rn, closed shell, energy only; -qm.frozen_core, -qm.cc_*)",
          always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method 'ccsd' resolved to native canonical RCCSD");
              return std::make_unique<CCSDMethod>(c); } },
        // Claude Generated (Oct 2026, WP15): local PNO-based RI-MP2 on the native RHF; energy only.
        { {"lmp2", "local-ri-mp2"}, "Quantum Methods (native)",
          "Native local PNO-RI-MP2 (Pipek-Mezey/Boys LMOs, BP+radius PAO domains, T_CutPNO; aux -qm.ri_mp2_aux; closed shell, energy only, tested on H/C/N/O only; -qm.lmp2_*)",
          always, {{"Native", always}},
          [](const std::string&, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method 'lmp2' resolved to native local PNO-RI-MP2");
              return std::make_unique<LMP2Method>(c); } },
        // ---- native force fields ----
        { {"gfnff", "gfnff-fast"}, "Force Fields (native)", "GFN-FF, native (gfnff-fast: frozen charges/CN; -gpu cuda|rocm)",
          always, {{"Native", always},
                   {"Native+GPU", []() { return gpu_plugin::available("cuda") || gpu_plugin::available("rocm"); }}},
          [](const std::string& m, const json& c) { return createNativeGfnff(m, c); } },
        { {"uff", "uff-d3", "qmdff"}, "Force Fields (native)", "UFF / UFF-D3 / QMDFF (ForceField engine)",
          always, {{"ForceField", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method '" + m + "' resolved to ForceField");
              return std::make_unique<ForceFieldMethod>(m, c); } },
        { {"cg", "cg-lj"}, "Force Fields (native)", "Coarse-grained LJ spheres/ellipsoids (cg_default via -load_ff_json FILE)",
          always, {{"ForceField", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method '" + m + "' resolved to ForceField (coarse-grained)");
              return std::make_unique<ForceFieldMethod>(m, c); } },
        // ---- external QM providers ----
        { {"ipea1"}, "Quantum Methods (external providers)", "iPEA1-xTB via TBLite",
          hasTBLite, {{"TBLite", hasTBLite}},
          [](const std::string&, const json& c) { return createIPEA1(c); } },
        { {"tblite-gfn1", "tblite-gfn2"}, "Quantum Methods (external providers)", "GFN1/GFN2-xTB via TBLite explicitly",
          hasTBLite, {{"TBLite", hasTBLite}},
          [](const std::string& m, const json& c) { return createTbliteExplicit(m, c); } },
        { {"xtb-gfn1", "xtb-gfn2"}, "Quantum Methods (external providers)", "GFN1/GFN2-xTB: TBLite > xtb binary",
          []() { return hasTBLite() || hasXTB(); }, {{"TBLite", hasTBLite}, {"XTB", hasXTB}},
          [](const std::string& m, const json& c) { return createExternalGfn(m, c); } },
        { {"xtb-gfnff"}, "Quantum Methods (external providers)", "GFN-FF: external Fortran GFN-FF > xtb binary > native",
          always, {{"External GFN-FF", hasGFNFF}, {"XTB", hasXTB}, {"Native", always}},
          [](const std::string&, const json& c) { return createGFNFF(c); } },
        { m_ulysses_methods, "Quantum Methods (external providers)", "Ulysses semi-empirical methods (PM6, AM1, ..., ugfn2; -d3h4x / -d3h+ variants)",
          hasUlysses, {{"Ulysses", hasUlysses}},
          [](const std::string& m, const json& c) { return createUlyssesExplicit(m, c); } },
        // ---- learned correction on top of another method ----
        // Plain name only; the 'deltaml:<path>' shorthand is handled in create() before the lookup.
        { {"deltaml"}, "Machine Learning", "Delta-ML: base method + learned correction (-deltaml.model or 'deltaml:<model.json>')",
          always, {{"Native", always}},
          [](const std::string& m, const json& c) -> std::unique_ptr<ComputationalMethod> {
              CurcumaLogger::success("Method 'deltaml' resolved to delta-ML corrected method");
              json ml_config = c;
              ml_config["method"] = m;
              auto ml = std::make_unique<DeltaMLMethod>(ml_config);
              if (ml->hasError())
                  throw MethodCreationException(ml->getErrorMessage());
              return ml; } },
        // ---- dispersion-only ----
        { {"d3"}, "Dispersion Corrections", "DFT-D3 (external s-dftd3)", hasD3, {{"DFT-D3", hasD3}},
          [](const std::string&, const json& c) { return createDFTD3(c); } },
        { {"d4"}, "Dispersion Corrections", "DFT-D4 (external cpp-d4)", hasD4, {{"DFT-D4", hasD4}},
          [](const std::string&, const json& c) { return createDFTD4(c); } },
        // ---- ORCA (external process) ----
        { {"orca-hf-3c", "b97-3c", "r2scan-3c", "pbeh-3c", "orca"}, "ORCA (external process)", "ORCA composite methods / custom input (-orca_input)",
          hasOrca, {{"ORCA", hasOrca}},
          [](const std::string& m, const json& c) { return createOrca(m, c); } },
    };
    return table;
}

const MethodDescriptor* MethodFactory::findMethod(const std::string& lower_name)
{
    for (const auto& d : methodTable())
        for (const auto& n : d.names)
            if (n == lower_name) return &d;
    return nullptr;
}

const std::vector<std::string>& MethodFactory::methodParameterScopes()
{
    // JSON sub-scopes that carry method-specific parameters (controller["gfnff"], ...).
    // Union of the registry modules of the energy methods plus the legacy dotted-flag
    // scopes; consumed by EnergyCalculator, the opt/sp driver, SimpleMD and ConfSearch.
    static const std::vector<std::string> scopes = {
        "gfnff", "eeq_solver", "gfnff_external", "forcefield", "uff", "qmdff",
        "xtb", "tblite", "ulysses", "eht", "orca", "qm", "dft",
        "d3", "d4", "dftd3", "dftd4", "d3param", "d4param", "deltaml",
        "scf"   // shared SCF knobs (scf_parameters.h), Oct 2026
    };
    return scopes;
}

namespace {
// Native NDDO rows of methodTable(); they precede the Ulysses row with the same names.
bool isNativeNddo(const std::string& m)
{
    return m == "pm3" || m == "am1" || m == "mndo" || m == "pm6";
}
bool isExternalXtbGfn(const std::string& m)
{
    return m == "xtb-gfn1" || m == "xtb-gfn2";
}
}

// Claude Generated (Oct 31, 2026): routing scope and shared-scf membership come from the method catalog
// (method_catalog.cpp, route_scope and the groups of module "scf"), the one source for help, the warning
// about unread parameters and the flat-flag routing. The former name lists here (isNativeQm, ngfn1/ngfn2)
// were removed; the derived values are identical for every MethodFactory name (curcuma -check_method_catalog routes).
std::string MethodFactory::parameterScopeForMethod(const std::string& method_name)
{
    return MethodCatalog::routeScope(method_name);
}

bool MethodFactory::readsSharedScfScope(const std::string& method_name)
{
    return MethodCatalog::readsSharedScf(method_name);
}

// Claude Generated (Nov 2026): see method_factory.h. The plugin classes (GFNFFGpuMethodImpl<Backend>) are not
// visible here; they are recognised as "has a GFNFF object, but is not the CPU wrapper".
bool MethodFactory::isGpuGfnffMethod(const ComputationalMethod& method)
{
    return method.gfnffInstance() != nullptr && dynamic_cast<const GFNFFComputationalMethod*>(&method) == nullptr;
}

// Claude Generated (Nov 2026, A3b guard): one decision for EnergyCalculator::setMolecule() and the deltaml base.
bool MethodFactory::periodicCellNeedsCpu(const Mol& mol, const ComputationalMethod& method)
{
    if (!mol.m_has_pbc || !isGpuGfnffMethod(method))
        return false;
    // Claude Generated (Nov 2026, S1/S2): opt-in release of the device path. -gfnff.gpu_periodic true keeps the GPU:
    // with coulomb_ewald true (default) as the S2 hybrid (local terms on the device, periodic EEQ and Ewald Coulomb on
    // the host, periodic energy), with coulomb_ewald false as the S1 minimum-image Coulomb (non-periodic EEQ). A backend
    // without the minimum-image kernels is refused by the wrapper's setMolecule() itself (none today: CUDA and ROCm have them).
    if (const GFNFF* g = method.gfnffInstance(); g && g->gpuPeriodicRequested())
        return false;
    // Message updated Nov 23, 2026: CUDA has the periodic hybrid (S1-S3, A1) since Nov 2026, but only on request.
    CurcumaLogger::warn("periodic cell set: the GPU GFN-FF periodic path is opt-in (-gfnff.gpu_periodic true, CUDA and ROCm), using CPU");
    curcuma::reportGpuFallback("GFN-FF: periodic cell set without -gfnff.gpu_periodic true, calculation on the CPU",
                               fmt::format("{} atoms", mol.m_number_atoms));
    return true;
}

void MethodFactory::applySharedScfScope(json& config, const std::string& method_name)
{
    if (!config.is_object())
        return;
    std::string m = method_name;
    std::transform(m.begin(), m.end(), m.begin(), ::tolower);
    auto& reg = ParameterRegistry::getInstance();
    auto lower = [](std::string s) {
        s = curcuma::normalizeKey(s);
        return s;
    };

    // (1) Canonical names in the scf scope; the "method default" markers are dropped.
    json scf = json::object();
    if (config.contains("scf") && config["scf"].is_object()) {
        for (const auto& [key, value] : config["scf"].items()) {
            const std::string canon = reg.resolveAlias("scf", key);
            if (canon.empty()) {
                CurcumaLogger::warn("Unknown SCF parameter -scf." + key + " ignored; see curcuma -help_module scf.");
                continue;
            }
            const bool num = value.is_number();
            const double v = num ? value.get<double>() : 0.0;
            if ((canon == "scf_threshold" || canon == "scf_damping") && num && v <= 0.0)
                continue;
            if ((canon == "scf_max_iterations" || canon == "scf_diis_subspace") && num && std::lround(v) <= 0)
                continue;
            if (canon == "scf_diis_start" && num && std::lround(v) < 0)
                continue;
            if (canon == "scf_mode" && value.is_string() && lower(value.get<std::string>()) == "auto")
                continue;
            scf[canon] = value;
        }
        config["scf"] = scf;
    }

    // (2) External wrappers read their own names through ConfigManager(<module>).
    // target[name] is set unless the target scope already sets it (any spelling).
    auto scope_sets = [&](const std::string& module, const std::string& name,
                          const std::vector<std::string>& spellings) {
        if (!config.contains(module) || !config[module].is_object())
            return false;
        for (const auto& [key, value] : config[module].items()) {
            (void)value;
            if (reg.resolveAlias(module, key) == name)
                return true;
            for (const auto& s : spellings)
                if (lower(key) == lower(s))
                    return true;
        }
        return false;
    };
    auto copy_to = [&](const std::string& module, const std::string& name,
                       const std::vector<std::string>& spellings, const json& value) {
        if (scope_sets(module, name, spellings))
            return;
        if (!config.contains(module) || !config[module].is_object())
            config[module] = json::object();
        config[module][name] = value;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::param("scf -> " + module + "." + name, value.dump());
    };
    // First present spelling in a scope, or null.
    auto value_in = [&](const std::string& module, const std::vector<std::string>& spellings) -> json {
        if (!config.contains(module) || !config[module].is_object())
            return json();
        for (const auto& [key, value] : config[module].items())
            for (const auto& s : spellings)
                if (lower(key) == lower(s))
                    return value;
        return json();
    };

    auto in = [&m](const std::vector<std::string>& v) { return std::find(v.begin(), v.end(), m) != v.end(); };
    const bool tblite_family = m.rfind("tblite-", 0) == 0 || in(m_tblite_methods);
    const bool ulysses_family = in(m_ulysses_methods) && !isNativeNddo(m);
    const std::vector<std::string> maxiter_spellings = { "max_iterations", "SCFmaxiter", "scf_max_iterations" };

    // xtb-gfn1/2 runs on TBLite when it is built, else on the xtb binary; its flat flags land in
    // the xtb scope (parameterScopeForMethod). Both providers get the values under their names.
    if (isExternalXtbGfn(m)) {
        const json xtb_maxiter = value_in("xtb", maxiter_spellings);
        if (!xtb_maxiter.is_null()) {
            copy_to("xtb", "max_iterations", { "max_iterations" }, xtb_maxiter);
            copy_to("tblite", "max_iterations", maxiter_spellings, xtb_maxiter);
        }
        for (const std::string key : { "electronic_temperature", "spin" }) {
            const json v = value_in("xtb", { key });
            if (!v.is_null())
                copy_to("tblite", key, { key }, v);
        }
    }
    if (scf.contains("scf_max_iterations")) {
        const json& n = scf["scf_max_iterations"];
        if (tblite_family || isExternalXtbGfn(m))
            copy_to("tblite", "max_iterations", maxiter_spellings, n);
        if (isExternalXtbGfn(m))
            copy_to("xtb", "max_iterations", maxiter_spellings, n);
        if (ulysses_family)
            copy_to("ulysses", "max_iterations", maxiter_spellings, n);
    }
    if (scf.contains("scf_damping") && (tblite_family || isExternalXtbGfn(m)))
        copy_to("tblite", "damping", { "damping", "tb_damping" }, scf["scf_damping"]);
}

std::unique_ptr<ComputationalMethod> MethodFactory::create(const std::string& method_name, const json& config_in) {
    std::string method = method_name;
    std::transform(method.begin(), method.end(), method.begin(), ::tolower);

    CurcumaLogger::info("MethodFactory::create called");
    CurcumaLogger::param("requested_method", method_name);
    CurcumaLogger::param("normalized_method", method);

    // Oct 2026: resolve the shared "scf" scope once for every method (scf_parameters.h).
    json config = config_in;
    applySharedScfScope(config, method);

    // 'deltaml:<path>' survives capabilities that rebuild their sub-configuration from the
    // method name alone. Pass the ORIGINAL spelling: the lowercased copy is only for dispatch,
    // and the ':<path>' suffix is a file name (case-folding breaks models with upper-case names).
    if (method.rfind("deltaml:", 0) == 0) {
        CurcumaLogger::success("Method 'deltaml' resolved to delta-ML corrected method");
        json ml_config = config;
        ml_config["method"] = method_name;
        auto ml = std::make_unique<DeltaMLMethod>(ml_config);
        if (ml->hasError())
            throw MethodCreationException(ml->getErrorMessage());
        return ml;
    }

    if (const MethodDescriptor* d = findMethod(method)) {
        if (!d->available()) {
            std::string providers;
            for (const auto& p : d->providers) providers += (providers.empty() ? "" : ", ") + p.first;
            throw MethodCreationException(fmt::format(
                "Method '{}' is not available in this build (needs one of: {}). "
                "Run 'curcuma --methods' for the compiled-in providers.", method, providers));
        }
        return d->create(method, config);
    }

    auto available = getAvailableMethods();
    auto suggestions = StringUtils::find_closest_matches(method_name, available, 3, 3);
    CurcumaLogger::error_fmt("Unknown computational method: '{}'", method_name);
    if (!suggestions.empty()) {
        CurcumaLogger::error("Did you mean one of these?");
        for (const auto& suggestion : suggestions)
            CurcumaLogger::error_fmt("  - {}", suggestion);
    } else {
        CurcumaLogger::error("Run 'curcuma --methods' to see available methods");
    }
    throw MethodCreationException(fmt::format("Unknown computational method: '{}'", method_name));
}

std::vector<std::string> MethodFactory::getAvailableMethods() {
    std::vector<std::string> available;
    for (const auto& d : methodTable())
        if (d.available())
            available.insert(available.end(), d.names.begin(), d.names.end());
    return available;
}

bool MethodFactory::isMethodAvailable(const std::string& method_name) {
    std::string m = method_name;
    std::transform(m.begin(), m.end(), m.begin(), ::tolower);
    const MethodDescriptor* d = findMethod(m);
    return d && d->available();
}

json MethodFactory::getMethodInfo(const std::string& method_name) {
    json info;
    info["method"] = method_name;
    info["available"] = isMethodAvailable(method_name);
    info["type"] = "unknown";
    info["providers"] = json::array();
    std::string m = method_name;
    std::transform(m.begin(), m.end(), m.begin(), ::tolower);
    if (const MethodDescriptor* d = findMethod(m)) {
        info["type"] = (d->providers.size() > 1) ? "priority_based" : "explicit";
        info["family"] = d->family;
        info["description"] = d->description;
        for (const auto& p : d->providers)
            info["providers"].push_back({{"name", p.first}, {"available", p.second()}});
        if (m == "gfnff" || m == "gfnff-fast")
            info["gpu_support"] = gpu_plugin::available("cuda") || gpu_plugin::available("rocm");
    }
    return info;
}

void MethodFactory::printAvailableMethods() {
    fmt::print("=== Available Curcuma Methods ===\n");
    std::string current_family;
    for (const auto& d : methodTable()) {
        if (d.family != current_family) {
            current_family = d.family;
            fmt::print("\n{}:\n", current_family);
        }
        std::string names;
        if (d.names.size() <= 5) {
            for (const auto& n : d.names) names += (names.empty() ? "" : " / ") + n;
        } else {
            names = d.names.front() + " (+" + std::to_string(d.names.size() - 1) + " more)";
        }
        std::string providers;
        for (const auto& p : d.providers)
            if (p.second()) providers += (providers.empty() ? "" : " > ") + p.first;
        fmt::print("  - {:<26} {}  [{}]\n", names + ":", d.description,
                   providers.empty() ? "UNAVAILABLE" : providers);
    }
    std::string plugins;
    for (const auto& b : gpu_plugin::knownBackends())
        if (gpu_plugin::available(b)) plugins += (plugins.empty() ? "" : ", ") + b;
    fmt::print("\nGPU plugins next to the executable: {}\n", plugins.empty() ? "none" : plugins);
    // Claude Generated (Sep 2026, multi-GPU): the devices each plugin can see, with the
    // indices `-gpu_device` / `-gpu_devices` refer to (after CUDA_VISIBLE_DEVICES etc.).
    for (const auto& b : gpu_plugin::knownBackends()) {
        if (!gpu_plugin::available(b)) continue;
        const int n = gpu_plugin::deviceCount(b);
        fmt::print("  {}: {} device(s)\n", b, n);
        // Claude Generated (Sep 2026): which distributed-eigensolver backend this build can
        // use for ONE large molecule on several GPUs. "mg" alone is the deprecated fallback
        // and measured 15x slower than a single GPU on polymer_2x, so a cluster build that
        // ends up there should be rebuilt with cuSOLVERMp/cuBLASMp/NCCL.
        const std::string mgpu = gpu_plugin::mgpuBackends(b);
        if (!mgpu.empty()) {
            const bool has_mp = mgpu.find("mp") != std::string::npos;
            fmt::print("    multi-GPU eigensolver: {}{}\n", mgpu,
                       has_mp ? " (cuSOLVERMp)" : " (cusolverMg fallback)");
            if (!has_mp)
                fmt::print("      optional; single-GPU runs, -gpu_devices batches and "
                           "-gpu_density_devices are unaffected. To split ONE molecule's "
                           "eigensolve, rebuild with cuSOLVERMp/cuBLASMp/NCCL; otherwise "
                           "-gpu_eigensolver_devices none is the faster choice here.\n");
        }
        for (int i = 0; i < n; ++i) {
            const json info = gpu_plugin::deviceInfo(b, i);
            if (info.empty()) continue;
            const double gb = info.value("memory_total_bytes", std::uint64_t(0)) / 1073741824.0;
            fmt::print("    [{}] {}  {:.1f} GB  {}\n", i, info.value("name", std::string("?")), gb,
                       info.contains("compute_capability") ? "cc " + info["compute_capability"].get<std::string>() : "");
        }
    }
    fmt::print("===================================\n");
}
