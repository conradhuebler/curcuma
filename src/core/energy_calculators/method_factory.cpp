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
    "uff", "uff-d3", "d3", "qmdff", "gfnff", "gfnff-fast", "revgfnff", "gfnff-rev"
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
        CurcumaLogger::warn(std::string(label) + ": -gpu auto was removed; name the backend (-gpu cuda|rocm|vulkan|sycl) or omit -gpu "
            "for the CPU. Using CPU.");
        curcuma::reportGpuFallback(std::string(label) + ": -gpu auto was removed, calculation on the CPU", gpu_mode);
        return "none";
    }
    const auto& known = gpu_plugin::knownBackends();
    if (std::find(known.begin(), known.end(), gpu_mode) == known.end()) {
        CurcumaLogger::warn(std::string(label) + ": unknown -gpu value '" + gpu_mode
            + "' (use cuda|rocm|vulkan|sycl|cpu). Using CPU.");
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
    // rev-gfnff stage 1 (Claude Generated, Sep 2026): its own method name so that `gfnff`
    // stays bit-identical. The preset switches the continuous-bond-order kernels on and
    // turns the empirical react filters off, which the over-coordination energy replaces.
    // Claude Generated (Dec 6, 2026): DESIGN RULE for every revgfnff parameter that a preset sets or a rule reads (operator decision, docs/REV_GFNFF_RULES_OVERVIEW.md
    // head): no group parameters. Parameters are atom-specific or element-species-specific (element x valence state/hybridisation x charge state);
    // no functional-group, fragment-class or bond-class tables. The environment enters through CN, bond order and charge dependence only.
    // Clarified Dec 9, 2026: per element pair (two atoms) is allowed, per group of three or more atoms or per functional group/fragment class is not.
    if (method == "revgfnff" || method == "gfnff-rev") {
        gfnff_config["rev_enabled"] = true;
        gfnff_config["react_valence_cap"] = false;
        gfnff_config["react_refractory_scans"] = 0;
        gfnff_config["react_exchange_scans"] = 0;
        gfnff_config["react_check_every"] = 1;   // a term must join the lists while its weight is still ~0
        // Claude Generated (Oct 10, 2026): the inversion out-of-plane term's reference role
        // assignment (ssort) has a genuine symmetry bug (energy depends on atom numbering, up
        // to 9.9 kcal/mol on 106 GMTKN55 structures) with no r2SCAN-3c accuracy cost to fixing
        // it (orbit: MAD 38.00 vs reference's 38.04) - unlike plain gfnff, revgfnff accepts
        // this deliberate deviation from port fidelity by default. Respects an explicit flag.
        if (!gfnff_config.contains("inversion_role_rule"))
            gfnff_config["inversion_role_rule"] = "orbit";
        // Claude Generated (Nov 20, 2026): react-MD guards on by default for revgfnff (docs/REV_GFNFF_REACT_HEAT_2026-11-19.md,
        // section "Default"): `rev_react_p1_definite` and `rev_fading_remove_in_place` only matter in topology_mode react
        // (react slot/corner sets and fading wells) and are set only there, so static and constant-topology runs pay no
        // extra Cholesky; `hb_qassist_kcap` 18.45 kcal/mol (acceptor 10.4 + donor 8.05, the two excess-charge limits of the
        // fit species) changed 0 of 2972 static structures. Plain gfnff gets none of this (its PARAM defaults stay).
        // An explicit flag, flat or under the "gfnff" scope, always wins.
        auto cfgHas = [&gfnff_config](const char* key) {
            return gfnff_config.contains(key)
                || (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key));
        };
        auto cfgStr = [&gfnff_config](const char* key) -> std::string {
            if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key)
                && gfnff_config["gfnff"][key].is_string())
                return gfnff_config["gfnff"][key].get<std::string>();
            if (gfnff_config.contains(key) && gfnff_config[key].is_string())
                return gfnff_config[key].get<std::string>();
            return "";
        };
        if (!cfgHas("hb_qassist_kcap"))
            gfnff_config["hb_qassist_kcap"] = 18.45;
        // Claude Generated (Nov 20, 2026): `cn_zero_guard` (Known Issue #43) for every revgfnff run. Gradient only: the Coulomb
        // TERM 1b q*cnf/(2 sqrt(CN)+1e-16) is set to 0 where the FP64 CN is exactly 0 (an isolated charged atom), which is the
        // derivative of the energy actually evaluated there; energies and every structure without a CN = 0 atom stay bitwise.
        // react MD made the spike (ahb21-fluoride-water, 18.8 Eh/A at d(F...H) = 2.2497 A) and constant-topology MD meets the
        // same atom state, so the switch is not tied to topology_mode (docs/REV_GFNFF_CN_ZERO_GUARD_2026-11-20.md).
        if (!cfgHas("cn_zero_guard"))
            gfnff_config["cn_zero_guard"] = true;
        if (cfgStr("topology_mode") == "react") {
            if (!cfgHas("rev_react_p1_definite"))
                gfnff_config["rev_react_p1_definite"] = true;
            if (!cfgHas("rev_fading_remove_in_place"))
                gfnff_config["rev_fading_remove_in_place"] = true;
            // Claude Generated (Nov 28, 2026, operator decision, docs/REV_GFNFF_PT_STORM.md, docs/REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md):
            // `rev_metal_form_guard` only touches pairs with a metal end, so it is a no-op for metal-free systems (360/360
            // neutral react runs bitwise equal to the same arm without it) and cuts the rebuild storm of metal clusters about
            // 100x (Pt4, n = 8). `rev_window_c2` is NOT part of the preset (it changes the window of every pair).
            if (!cfgHas("rev_metal_form_guard"))
                gfnff_config["rev_metal_form_guard"] = true;
            // Claude Generated (Dec 5, 2026, operator decision, docs/REV_GFNFF_EEQ_PHASE2_REG.md): `eeq_phase2_reg` smooths the
            // Phase-2 EEQ at a short contact (pole at H...H ~0.6 A); charged react clusters collapsed in 6/50 runs without and
            // 0/50 with it (Fisher p = 0.027); it acts only where two atoms of unlike charge come closer than the floor.
            // Only with react: on the GPU the term has no device path and takes the counted CPU fallback (react already does).
            if (!cfgHas("eeq_phase2_reg"))
                gfnff_config["eeq_phase2_reg"] = true;
            // Claude Generated (Dec 6, 2026, operator decision, docs/REV_GFNFF_REACT_R5.md): the corner loop skips non-slot corners whose blend
            // weight is exactly zero; result-identical in 5 systems (trajectory, energy and gradient of every call), 1.10-1.43x faster in event-heavy runs.
            if (!cfgHas("react_skip_zero_weight_corners"))
                gfnff_config["react_skip_zero_weight_corners"] = true;
        }
        // Claude Generated (Dec 1, 2026, operator decision, docs/REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md section 0/5):
        // preset bundle B1s = the state above (B0, commit 7160a2e3) + WELL + K2 + PT + SOFT. Every flag is set only when
        // the user did not give it (flat or under "gfnff"), so an explicit -gfnff.rev_well_form mg3 etc. wins.
        // The two WELL sub-parameters are read by the well forms mixed/sigmapi/strength; they are set only when the
        // resolved well form is 'strength' (preset or explicit), so an explicit mg3/mixed/sigmapi keeps its own state
        // (ionic 8 would only warn under mg3, min_ring 7 would change mixed/sigmapi). rev_frag_soft_charge acts only
        // with a net charge, no cell, eeq charges and constant topology (GFNFF::buildFragSoftCoupling()).
        // -gfnff.rev_preset b0 restores B0 bit for bit (none of the lines below). Known gap (TODO.md #42): an
        // -export_run file lists every PARAM default explicitly, so its -import_config replay overrides the preset.
        // Claude Generated (Dec 6, 2026, operator decision, docs/REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md section 0,
        // docs/REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md): preset B2 = B1s + rev_well_strength_pi 0.555 +
        // rev_well_strength_ring4 0.074 is the default; b1s (Dec 1, 2026) stays selectable. Both depth parameters are read
        // only by the well form strength (gfnff_method.cpp generateBondsNative/prepareWellForms), so they are set only when
        // the form resolves to strength, like ionic/min_ring above.
        {
            std::string preset = cfgStr("rev_preset");
            std::transform(preset.begin(), preset.end(), preset.begin(), [](unsigned char c) { return std::tolower(c); });
            if (preset.empty())
                preset = "b2";
            if (preset != "b2" && preset != "b1s" && preset != "b0")
                throw MethodCreationException("revgfnff: rev_preset must be b2 (default since Dec 6, 2026), b1s (the "
                                              "default of Dec 1, 2026) or b0 (the preset of Nov 28, 2026), got '" + preset + "'");
            if (preset == "b1s" || preset == "b2") {
                // WELL
                if (!cfgHas("rev_well_form"))
                    gfnff_config["rev_well_form"] = "strength";
                if (cfgStr("rev_well_form") == "strength") {
                    if (!cfgHas("rev_well_strength_ionic"))
                        gfnff_config["rev_well_strength_ionic"] = 8.0;
                    if (!cfgHas("rev_well_mixed_hb_min_ring"))
                        gfnff_config["rev_well_mixed_hb_min_ring"] = 7;
                    // B2 (Dec 6, 2026): the two RWP2 levers
                    if (preset == "b2") {
                        if (!cfgHas("rev_well_strength_pi"))
                            gfnff_config["rev_well_strength_pi"] = 0.555;
                        if (!cfgHas("rev_well_strength_ring4"))
                            gfnff_config["rev_well_strength_ring4"] = 0.074;
                        // Claude Generated (Dec 12, 2026, operator decision, RWP-Q Q23,
                        // docs/REV_GFNFF_Q23_PRESET_SKIP_H_2026-12-12.md): the Q17 tail match on form-6 bonds without an H end
                        // (read only by the form-6 kernel, i.e. well forms sigmapi/strength, so set with strength like pi/ring4).
                        // -gfnff.rev_well_tail_match_skip_h false restores b2 of Dec 6 - Dec 12, 2026 bit for bit.
                        if (!cfgHas("rev_well_tail_match_skip_h"))
                            gfnff_config["rev_well_tail_match_skip_h"] = true;
                    }
                }
                // K2, PT, SOFT
                for (const char* key : { "rev_share_halogen_donor", "rev_over_exclude_halogen_pairs", "rev_share_h_first",
                         "rev_share_halonium_rule", "rev_x_bridge_share", "rev_frag_soft_charge" })
                    if (!cfgHas(key))
                        gfnff_config[key] = true;
            }
        }
        // Claude Generated (Nov 2026, revgfnff GPU hybrid, docs/REV_GFNFF_GPU.md): with rev_gpu_hybrid (default true) a
        // requested -gpu reaches the plugin, which runs the device/host hybrid or takes the counted CPU fallback (ROCm,
        // cell, react, sqe). rev_gpu_hybrid false restores the old rule: revgfnff ignores -gpu.
        if (config.contains("gpu") && config["gpu"].is_string() && config["gpu"].get<std::string>() != "none"
            && config["gpu"].get<std::string>() != "") {
            bool hybrid = true;
            if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("rev_gpu_hybrid")
                && gfnff_config["gfnff"]["rev_gpu_hybrid"].is_boolean())
                hybrid = gfnff_config["gfnff"]["rev_gpu_hybrid"].get<bool>();
            else if (gfnff_config.contains("rev_gpu_hybrid") && gfnff_config["rev_gpu_hybrid"].is_boolean())
                hybrid = gfnff_config["rev_gpu_hybrid"].get<bool>();
            if (!hybrid) {
                CurcumaLogger::warn("Method 'revgfnff' with rev_gpu_hybrid false is CPU-only; ignoring -gpu");
                gfnff_config["gpu"] = "none";
            }
        }
        CurcumaLogger::info("rev-gfnff stage 1: continuous bond order, blended repulsion, over-coordination energy "
                            "(docs/REV_GFNFF_ROADMAP.md); AI-generated, machine-tested only; reactive MD needs dt <= 0.25 fs");
    }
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
    // Claude Generated (Nov 2026, revgfnff GPU hybrid): with rev_enabled and rev_gpu_hybrid the plugin evaluates the rev
    // terms (hb_coop_term, hb_qassist, ion_q2_k, the rev family itself) on the host next to the device kernels, so these
    // switches no longer force the CPU; the per-kernel scale factors and hb_cooperativity (device kernels) still do.
    bool rev_host = false;
    {
        bool rev = false, hybrid = true;
        auto rd = [&](const char* key, bool& out) {
            if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key)
                && gfnff_config["gfnff"][key].is_boolean())
                out = gfnff_config["gfnff"][key].get<bool>();
            else if (gfnff_config.contains(key) && gfnff_config[key].is_boolean())
                out = gfnff_config[key].get<bool>();
        };
        rd("rev_enabled", rev);
        rd("rev_gpu_hybrid", hybrid);
        rev_host = rev && hybrid;
    }
    // Nov 29, 2026 (GPU parity, docs/REV_GFNFF_GPU.md section 10): coulomb_14_oo_scale is no longer in this list; the
    // GPU wrapper applies it (host EEQ route + host pair correction, CUDA) or takes a counted fallback (other backends).
    for (const char* key : { "hb_scale", "repulsion_scale", "dispersion_scale", "coulomb_scale" })
        if (scaleFactor(key) != 1.0)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("{} = {}", key, scaleFactor(key));
    // hb_cooperativity / hb_anticooperativity (Claude Generated, Nov 2026): same CPU-only rule, neutral value 0
    for (const char* key : { "hb_cooperativity", "hb_anticooperativity" }) {
        double v = 0.0;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key)
            && gfnff_config["gfnff"][key].is_number())
            v = gfnff_config["gfnff"][key].get<double>();
        else if (gfnff_config.contains(key) && gfnff_config[key].is_number())
            v = gfnff_config[key].get<double>();
        if (v != 0.0)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("{} = {}", key, v);
    }
    // hb_coop_term (Claude Generated, Nov 2026): forced on = CPU only (auto is on only for revgfnff, which is CPU-only anyway)
    {
        std::string mode;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("hb_coop_term")
            && gfnff_config["gfnff"]["hb_coop_term"].is_string())
            mode = gfnff_config["gfnff"]["hb_coop_term"].get<std::string>();
        else if (gfnff_config.contains("hb_coop_term") && gfnff_config["hb_coop_term"].is_string())
            mode = gfnff_config["hb_coop_term"].get<std::string>();
        if (mode == "on" && !rev_host)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("hb_coop_term = on");
    }
    // hb_qassist (Claude Generated, Nov 2026): on = CPU only (charge-assisted H-bond term, not in the GPU kernels)
    {
        std::string mode;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("hb_qassist")
            && gfnff_config["gfnff"]["hb_qassist"].is_string())
            mode = gfnff_config["gfnff"]["hb_qassist"].get<std::string>();
        else if (gfnff_config.contains("hb_qassist") && gfnff_config["hb_qassist"].is_string())
            mode = gfnff_config["hb_qassist"].get<std::string>();
        if (mode == "on" && !rev_host)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("hb_qassist = on");
    }
    // ion_q2_k (Claude Generated, Nov 12, 2026): != 0 = CPU only (ion-pair contact term, not in the GPU kernels), neutral value 0
    {
        double v = 0.0;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("ion_q2_k")
            && gfnff_config["gfnff"]["ion_q2_k"].is_number())
            v = gfnff_config["gfnff"]["ion_q2_k"].get<double>();
        else if (gfnff_config.contains("ion_q2_k") && gfnff_config["ion_q2_k"].is_number())
            v = gfnff_config["ion_q2_k"].get<double>();
        if (v != 0.0 && !rev_host)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("ion_q2_k = {}", v);
    }
    // rev_enabled (Claude Generated, Nov 12, 2026): the whole rev_* family (continuous bond orders, rev well tables,
    // over-coordination, cooperativity auto) is CPU only. The revgfnff preset is routed to the CPU before this point;
    // `-method gfnff -gfnff.rev_enabled true -gpu cuda` used to compute plain GFN-FF on the GPU without a warning
    // (W20: -6.8278 Eh GPU against -9.8903 Eh CPU, -gpu_strict did not stop it).
    {
        bool rev = false;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("rev_enabled")
            && gfnff_config["gfnff"]["rev_enabled"].is_boolean())
            rev = gfnff_config["gfnff"]["rev_enabled"].get<bool>();
        else if (gfnff_config.contains("rev_enabled") && gfnff_config["rev_enabled"].is_boolean())
            rev = gfnff_config["rev_enabled"].get<bool>();
        if (rev && !rev_host)   // Nov 2026: with rev_gpu_hybrid the plugin runs the rev hybrid (docs/REV_GFNFF_GPU.md)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("rev_enabled = true");
    }
    // charge_source file|method (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md): the device solves its own EEQ and
    // keeps the charges on the device (CN, EEQ, Coulomb kernels); feeding given charges there would need a new plugin entry
    // point, so external charges run on the CPU method (counted fallback, -gpu_strict true stops).
    {
        std::string src;
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains("charge_source")
            && gfnff_config["gfnff"]["charge_source"].is_string())
            src = gfnff_config["gfnff"]["charge_source"].get<std::string>();
        else if (gfnff_config.contains("charge_source") && gfnff_config["charge_source"].is_string())
            src = gfnff_config["charge_source"].get<std::string>();
        if (!src.empty() && src != "eeq")
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("charge_source = ") + src;
    }
    // feature/hybrid-qmmm-gfnff (Dec 2026; merged into revgfnff Dec 20, 2026): scoped H-bond factors, xbond = false,
    // hb_basicity_scale and pair_repulsion exist only in the CPU workspace / CPU HB set-up. Also with rev_gpu_hybrid
    // (rev_host) they force the counted CPU fallback: the hybrid's device HB/XB and repulsion kernels do not apply them.
    for (const char* key : { "hb_scale_inside", "hb_scale_cross", "hb_scale_outside" })
        if (scaleFactor(key) != 1.0)
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + fmt::format("{} = {}", key, scaleFactor(key));
    auto gfnffValue = [&gfnff_config](const char* key) -> const json* {
        if (gfnff_config.contains("gfnff") && gfnff_config["gfnff"].is_object() && gfnff_config["gfnff"].contains(key))
            return &gfnff_config["gfnff"][key];
        if (gfnff_config.contains(key))
            return &gfnff_config[key];
        return nullptr;
    };
    if (const json* v = gfnffValue("xbond"); v && v->is_boolean() && !v->get<bool>())
        cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("xbond = false");
    for (const char* key : { "hb_basicity_scale", "pair_repulsion" })
        if (const json* v = gfnffValue(key); v && v->is_string() && !v->get<std::string>().empty())
            cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string(key);
    // frag_charge_counterion (Claude Generated, Dec 22, 2026, RWP-Q Q55): the placements with pre-assigned atomic ions
    // exist in the CPU ensemble only (GFNFF::fragEnsembleBlend); the GPU wrapper plans a net charge of one sign and skips
    // neutral systems. Decided here on the host, so a plugin built before the switch cannot run it unnoticed.
    if (const json* v = gfnffValue("frag_charge_counterion"); v && v->is_boolean() && v->get<bool>())
        cpu_only_scale += (cpu_only_scale.empty() ? "" : ", ") + std::string("frag_charge_counterion = true");
    if (gpu != "none" && !cpu_only_scale.empty()) {
        CurcumaLogger::warn("GFN-FF: " + cpu_only_scale + " is implemented on the CPU only; using CPU");
        curcuma::reportGpuFallback("GFN-FF: a CPU-only setting or term-scale factor (" + cpu_only_scale + ") is not applied by the GPU path, calculation on the CPU", gpu);   // "term-scale": category key read by pbc_xtb_gpu_combinations (devel A11)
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
        { {"gfnff", "gfnff-fast", "revgfnff", "gfnff-rev"}, "Force Fields (native)", "GFN-FF, native (gfnff-fast: frozen charges/CN; -gpu cuda|rocm; revgfnff: reactive stage 1, -gpu cuda as host/device hybrid)",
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
    // Claude Generated (Dec 2026, triclinic stage 1-4): skewed cells follow the same rule as boxes since stage 4 of
    // docs/GFNFF_TRICLINIC_PLAN_2026-12.md: CUDA and ROCm run them with -gfnff.gpu_periodic true (trait
    // has_triclinic_cells); without gpu_periodic the counted CPU fallback below.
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
        else if (m == "revgfnff" || m == "gfnff-rev")  // Nov 2026: CUDA host/device hybrid (docs/REV_GFNFF_GPU.md)
            info["gpu_support"] = gpu_plugin::available("cuda");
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
