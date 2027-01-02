/*
 * <Native ab-initio QM Engine Implementation (HF / KS-DFT)>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * WP1: real 1-electron GTO integrals (overlap S, kinetic T, nuclear attraction V)
 * over a contracted cartesian Gaussian basis (def2-SVP, H-Ne). InitialiseMolecule
 * resolves and parses the basis file, builds the flat contracted basis (Bohr
 * centers, pre-normalized), and assembles S/T/V/Hc = T+V (with a cartesian 6d ->
 * spherical 5d transform when cartesian_d is false, matching ORCA def2-SVP).
 * Calculation() still returns the nuclear repulsion energy only -- the SCF loop
 * and XC functional arrive in WP3-WP7. MakeOverlap/MakeH return the cached 1e
 * matrices for the (future) SCF driver.
 *
 * Ported from xcDFT (TCCM winter school 2019: DFT), src/<file>.f90
 * Second reference: ORCA 6.1 (def2-SVP).
 *
 * Claude Generated: WP1 1-electron GTO integrals
 *
 * This program is free software under GPL-3.0
 */

#include "qm_engine.h"
#include "src/core/blas_threads.h"
#include "src/core/curcuma_logger.h"
#include "qm_citations.h"
#include "qm_basis_embedded.h"  // built-in basis sets (Nov 2026)
#include "qm_elements.h"
#include "qm_mp2.h"  // qmint::frozenCoreOrbitals
#include "qm_ri.h"  // qmint::gradientTwoElectronScaled (WP8 Kohn-Sham gradient)
#include "src/core/energy_calculators/gpu_plugin.h"
#include "src/core/gpu_fallback.h"
#include "src/core/units.h"

#include <fmt/format.h>
#include <mutex>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace CurcumaUnit;

namespace {
// Lowercase display name for a functional (used for logging / method name).
std::string functionalName(QMFunctional f)
{
    switch (f) {
        case QMFunctional::HF:    return "hf";
        case QMFunctional::LDA:   return "lda";
        case QMFunctional::PBE:   return "pbe";
        case QMFunctional::B3LYP: return "b3lyp";
        case QMFunctional::TPSS:  return "tpss";
        case QMFunctional::SCAN:  return "scan";
        case QMFunctional::GQC:   return "gqc-rxn-3c";
        case QMFunctional::DoubleHybrid: return "dh";  // WP12: KS part of a double hybrid, label from m_xc
    }
    return "qm";
}

// "HF" / "LDA" ... for SCF messages (Claude Generated, WP5)
std::string scfLabel(QMFunctional f)
{
    std::string s = functionalName(f);
    std::transform(s.begin(), s.end(), s.begin(), ::toupper);
    return s;
}

// Element number -> standard symbol (qm_elements.h, Z = 1..103; H-Ne only before Nov 2026). Whether the basis has
// the element is checked by the lookup in InitialiseMolecule.
const char* elementSymbol(int Z) { return qmelem::symbol(Z); }

bool fileExists(const std::string& path)
{
    std::ifstream f(path);
    return f.good();
}

// Resolve a basis-set name (e.g. "def2-SVP") to a .dat file path or to a built-in set.
// Order: explicit path (contains '/') as-is; $CURCUMA_QM_BASIS/<name>.dat ($CURCUMA_DFT_BASIS, old name);
// $CURCUMA_DATA/<name>.dat; source-relative
// <CURCUMA_SOURCE_DIR>/src/core/energy_calculators/qm_methods/<name>.dat; cwd-relative <name>.dat;
// LAST the built-in copy of that name (qm_basis_embedded.h), returned as the pseudo path "[embedded]/<name>.dat".
// A file always wins over the built-in copy; CURCUMA_QM_BASIS_EMBEDDED_ONLY=1 skips the file search (test hook).
// Throws with the searched locations if nothing is found.
// Claude Generated (Nov 2026): built-in fallback and the error message (before: the source path was returned and
// the parser failed with "Could not open basis set file").
std::string resolveBasisFile(const std::string& name)
{
    std::string stem = name;
    if (stem.size() >= 4 && stem.compare(stem.size() - 4, 4, ".dat") == 0)
        stem = stem.substr(0, stem.size() - 4);

    std::vector<std::string> candidates;
    if (!qmbasis::embeddedOnly()) {
        // Explicit path or already a .dat file -> use as-is if it exists.
        if (name.find('/') != std::string::npos) {
            if (fileExists(name)) return name;
        }
        // CURCUMA_QM_BASIS (CURCUMA_DFT_BASIS is the pre-Sep-2026 name, still read)
        for (const char* var : { "CURCUMA_QM_BASIS", "CURCUMA_DFT_BASIS" }) {
            if (const char* env = std::getenv(var))
                if (env[0] != '\0') candidates.push_back(std::string(env) + "/" + stem + ".dat");
        }
        if (const char* env = std::getenv("CURCUMA_DATA")) {
            if (env[0] != '\0') candidates.push_back(std::string(env) + "/" + stem + ".dat");
        }
#ifdef CURCUMA_SOURCE_DIR
        candidates.push_back(std::string(CURCUMA_SOURCE_DIR) +
                             "/src/core/energy_calculators/qm_methods/" + stem + ".dat");
#endif
        candidates.push_back(stem + ".dat");  // cwd-relative fallback

        for (const auto& p : candidates)
            if (fileExists(p)) return p;
    }

    if (const auto* e = qmbasis::findEmbedded(stem, "data"))
        return qmbasis::embeddedPath(*e, ".dat");

    std::string looked;
    for (const auto& p : candidates) looked += (looked.empty() ? "" : ", ") + p;
    throw std::runtime_error(fmt::format(
        "basis set '{}' not found: looked for {} (search path: explicit path, $CURCUMA_QM_BASIS, $CURCUMA_DATA, "
        "the source directory, the current directory){}; built in are {}",
        name, looked.empty() ? stem + ".dat" : looked,
        qmbasis::embeddedOnly() ? " -- file search disabled by CURCUMA_QM_BASIS_EMBEDDED_ONLY" : "",
        qmbasis::embeddedNames("data")));
}
}  // namespace

// =================================================================================
// Constructor
// =================================================================================

QMEngine::QMEngine(QMFunctional functional, const json& config)
    : m_functional(functional)
{
    if (config.contains("basis") && config["basis"].is_string())
        m_basis_name = config["basis"].get<std::string>();
    if (config.contains("ecp") && config["ecp"].is_string()) m_ecp_name = config["ecp"].get<std::string>();
    if (config.contains("cartesian_d") && config["cartesian_d"].is_boolean())
        m_cartesian_d = config["cartesian_d"].get<bool>();
    // is_number(), not is_number_integer(): the CLI and the registry defaults can
    // deliver integers as floating point (1.0), and the old test then silently kept
    // QMDriver's default of 4 threads whatever -qm.threads said (Sep 2026).
    if (config.contains("threads") && config["threads"].is_number())
        m_threads = std::max(1, static_cast<int>(std::lround(config["threads"].get<double>())));
    if (config.contains("gpu") && config["gpu"].is_string()) {
        m_gpu = config["gpu"].get<std::string>();
        std::transform(m_gpu.begin(), m_gpu.end(), m_gpu.begin(), ::tolower);
        // -gpu auto was removed on master (Oct 26, 2026, operator decision): the backend is always named.
        if (m_gpu == "auto") {
            CurcumaLogger::warn("QM: -gpu auto was removed; name the backend (-gpu cuda|rocm|vulkan) or omit -gpu "
                                "for the CPU. Using CPU.");
            curcuma::reportGpuFallback("QM: -gpu auto was removed, calculation on the CPU", m_gpu);
            m_gpu = "none";
        }
    }
    if (config.contains("gpu_eri") && config["gpu_eri"].is_boolean())
        m_gpu_eri = config["gpu_eri"].get<bool>();
    if (config.contains("gpu_j_engine")) {
        if (config["gpu_j_engine"].is_boolean())
            m_gpu_j_engine = config["gpu_j_engine"].get<bool>() ? "on" : "off";
        else if (config["gpu_j_engine"].is_string())
            m_gpu_j_engine = config["gpu_j_engine"].get<std::string>();
    }
    if (config.contains("gpu_direct")) {
        // Accept a CLI boolean too (-qm.gpu_direct true/false).
        if (config["gpu_direct"].is_boolean())
            m_gpu_direct = config["gpu_direct"].get<bool>() ? "on" : "off";
        else if (config["gpu_direct"].is_string())
            m_gpu_direct = config["gpu_direct"].get<std::string>();
    }
    if (config.contains("gpu_scf")) {
        // Accept a CLI boolean too (-qm.gpu_scf true/false). Claude Generated (Oct 2026, Q-G4).
        if (config["gpu_scf"].is_boolean())
            m_gpu_scf = config["gpu_scf"].get<bool>() ? "on" : "off";
        else if (config["gpu_scf"].is_string())
            m_gpu_scf = config["gpu_scf"].get<std::string>();
    }
    if (config.contains("gpu_grad")) {
        // Accept a CLI boolean too (-qm.gpu_grad true/false). Claude Generated (Oct 2026, Q-G7).
        if (config["gpu_grad"].is_boolean())
            m_gpu_grad = config["gpu_grad"].get<bool>() ? "on" : "off";
        else if (config["gpu_grad"].is_string())
            m_gpu_grad = config["gpu_grad"].get<std::string>();
    }
    if (config.contains("gpu_grad1e")) {
        // Accept a CLI boolean too (-qm.gpu_grad1e true/false). Claude Generated (Oct 2026, Q-G8).
        if (config["gpu_grad1e"].is_boolean())
            m_gpu_grad1e = config["gpu_grad1e"].get<bool>() ? "on" : "off";
        else if (config["gpu_grad1e"].is_string())
            m_gpu_grad1e = config["gpu_grad1e"].get<std::string>();
    }
    if (config.contains("gpu_ecp")) {
        // Accept a CLI boolean too (-qm.gpu_ecp true/false). Claude Generated (Nov 2026).
        if (config["gpu_ecp"].is_boolean())
            m_gpu_ecp = config["gpu_ecp"].get<bool>() ? "on" : "off";
        else if (config["gpu_ecp"].is_string())
            m_gpu_ecp = config["gpu_ecp"].get<std::string>();
    }
    if (config.contains("gpu_xc")) {
        // Accept a CLI boolean too (-qm.gpu_xc true/false). Claude Generated (Oct 2026, GPU KS-DFT).
        if (config["gpu_xc"].is_boolean())
            m_gpu_xc = config["gpu_xc"].get<bool>() ? "on" : "off";
        else if (config["gpu_xc"].is_string())
            m_gpu_xc = config["gpu_xc"].get<std::string>();
    }
    if (config.contains("gpu_xc_max_memory_mb") && config["gpu_xc_max_memory_mb"].is_number())
        m_gpu_xc_max_memory_mb = config["gpu_xc_max_memory_mb"].get<double>();
    if (config.contains("gpu_xc_block_points") && config["gpu_xc_block_points"].is_number())
        m_gpu_xc_block_points = std::max(0, static_cast<int>(std::lround(config["gpu_xc_block_points"].get<double>())));
    if (config.contains("gpu_xc_fp32") && config["gpu_xc_fp32"].is_string())
        m_gpu_xc_fp32 = config["gpu_xc_fp32"].get<std::string>();
    if (config.contains("gpu_xc_fp32") && config["gpu_xc_fp32"].is_boolean())
        m_gpu_xc_fp32 = config["gpu_xc_fp32"].get<bool>() ? "on" : "off";
    if (config.contains("gpu_xc_emulation")) {  // Claude Generated (Dec 31, 2026)
        std::string e = config["gpu_xc_emulation"].is_boolean() ? (config["gpu_xc_emulation"].get<bool>() ? "on" : "off")
                                                                 : config["gpu_xc_emulation"].get<std::string>();
        std::transform(e.begin(), e.end(), e.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        if (e == "true") e = "on";
        if (e == "false") e = "off";
        if (e != "on" && e != "off" && e != "auto")
            throw std::invalid_argument(fmt::format("gpu_xc_emulation '{}' is unknown; use off, on or auto", e));
        m_gpu_xc_emulation = e;
    }
    if (config.contains("gpu_xc_emulation_bits") && config["gpu_xc_emulation_bits"].is_number()) {
        m_gpu_xc_emulation_bits = config["gpu_xc_emulation_bits"].get<int>();
        if (m_gpu_xc_emulation_bits < 24 || m_gpu_xc_emulation_bits > 60)
            throw std::invalid_argument("gpu_xc_emulation_bits must be between 24 and 60");
    }
    if (config.contains("gpu_xc_int8")) {  // Claude Generated (Dec 31, 2026)
        std::string e = config["gpu_xc_int8"].is_boolean() ? (config["gpu_xc_int8"].get<bool>() ? "on" : "off")
                                                            : config["gpu_xc_int8"].get<std::string>();
        std::transform(e.begin(), e.end(), e.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        if (e == "true") e = "on";
        if (e == "false") e = "off";
        if (e != "on" && e != "off" && e != "auto")
            throw std::invalid_argument(fmt::format("gpu_xc_int8 '{}' is unknown; use off, on or auto", e));
        m_gpu_xc_int8 = e;
    }
    if (config.contains("gpu_xc_overlap")) {  // Claude Generated (Dec 31, 2026)
        std::string e = config["gpu_xc_overlap"].is_boolean() ? (config["gpu_xc_overlap"].get<bool>() ? "on" : "off")
                                                               : config["gpu_xc_overlap"].get<std::string>();
        std::transform(e.begin(), e.end(), e.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        if (e == "true") e = "on";
        if (e == "false") e = "off";
        if (e != "on" && e != "off" && e != "auto")
            throw std::invalid_argument(fmt::format("gpu_xc_overlap '{}' is unknown; use off, on or auto", e));
        m_gpu_xc_overlap = e;
    }
    if (config.contains("gpu_xc_incremental") && config["gpu_xc_incremental"].is_number())  // Claude Generated (Jan 2027)
        m_gpu_xc_incremental = config["gpu_xc_incremental"].get<double>();
    if (config.contains("gpu_xc_ao_cache") && config["gpu_xc_ao_cache"].is_number())
        m_gpu_xc_ao_cache = std::min(0.9, config["gpu_xc_ao_cache"].get<double>());
    if (config.contains("gpu_scf_min_nbf") && config["gpu_scf_min_nbf"].is_number())
        m_gpu_scf_min_nbf = static_cast<int>(std::lround(config["gpu_scf_min_nbf"].get<double>()));
    if (config.contains("gpu_max_memory_mb") && config["gpu_max_memory_mb"].is_number())
        m_gpu_max_memory_mb = config["gpu_max_memory_mb"].get<double>();
    if (config.contains("gpu_device") && config["gpu_device"].is_number())
        m_gpu_device = std::max(0, static_cast<int>(std::lround(config["gpu_device"].get<double>())));
    if (config.contains("eri_screening") && config["eri_screening"].is_number())
        m_eri_screening = config["eri_screening"].get<double>();
    if (config.contains("scf_max_iterations") && config["scf_max_iterations"].is_number())
        m_scf_max_iter = static_cast<int>(std::lround(config["scf_max_iterations"].get<double>()));
    if (config.contains("scf_threshold") && config["scf_threshold"].is_number())
        m_scf_threshold = config["scf_threshold"].get<double>();
    if (config.contains("scf_convergence") && config["scf_convergence"].is_string())
        m_scf_convergence = config["scf_convergence"].get<std::string>();
    if (config.contains("scf_energy_threshold") && config["scf_energy_threshold"].is_number())
        m_scf_energy_threshold = config["scf_energy_threshold"].get<double>();
    if (config.contains("scf_gradient_threshold") && config["scf_gradient_threshold"].is_number())
        m_scf_gradient_threshold = config["scf_gradient_threshold"].get<double>();
    if (config.contains("scf_gradient_threshold_tight") && config["scf_gradient_threshold_tight"].is_number())
        m_scf_gradient_threshold_tight = config["scf_gradient_threshold_tight"].get<double>();
    if (m_scf_convergence != "auto" && m_scf_convergence != "density") {
        CurcumaLogger::warn(fmt::format("QM: unknown -qm.scf_convergence '{}' (use auto|density); using auto", m_scf_convergence));
        m_scf_convergence = "auto";
    }
    if (config.contains("wf_save") && config["wf_save"].is_string()) m_wf_save = config["wf_save"].get<std::string>();
    if (config.contains("wf_restart") && config["wf_restart"].is_string()) m_wf_restart = config["wf_restart"].get<std::string>();
    if (config.contains("wf_save_interval") && config["wf_save_interval"].is_number())
        m_wf_interval = std::max(0, static_cast<int>(std::lround(config["wf_save_interval"].get<double>())));
    if (config.contains("wf_orbitals") && config["wf_orbitals"].is_boolean()) m_wf_orbitals = config["wf_orbitals"].get<bool>();
    if (config.contains("scf_warm_start") && config["scf_warm_start"].is_boolean())
        m_scf_warm_start = config["scf_warm_start"].get<bool>();
    // Oct 27 2026: scf_diis_start / scf_diis_subspace (QMMethod::engineConfig maps the old spellings -qm.diis_start /
    // -qm.diis_subspace onto them). A bare top-level "diis_start" is NOT read: it is the geometry optimiser's.
    if (config.contains("scf_diis_start") && config["scf_diis_start"].is_number())
        m_diis_start = std::max(0, static_cast<int>(std::lround(config["scf_diis_start"].get<double>())));
    if (config.contains("scf_diis_subspace") && config["scf_diis_subspace"].is_number())
        m_diis_subspace = std::max(2, static_cast<int>(std::lround(config["scf_diis_subspace"].get<double>())));
    if (config.contains("scf_mode") && config["scf_mode"].is_string()) {
        m_scf_mode = config["scf_mode"].get<std::string>();
        std::transform(m_scf_mode.begin(), m_scf_mode.end(), m_scf_mode.begin(), ::tolower);
        if (m_scf_mode == "auto")
            m_scf_mode = "diis";  // the shared scf module's "method default" marker
        // Nov 2026: level-shift (names of the xtb parser) = DIIS plus -qm.scf_level_shift (0.2 Eh if that is 0)
        const bool level_shift_mode = m_scf_mode == "level-shift" || m_scf_mode == "levelshift"
            || m_scf_mode == "level_shift" || m_scf_mode == "ls";
        if (level_shift_mode) m_scf_mode = "diis";
        // Oct 27 2026: an SCF mode of another solver (broyden: gfn1/gfn2) is an error, as for NDDO,
        // instead of a warning at run time and silent DIIS.
        if (m_scf_mode != "diis" && m_scf_mode != "adiis" && m_scf_mode != "plain")
            throw std::invalid_argument(fmt::format(
                "scf_mode '{}' is not available for native HF ({}); use diis, adiis, plain or level-shift",
                config["scf_mode"].get<std::string>(), functionalName(m_functional)));
        if (level_shift_mode) m_scf_level_shift = 0.2;  // overwritten below by an explicit scf_level_shift > 0
    }
    // Claude Generated (Nov 2026): level shift of the host SCF loops (qm_scf.cpp, qm_uscf.cpp; ScfLevelShift)
    if (config.contains("scf_level_shift") && config["scf_level_shift"].is_number()) {
        const double b = config["scf_level_shift"].get<double>();
        if (!(b >= 0.0) || !std::isfinite(b))
            throw std::invalid_argument(fmt::format("scf_level_shift {} must be >= 0 (Eh)", b));
        if (b > 0.0) m_scf_level_shift = b;  // 0 (the registry default) keeps off, or 0.2 of scf_mode level-shift
    }
    if (config.contains("scf_level_shift_off") && config["scf_level_shift_off"].is_number())
        m_scf_level_shift_off = std::max(0.0, config["scf_level_shift_off"].get<double>());
    // Claude Generated (Nov 2026): stability analysis (qm_stability.cpp)
    if (config.contains("scf_refine") && config["scf_refine"].is_string()) {
        const std::string mode = config["scf_refine"].get<std::string>();
        if (mode != "on" && mode != "off") throw std::invalid_argument(fmt::format("scf_refine '{}' is unknown; use off or on", mode));
        m_scf_refine = mode == "on";
    }
    if (config.contains("scf_stability") && config["scf_stability"].is_string()) {
        m_scf_stability = config["scf_stability"].get<std::string>();
        std::transform(m_scf_stability.begin(), m_scf_stability.end(), m_scf_stability.begin(), ::tolower);
        if (m_scf_stability != "off" && m_scf_stability != "check" && m_scf_stability != "follow")
            throw std::invalid_argument(fmt::format("scf_stability '{}' is unknown; use off, check or follow", m_scf_stability));
    }
    if (config.contains("scf_stability_max_follow") && config["scf_stability_max_follow"].is_number())
        m_scf_stability_max_follow = std::max(0, static_cast<int>(std::lround(config["scf_stability_max_follow"].get<double>())));
    if (config.contains("scf_damping") && config["scf_damping"].is_number()) {
        const double d = config["scf_damping"].get<double>();
        if (!(d > 0.0 && d <= 1.0))
            throw std::invalid_argument(fmt::format("scf_damping {} is outside (0, 1] for native HF", d));
        m_scf_damping = d;
    }
    if (config.contains("scf_verified_stop") && config["scf_verified_stop"].is_boolean())
        m_scf_verified_stop = config["scf_verified_stop"].get<bool>();
    if (config.contains("scf_extrapolation") && config["scf_extrapolation"].is_string()) {
        m_scf_extrapolation = config["scf_extrapolation"].get<std::string>();
        std::transform(m_scf_extrapolation.begin(), m_scf_extrapolation.end(), m_scf_extrapolation.begin(), ::tolower);
        if (m_scf_extrapolation != "none" && m_scf_extrapolation != "aspc" && m_scf_extrapolation != "gauss")
            throw std::invalid_argument(fmt::format(
                "scf_extrapolation '{}' is not available for native HF; use none, aspc or gauss", m_scf_extrapolation));
    }
    if (config.contains("scf_extrapolation_order") && config["scf_extrapolation_order"].is_number())
        m_scf_extrap_order = std::max(0, static_cast<int>(std::lround(config["scf_extrapolation_order"].get<double>())));
    if (config.contains("scf_allow_unconverged")) {
        const json& v = config["scf_allow_unconverged"];
        if (v.is_boolean())
            m_scf_allow_unconverged = v.get<bool>();
        else if (v.is_number())
            m_scf_allow_unconverged = v.get<double>() != 0.0;
        else if (v.is_string())
            m_scf_allow_unconverged = (v.get<std::string>() == "true" || v.get<std::string>() == "1");
    }
    // WP4 grid settings (validated when a grid is built; HF does not use them). Claude Generated (Oct 2026).
    if (config.contains("grid") && config["grid"].is_string()) m_grid_options.level = config["grid"].get<std::string>();
    if (config.contains("grid_radial") && config["grid_radial"].is_string())
        m_grid_options.radial = config["grid_radial"].get<std::string>();
    if (config.contains("grid_partition") && config["grid_partition"].is_string())
        m_grid_options.partition = config["grid_partition"].get<std::string>();
    if (config.contains("grid_radii_adjust") && config["grid_radii_adjust"].is_string())
        m_grid_options.radii_adjust = config["grid_radii_adjust"].get<std::string>();
    if (config.contains("scf_guess") && config["scf_guess"].is_string())
        m_scf_guess = config["scf_guess"].get<std::string>();
    // Claude Generated (Nov 8 2026): idempotent start density, auto | true | false (bool JSON accepted)
    if (config.contains("scf_guess_idempotent")) {
        const auto& v = config["scf_guess_idempotent"];
        if (v.is_boolean())
            m_scf_guess_idempotent = v.get<bool>() ? "true" : "false";
        else if (v.is_string()) {
            std::string s = v.get<std::string>();
            for (char& c : s) c = (char)std::tolower((unsigned char)c);
            if (s == "on" || s == "1") s = "true";
            if (s == "off" || s == "0") s = "false";
            if (s != "auto" && s != "true" && s != "false")
                throw std::invalid_argument(fmt::format("scf_guess_idempotent '{}' is unknown; use auto, true or false", s));
            m_scf_guess_idempotent = s;
        }
    }
    // WP5 (Claude Generated, Oct 2026): the XC functional follows the method name; -qm.vwn_variant picks the VWN fit
    // of lda and (WP7) of b3lyp. Default vwn5 for both (ORCA's B3LYP); Gaussian/libxc/PySCF B3LYP is vwn_rpa.
    if (m_functional == QMFunctional::LDA || m_functional == QMFunctional::B3LYP) {
        qmxc::VWNVariant v = qmxc::VWNVariant::VWN5;
        if (config.contains("vwn_variant") && config["vwn_variant"].is_string()
            && !qmxc::parseVWNVariant(config["vwn_variant"].get<std::string>(), v))
            throw std::invalid_argument(fmt::format("vwn_variant '{}' is unknown; use vwn5 or vwn_rpa",
                                                    config["vwn_variant"].get<std::string>()));
        m_xc = m_functional == QMFunctional::LDA ? qmxc::ldaFunctional(v) : qmxc::b3lypFunctional(v);
    }
    // WP6 (Claude Generated, Oct 2026): PBE = GGA_X_PBE + GGA_C_PBE, no parameters of its own
    if (m_functional == QMFunctional::PBE) m_xc = qmxc::pbeFunctional();
    // WP11 stage 1 (Claude Generated, Oct 2026): meta-GGAs from the table in qm_xc.cpp, no parameters of their own
    if (m_functional == QMFunctional::TPSS || m_functional == QMFunctional::SCAN)
        qmxc::metaGGAFunctional(functionalName(m_functional), m_xc);
    if (m_functional == QMFunctional::GQC) m_xc = qmxc::gqcRxn3cFunctional();
    if (m_functional == QMFunctional::GQC) {
        // Claude Generated (Dec 2026): the range-separated exchange exists for exact CPU integrals only (docs/GQC_RXN_3C.md);
        // every other route would silently drop the erf part of K, so it is an error.
        auto str = [&](const char* k) { return config.contains(k) && config[k].is_string() ? config[k].get<std::string>() : std::string(); };
        auto flag = [&](const char* k) { return config.contains(k) && config[k].is_boolean() && config[k].get<bool>(); };
        const std::string ri = str("ri"), ex = str("exchange_method");
        if ((!ri.empty() && ri != "off" && ri != "j" && ri != "jk") || (!ex.empty() && ex != "exact") || flag("gpu_jk") || flag("gpu_scf"))
            throw std::invalid_argument("gqc-rxn-3c: range-separated exchange is implemented on the host only (J/K, SCF loop, "
                                        "gradient); -gpu runs the XC part on the device (-qm.exchange_method cosx, -qm.gpu_jk, "
                                        "-qm.gpu_scf are errors); see docs/GQC_RXN_3C.md");
    }
    if (m_xc.needsTau() && m_functional != QMFunctional::GQC && CurcumaLogger::get_verbosity() >= 1) {
        // Grid hint from the WP11 measurements (def2-SVP, H2O..benzene, grid table in WP11_meta_gga.md): TPSS needs
        // about 99x974 for 1e-6 Eh (benzene: 2.4e-6 at sg3), SCAN converges slowly and non-monotonically in the
        // radial count (benzene: 4e-5 Eh at 250, 3e-6 at 300, 7e-7 at 400 radial points). No default is changed.
        int nrad = 0, nang = 0;
        const std::string& lv = m_grid_options.level;
        if (lv == "sg0") nrad = 23, nang = 170;
        else if (lv == "sg1") nrad = 50, nang = 194;
        else if (lv == "sg2") nrad = 75, nang = 302;
        else if (lv == "sg3") nrad = 99, nang = 590;
        else if (std::sscanf(lv.c_str(), "%dx%d", &nrad, &nang) != 2) nrad = nang = 0;
        const bool scan = m_xc.name == "scan";
        if (nrad > 0 && (scan ? (nrad < 400 || nang < 590) : nang < 974))
            CurcumaLogger::warn(fmt::format(
                "QM: meta-GGA '{}' on grid {}: {}; compare energies only on the same grid "
                "(docs/DFT_ROADMAP/WP11_meta_gga.md, grid table)", m_xc.name, lv,
                scan ? "SCAN energies change by up to 3e-3 Eh between sg1, sg2 and sg3 and converge slowly in the "
                       "radial count; about 1e-6 Eh needs -qm.grid 400x590 (300x590 for H2O/CH4)"
                     : "TPSS energies change by up to 2.4e-5 Eh from sg1 and 2.4e-6 Eh from sg3 (benzene); about "
                       "1e-6 Eh needs -qm.grid 99x974"));
    }
    if (config.contains("grid_response")) {  // WP8 (Oct 2026)
        const json& v = config["grid_response"];
        if (v.is_boolean())
            m_grid_response = v.get<bool>();
        else if (v.is_number())
            m_grid_response = v.get<double>() != 0.0;
        else if (v.is_string())
            m_grid_response = (v.get<std::string>() == "true" || v.get<std::string>() == "1");
    }
    if (config.contains("xc_density_threshold") && config["xc_density_threshold"].is_number())
        m_xc_rho_threshold = std::max(0.0, config["xc_density_threshold"].get<double>());
    if (config.contains("scf_pre_grid") && config["scf_pre_grid"].is_string()) m_scf_pre_grid = config["scf_pre_grid"].get<std::string>();
    if (config.contains("xc_orbital_products") && config["xc_orbital_products"].is_string())
        m_xc_orbital_products = config["xc_orbital_products"].get<std::string>();
    m_xc.orbital_products = m_xc_orbital_products == "on" || m_xc_orbital_products == "true"
        || (m_xc_orbital_products == "auto" && m_functional == QMFunctional::GQC);
    if (config.contains("xc_ao_cache_mb") && config["xc_ao_cache_mb"].is_number()) m_xc_ao_cache_mb = config["xc_ao_cache_mb"].get<double>();
    m_xc.ao_cache_mb = m_xc_ao_cache_mb;
    if (m_xc_ao_cache_mb < 0.0) {  // auto: 12 % of MemAvailable, at most 32 GB
        double avail = 0.0;
        if (std::FILE* fm = std::fopen("/proc/meminfo", "r")) {
            char key[64];
            long kb = 0;
            char unit[16];
            while (std::fscanf(fm, "%63s %ld %15s", key, &kb, unit) >= 2)
                if (std::string(key) == "MemAvailable:") {
                    avail = kb / 1024.0;
                    break;
                }
            std::fclose(fm);
        }
        m_xc.ao_cache_mb = std::min(32000.0, 0.12 * avail);
    }
    if (config.contains("xc_block_points") && config["xc_block_points"].is_number())
        m_xc_block_points = std::max(0, static_cast<int>(config["xc_block_points"].get<double>()));
    if (config.contains("scf_pre_threshold") && config["scf_pre_threshold"].is_number())
        m_scf_pre_threshold = config["scf_pre_threshold"].get<double>();
    if (config.contains("xc_ao_threshold") && config["xc_ao_threshold"].is_number())  // AO screening (Oct 2026)
        m_xc_ao_threshold = std::max(0.0, config["xc_ao_threshold"].get<double>());
    // gqc-rxn-3c: the default 1e-12 becomes 1e-10 (ED10: energy changes 2e-11 Eh, gradient 6e-12 Eh/A, V_xc 9 % faster)
    if (m_functional == QMFunctional::GQC && m_xc_ao_threshold == 1.0e-12) m_xc_ao_threshold = 1.0e-10;
    if (config.contains("scf_early_screening") && config["scf_early_screening"].is_number())
        m_scf_early_screening = config["scf_early_screening"].get<double>();
    if (config.contains("scf_early_switch") && config["scf_early_switch"].is_number())
        m_scf_early_switch = config["scf_early_switch"].get<double>();
    if (config.contains("gpu_eri_precision") && config["gpu_eri_precision"].is_string())
        m_gpu_eri_precision = config["gpu_eri_precision"].get<std::string>();
    if (config.contains("gpu_fp32_switch") && config["gpu_fp32_switch"].is_number())
        m_gpu_fp32_switch = config["gpu_fp32_switch"].get<double>();
    if (config.contains("eri_prim_density") && config["eri_prim_density"].is_boolean())
        m_eri_prim_density = config["eri_prim_density"].get<bool>();
    if (config.contains("scf_direct")) {
        // Accept a CLI boolean too (-qm.scf_direct true/false).
        if (config["scf_direct"].is_boolean())
            m_scf_direct = config["scf_direct"].get<bool>() ? "on" : "off";
        else if (config["scf_direct"].is_string())
            m_scf_direct = config["scf_direct"].get<std::string>();
    }
    if (config.contains("eri_max_memory_mb") && config["eri_max_memory_mb"].is_number())
        m_eri_max_memory_mb = config["eri_max_memory_mb"].get<double>();
    readRIConfig(config);  // WP10 -qm.ri* (qm_ri.cpp)
    readCosxConfig(config);  // Nov 2026 -qm.exchange_method / -qm.cosx_* (qm_cosx.cpp)
    readPeriodicConfig(config);  // Nov 2026 -qm.pbc_* (qm_periodic.cpp)
    // stage 5b (Claude Generated, Nov 2026): open-shell reference
    if (config.contains("reference") && config["reference"].is_string()) {
        m_reference = config["reference"].get<std::string>();
        std::transform(m_reference.begin(), m_reference.end(), m_reference.begin(), ::tolower);
        if (m_reference != "auto" && m_reference != "rhf" && m_reference != "uhf")
            throw std::invalid_argument(fmt::format("reference '{}' is not available for native QM; use auto, rhf or uhf",
                                                    config["reference"].get<std::string>()));
    }
    if (config.contains("uhf_guess_mix") && config["uhf_guess_mix"].is_boolean())
        m_uhf_guess_mix = config["uhf_guess_mix"].get<bool>();

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("Initializing native QM engine (functional={}, basis={})",
                                        functionalName(m_functional), m_basis_name));
        CurcumaLogger::param("functional", functionalName(m_functional));
        CurcumaLogger::param("basis", m_basis_name);
        CurcumaLogger::param("cartesian_d", m_cartesian_d ? "true" : "false");
    }
}

QMEngine::~QMEngine() = default;

// WP12 stage 1 (Claude Generated, Oct 2026): the double-hybrid wrapper hands its KS functional in before the first
// molecule (grid, V_xc cache and SCF are built from m_xc later). Same grid hint as the meta-GGA ctor branch is not
// repeated here: B95 is the only tau kernel of the table and its grid dependence was measured separately (WP12 doc).
bool QMEngine::setXCFunctional(const qmxc::XCFunctional& f)
{
    if (m_functional != QMFunctional::DoubleHybrid || !f.hasXC() || m_integrals_ready) return false;
    m_xc = f;
    return true;
}

// =================================================================================
// QMDriver Interface
// =================================================================================

bool QMEngine::InitialiseMolecule()
{
    const curcuma::ScopedBlasThreads blas_threads(m_threads);   // BLAS and Eigen on -threads, not on every core
    // Geometry/atoms/charge are already loaded by QMInterface::InitialiseMolecule(Mol).
    if (m_atoms.empty()) {
        CurcumaLogger::error("QM: no atoms in molecule for initialization");
        return false;
    }
    if (m_integrals_ready) return true;  // already built (WP1: static geometry)

    // Resolve + parse the basis file (cached).
    try {
        m_basis_file = resolveBasisFile(m_basis_name);
        qmcite::orbitalBasis(m_basis_name);   // literature of the basis set actually loaded (file or built-in)
        qmcite::hf();
        // Intermediate state (Claude Generated, Dec 2026): say once per process that these methods are unfinished
        static std::once_flag wip_notice;
        std::call_once(wip_notice, [] {
            CurcumaLogger::warn("native ab-initio QM (HF, DFT, correlated methods) is work in progress: AI-generated, "
                                "machine-tested only; check results against an external program (docs/QM_STATUS.md)");
        });
        const bool embedded = qmbasis::isEmbeddedPath(m_basis_file);
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(embedded ? fmt::format("QM: orbital basis {}: embedded copy (built into the binary)", m_basis_name)
                                         : fmt::format("QM: orbital basis {}: file {}", m_basis_name, m_basis_file));
        // Claude Generated (Nov 2026): the built-in text is read up to the highest Z of the molecule (never below
        // Ne); a later molecule with a heavier element re-reads it.
        const int need_z = qmbasis::parseMaxZ(m_atoms);
        if (m_basis_map_cache.empty() || (embedded && need_z > m_basis_cache_max_z)) {
            std::string text;
            m_basis_cache_max_z = need_z;
            if (embedded && !qmbasis::embeddedText(m_basis_file, text, need_z))
                throw std::runtime_error("no built-in text for " + m_basis_file);
            m_basis_map_cache = embedded ? BasisSetParser::parseBasisSetString(text)
                                         : BasisSetParser::parseBasisSetFile(m_basis_file);
        }
        // Claude Generated (Nov 2026): a basis FILE without an element of the molecule (e.g. the H-Ne def2-SVP.dat
        // of the source directory) takes that element from the built-in copy of the same name; the file wins for
        // every element it has, so H-Ne results do not change.
        if (!embedded) {
            std::vector<int> missing;
            for (int Z : m_atoms)
                if (const char* sy = elementSymbol(Z); sy && !m_basis_map_cache.count(sy)) missing.push_back(Z);
            const auto* e = missing.empty() ? nullptr : qmbasis::findEmbedded(m_basis_name, "data");
            if (e) {
                const auto builtin = BasisSetParser::parseBasisSetString(qmbasis::embeddedSetText(*e, need_z));
                for (int Z : missing) {
                    auto f = builtin.find(elementSymbol(Z));
                    if (f == builtin.end()) continue;
                    m_basis_map_cache[f->first] = f->second;
                    if (CurcumaLogger::get_verbosity() >= 2)
                        CurcumaLogger::info(fmt::format("QM: element {} not in {}: taken from the built-in {}",
                                                        f->first, m_basis_file, m_basis_name));
                }
            }
        }
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("QM: basis setup failed: ") + e.what());
        return false;
    }

    // Nuclear charges of the operator: Z, minus the ECP core (setupECP, Nov 2026).
    m_core_charges = m_atoms;
    m_ecp_ncore.assign(m_atoms.size(), 0);
    if (!setupECP()) return false;

    // Build the flat contracted cartesian basis (Bohr centers, pre-normalized).
    m_gto_basis.clear();
    for (int i = 0; i < m_atomcount; ++i) {
        const int Z = m_atoms[i];
        const char* sym = elementSymbol(Z);
        if (sym == nullptr || Z > qmbasis::kEngineMaxZ) {
            CurcumaLogger::error(fmt::format(
                "QM: element Z={} is outside the native QM range (H-Rn, Z <= {})", Z, qmbasis::kEngineMaxZ));
            return false;
        }
        auto it = m_basis_map_cache.find(sym);
        if (it == m_basis_map_cache.end()) {
            CurcumaLogger::error(fmt::format(
                "QM: no basis data for element {} in {}", sym, m_basis_file));
            return false;
        }
        const double bx = Length::angstrom_to_bohr(m_geometry(i, 0));
        const double by = Length::angstrom_to_bohr(m_geometry(i, 1));
        const double bz = Length::angstrom_to_bohr(m_geometry(i, 2));
        // Claude Generated (Nov 2026): a shell above g (or another parser error) fails here with a clear message
        // instead of an uncaught throw; s, p, d, f, g are handled (f/g since Nov 2026).
        try {
            auto orbs = BasisSetParser::createGTOFromBasis(it->second, bx, by, bz, i);
            m_gto_basis.insert(m_gto_basis.end(), orbs.begin(), orbs.end());
        } catch (const std::exception& e) {
            CurcumaLogger::error(fmt::format("QM: basis {} for element {}: {}", m_basis_name, sym, e.what()));
            return false;
        }
    }

    // Number of electrons (nuclear charge sum minus total molecular charge).
    int nelec = 0;
    for (int Zc : m_core_charges) nelec += Zc;  // Z - n_core (ECP, Nov 2026)
    nelec -= static_cast<int>(std::round(m_charge));
    m_num_electrons = nelec;

    try {
        buildOneElectronIntegrals();
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("QM: one-electron integrals failed: ") + e.what());
        return false;
    }
    // QM_PERIODIC P2 (Nov 2026): with a cell, S/T/V, E_nn and the fitted 3-index tensor are the Gamma-point
    // periodic ones (qm_periodic.cpp); a failed setup is an error, never the molecular matrices.
    if (m_pbc && !setupPeriodic()) return false;
    m_integrals_ready = true;

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format(
            "QM: basis {} -> {} basis functions ({}), {} electrons",
            m_basis_file, m_nbf, m_cartesian_d ? "cartesian 6d" : "spherical 5d",
            m_num_electrons));
    }
    return true;
}

// Claude Generated (Nov 2026): ECP setup. -qm.ecp auto takes the ECP the built-in orbital set names (def2-ECP for
// the def2 sets, MINIX-ECP for MINIX, stage 5a) and def2-ECP for any other def2-* basis, none otherwise; the element
// blocks are the built-in Turbomole text. Sets m_ecp_ncore, m_core_charges (Z - n_core) and the centre list
// (positions filled per geometry).
bool QMEngine::setupECP()
{
    m_ecp_centres.clear();
    std::string name = m_ecp_name;
    std::string low = name;
    std::transform(low.begin(), low.end(), low.begin(), ::tolower);
    const auto* orbital = qmbasis::findEmbedded(m_basis_name, "data");
    if (low == "auto") {
        std::string b = m_basis_name;
        std::transform(b.begin(), b.end(), b.begin(), ::tolower);
        if (orbital && orbital->ecp[0] != '\0')
            name = orbital->ecp;
        else
            name = b.rfind("def2-", 0) == 0 ? "def2-ECP" : "none";
        low = name;
        std::transform(low.begin(), low.end(), low.begin(), ::tolower);
    }
    if (low == "none") {
        const char* made_for = (orbital && orbital->ecp[0] != '\0') ? orbital->ecp
                               : (m_basis_name.rfind("def2-", 0) == 0 ? "def2-ECP" : nullptr);
        if (made_for != nullptr)
            for (int Z : m_atoms)
                if (qmbasis::embeddedElementBlock(made_for, Z) != nullptr) {
                    CurcumaLogger::warn(fmt::format("QM: -qm.ecp none with {} for element Z={}: the {} basis of this "
                                                    "element is a valence basis made for {}", m_basis_name, Z,
                                                    m_basis_name, made_for));
                    break;
                }
        return true;
    }
    if (low == "def2-ecp")
        name = "def2-ECP";
    else if (low == "minix-ecp")
        name = "MINIX-ECP";
    else {
        CurcumaLogger::error(fmt::format("QM: unknown -qm.ecp '{}' (use auto|def2-ECP|MINIX-ECP|none)", m_ecp_name));
        return false;
    }
    if (m_ecp_set != name) m_ecp_elements.clear();  // the cache holds one set
    m_ecp_set = name;
    for (int i = 0; i < m_atomcount; ++i) {
        const int Z = m_atoms[i];
        const char* block = qmbasis::embeddedElementBlock(name, Z);
        if (block == nullptr) continue;  // all-electron element (H-Kr)
        auto it = m_ecp_elements.find(Z);
        if (it == m_ecp_elements.end()) {
            qmecp::ElementECP e;
            std::string why;
            if (!qmecp::parseTurbomoleECP(block, e, why)) {
                CurcumaLogger::error(fmt::format("QM: {} of Z={}: {}", name, Z, why));
                return false;
            }
            it = m_ecp_elements.emplace(Z, e).first;
        }
        if (it->second.ncore >= Z) {
            CurcumaLogger::error(fmt::format("QM: {} of Z={} replaces {} electrons", name, Z, it->second.ncore));
            return false;
        }
        m_ecp_ncore[i] = it->second.ncore;
        m_core_charges[i] = Z - it->second.ncore;
        qmecp::EcpCentre c;
        c.atom = i;
        c.ecp = &it->second;
        m_ecp_centres.push_back(c);
    }
    if (!m_ecp_centres.empty()) {
        qmcite::ecp(name);
        if (CurcumaLogger::get_verbosity() >= 2) {
            int nc = 0;
            for (int v : m_ecp_ncore) nc += v;
            CurcumaLogger::info(fmt::format("QM: {} on {} atom(s), {} core electrons replaced", name, m_ecp_centres.size(), nc));
        }
    }
    return true;
}

Matrix QMEngine::ecpGradient(const Matrix& Pc) const
{
    if (m_ecp_centres.empty()) return Matrix::Zero(m_atomcount, 3);
    const auto t0 = std::chrono::steady_clock::now();
    Matrix g;
    const bool dev = gpuGradientECP(Pc, g);
    if (!dev) {
        qmecp::EcpOptions eo;
        eo.threads = std::max(1, m_threads);
        g = qmecp::gradientECP(m_gto_basis, m_ecp_centres, Pc, m_atomcount, eo, m_ecp_levels);
    }
    if (const char* tr = std::getenv("CURCUMA_QM_SCF_TRACE"); tr && tr[0] == '1')
        fmt::print(stderr, "QM ECP gradient trace: {} ecp_ms={:.1f}{}\n", dev ? "device" : "cpu",
                   std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(),
                   dev ? " (" + m_gpu_ecp_info + ")" : std::string());
    return g;
}

// Claude Generated (Nov 2026): ECP matrix / gradient on the device (cuda/qm_gpu_ecp.cu through the seam
// qm_gpu_ecp_backend.h). The order loop and its acceptance test stay in qm_ecp.cpp (buildECPDevice), so the accepted
// radial orders are the CPU ones (centres whose change lies in the safety band run the CPU loop). Every failure is
// counted as qm_ecp and switches this engine to the CPU ECP. CURCUMA_QM_GPU_ECP_CHECK=1 also runs the CPU path and
// prints one comparison line (test_cases/qm_ecp/check_qm_gpu_ecp.py parses it).
bool QMEngine::gpuBuildECP(Matrix& Vecp)
{
    m_gpu_ecp_info.clear();
    const std::string backend = gpuGradBackend(m_gpu_ecp, "gpu_ecp", "qm_ecp", m_gpu_ecp_failed);
    if (backend.empty()) return false;
    const auto t0 = std::chrono::steady_clock::now();
    qmecp::EcpOptions eo;
    eo.threads = std::max(1, m_threads);
    const qmecp::EcpDeviceFunctions F = qmecp::deviceFunctions(m_gto_basis, m_atomcount, false);
    std::string why;
    auto dev = gpu_plugin::createQmECP(backend, F.view(), m_gpu_device, why);
    qmecp::EcpLevels lv;
    qmecp::EcpDeviceStats st;
    Matrix V;
    if (!dev || !qmecp::buildECPDevice(m_gto_basis, m_ecp_centres, eo, *dev, V, lv, st, why)) {
        m_gpu_ecp_failed = true;
        curcuma::reportGpuFallback("qm_ecp", "device ECP matrix " + std::string(dev ? "failed: " : "not possible: ") + why);
        return false;
    }
    const double dev_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    m_gpu_ecp_info = fmt::format("device {} ({}; host tables {:.1f} ms; {} of {} centres ordered on the CPU)", dev->name(),
                                 dev->stats(), st.host_tables_ms, st.cpu_order_centres, st.centres);
    if (const char* chk = std::getenv("CURCUMA_QM_GPU_ECP_CHECK"); chk && chk[0] == '1') {
        const auto c0 = std::chrono::steady_clock::now();
        Matrix Vc;
        qmecp::EcpLevels lc;
        std::string w;
        qmecp::buildECP(m_gto_basis, m_ecp_centres, eo, Vc, lc, w);
        const double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
        fmt::print(stderr,
            "QM GPU ECP check: centres={} max|dev-cpu|={:.3e} max|cpu|={:.3e} orders_equal={} cpu_ordered={} dev_ms={:.1f} cpu_ms={:.1f}\n",
            m_ecp_centres.size(), (V - Vc).cwiseAbs().maxCoeff(), Vc.cwiseAbs().maxCoeff(),
            lv.level == lc.level ? 1 : 0, st.cpu_order_centres, dev_ms, cpu_ms);
    }
    Vecp = std::move(V);
    m_ecp_levels = lv;
    return true;
}

bool QMEngine::gpuGradientECP(const Matrix& Pc, Matrix& g) const
{
    m_gpu_ecp_info.clear();
    const std::string backend = gpuGradBackend(m_gpu_ecp, "gpu_ecp", "qm_ecp", m_gpu_ecp_failed);
    if (backend.empty()) return false;
    const auto t0 = std::chrono::steady_clock::now();
    qmecp::EcpOptions eo;
    eo.threads = std::max(1, m_threads);
    const qmecp::EcpDeviceFunctions F = qmecp::deviceFunctions(m_gto_basis, m_atomcount, true);
    std::string why;
    auto dev = gpu_plugin::createQmECP(backend, F.view(), m_gpu_device, why);
    qmecp::EcpDeviceStats st;
    if (!dev || !qmecp::gradientECPDevice(m_gto_basis, m_ecp_centres, Pc, m_atomcount, eo, m_ecp_levels, *dev, g, st, why)) {
        m_gpu_ecp_failed = true;
        curcuma::reportGpuFallback("qm_ecp", "device ECP gradient " + std::string(dev ? "failed: " : "not possible: ") + why);
        return false;
    }
    const double dev_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    m_gpu_ecp_info = fmt::format("device {} ({}; host tables {:.1f} ms)", dev->name(), dev->stats(), st.host_tables_ms);
    if (const char* chk = std::getenv("CURCUMA_QM_GPU_ECP_CHECK"); chk && chk[0] == '1') {
        const auto c0 = std::chrono::steady_clock::now();
        const Matrix gc = qmecp::gradientECP(m_gto_basis, m_ecp_centres, Pc, m_atomcount, eo, m_ecp_levels);
        const double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
        fmt::print(stderr, "QM GPU ECP gradient check: max|dev-cpu|={:.3e} max|cpu|={:.3e} dev_ms={:.1f} cpu_ms={:.1f}\n",
                   (g - gc).cwiseAbs().maxCoeff(), gc.cwiseAbs().maxCoeff(), dev_ms, cpu_ms);
    }
    return true;
}

// Claude Generated (Nov 2026): chemical (noble-gas) frozen core minus the orbitals an ECP removed already, the
// convention of PySCF (data.elements.chemcore); e.g. I with the 28-electron def2-ECP: [Kr] 18 - 14 = 4 orbitals.
int QMEngine::frozenCoreCount() const
{
    int nf = 0;
    for (size_t i = 0; i < m_atoms.size(); ++i) {
        const int nc = i < m_ecp_ncore.size() ? m_ecp_ncore[i] / 2 : 0;
        nf += std::max(0, qmint::frozenCoreOrbitals(m_atoms[i]) - nc);
    }
    return nf;
}

// Claude Generated (Sep 2026): the base UpdateMolecule() only returned true, so a
// second geometry (opt step, scan point, trajectory frame) reused the first
// geometry's integrals and SCF -- m_integrals_ready was never cleared.
bool QMEngine::UpdateMolecule()
{
    const curcuma::ScopedBlasThreads blas_threads(m_threads);   // BLAS and Eigen on -threads, not on every core
    m_integrals_ready = false;
    m_eri_ready = false;
    m_eri_active_ready = false;
    m_direct = qmint::DirectJK();
    m_direct_erf = qmint::DirectJK();
    m_gpu_jk.reset();
    m_gpu_djk.reset();
    m_gpu_jk_checked = false;
    m_scf_ready = false;
    m_scf_converged = false;
    invalidateXC();   // WP5: grid and V_xc belong to the old geometry
    ++m_geom_serial;  // a new geometry of the same molecule (density history of -qm.scf_extrapolation)
    return InitialiseMolecule();
}

// Claude Generated (Sep 2026): a reused engine object must not keep the previous
// molecule's integrals (InitialiseMolecule() returns early once they exist) nor
// warm-start from its orbitals.
void QMEngine::resetForNewMolecule()
{
    m_integrals_ready = false;
    m_eri_ready = false;
    m_eri_active_ready = false;
    m_direct = qmint::DirectJK();
    m_direct_erf = qmint::DirectJK();
    m_gpu_jk.reset();
    m_gpu_djk.reset();
    m_gpu_jk_checked = false;
    m_scf_ready = false;
    m_scf_converged = false;
    invalidateXC();
    m_gpu_scf_state.reset();
    m_pbc_sys.reset();  // QM_PERIODIC P2: the cell itself is set again by the wrapper (setPeriodicCell / clearPeriodicCell)
    m_pbc_failed = false;
    m_pbc_error.clear();
    m_warm_C = Matrix();
    m_warm_Ca = Matrix();  // stage 5b
    m_warm_Cb = Matrix();
    m_density_a = Matrix();
    m_density_b = Matrix();
    m_warm_atoms.clear();
    m_dens_hist.clear();
    m_dens_hist_serial = -1;
    m_broken_symmetry_serial = -1;
}

double QMEngine::Calculation(bool gradient)
{
    const curcuma::ScopedBlasThreads blas_threads(m_threads);   // BLAS and Eigen on -threads, not on every core
    // Build the 1e integrals if not done yet (the SCF uses them).
    if (!m_integrals_ready) InitialiseMolecule();

    const double e_nn = calculateCoreRepulsionEnergy();

    // Every QMFunctional has a real SCF since WP7 (HF WP3, LDA WP5, PBE WP6, B3LYP WP7). A functional without a
    // density-functional part that is not HF would be a programming error: never return E_nn as an energy.
    if (m_functional != QMFunctional::HF && !isKohnSham()) {
        m_total_energy = std::numeric_limits<double>::quiet_NaN();
        m_scf_converged = false;
        CurcumaLogger::error(fmt::format("native QM ({}): no exchange-correlation functional set up",
                                         functionalName(m_functional)));
        return m_total_energy;
    }

    // Stage 5b (Nov 2026): electrons, -spin and -qm.reference decide RHF/RKS or UHF/UKS; a contradiction (parity,
    // ROHF, a closed-shell-only method, a functional without spin-polarised kernels) is an error, never a result.
    m_gradient_failed = false;
    m_gradient_error.clear();
    if (!resolveSpinState()) {
        m_total_energy = std::numeric_limits<double>::quiet_NaN();
        m_scf_converged = false;
        m_scf_ready = false;
        if (gradient) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = m_spin_error;
        }
        return m_total_energy;
    }
    // COSX (Nov 2026, qm_cosx.cpp): a refused configuration is an error, never an exact-exchange result
    if (!cosxValidate()) {
        CurcumaLogger::error("QM: " + m_cosx_error);
        m_total_energy = std::numeric_limits<double>::quiet_NaN();
        m_scf_converged = false;
        m_scf_ready = false;
        if (gradient) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = m_cosx_error;
        }
        return m_total_energy;
    }
    // -qm.scf_stability follow (Nov 2026): a geometry whose RHF -> UHF instability was followed stays unrestricted
    if (!m_open_shell && m_broken_symmetry_serial == m_geom_serial && m_reference == "auto") m_open_shell = true;
    // QM_PERIODIC P2 (Nov 2026): the periodic path is closed-shell HF energy only; everything else is an error
    const bool wf_periodic = m_pbc && wfActive();   // wf_save / wf_restart are not implemented for the periodic path
    if (wf_periodic) {
        m_pbc_error = "wf_save / wf_restart are not implemented for periodic cells";
        CurcumaLogger::error(m_pbc_error);
    }
    if (m_pbc && (wf_periodic || !periodicRefusal(gradient))) {
        m_total_energy = std::numeric_limits<double>::quiet_NaN();
        m_scf_converged = false;
        m_scf_ready = false;
        if (gradient) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = m_pbc_error;
        }
        return m_total_energy;
    }

    // --- HF: real closed-shell SCF (WP3) ---
    // Claude Generated (Oct 25 2026): an analytic gradient (or a correlated method, setTightOrbitals) needs the
    // tight orbital-gradient threshold; an energy-only SCF of this geometry is then continued from its density.
    const bool want_tight = gradient || m_scf_tight_orbitals;
    const bool continue_tight = m_scf_ready && m_scf_converged && want_tight && !m_scf_tight_done
        && m_scf_convergence == "auto";
    if (!m_scf_ready || continue_tight) {
        m_scf_tight_now = want_tight;
        m_scf_continue = continue_tight;
        m_scf_tight_done = false;
        // -qm.scf_pre_grid (Claude Generated, Dec 30, 2026): a first SCF on a coarse grid to a loose density threshold, the
        // final SCF then continues from that density on the real grid (the same mechanism as tightening a converged SCF)
        const std::string pre_grid = m_scf_pre_grid != "auto" ? m_scf_pre_grid : (m_functional == QMFunctional::GQC && m_nbf >= 200 ? "sg1" : "off");
        if (!continue_tight && !m_open_shell && isKohnSham() && pre_grid != "off" && !m_pbc && m_wf_restart.empty()
            && pre_grid != m_grid_options.level) {
            const std::string level = m_grid_options.level, convergence = m_scf_convergence;
            const double threshold = m_scf_threshold;
            m_grid_options.level = pre_grid;
            m_scf_convergence = "density";
            m_scf_threshold = m_scf_pre_threshold;
            m_scf_tight_now = false;
            invalidateXC();
            const bool pre_ok = runSCF();
            m_grid_options.level = level;
            m_scf_convergence = convergence;
            m_scf_threshold = threshold;
            m_scf_tight_now = want_tight;
            invalidateXC();
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info(fmt::format("QM: coarse-grid pre-SCF on {}: {} after {} iterations; continuing on {}", pre_grid,
                                                pre_ok ? "converged" : "not converged", m_scf_iterations, level));
            m_scf_continue = pre_ok;
        }
        bool ok = m_open_shell ? runUSCF() : runSCF();  // stage 5b: UHF/UKS in qm_uscf.cpp
        m_scf_continue = false;
        m_stability_report = json::object();
        if (ok && m_scf_stability != "off") ok = runStabilityAnalysis();  // Nov 2026, qm_stability.cpp
        m_scf_ready = true;
        if (!ok && m_wf_stopped)
            CurcumaLogger::error(fmt::format("QM SCF stopped on request after {} iterations; continue with -wf_restart {}",
                                             m_scf_iterations, m_wf_save));
        else if (!ok && m_wf_load_failed) {
            // the reason was printed by wfLoadRestart
        } else if (!ok && !riSetupFailed() && !cosxFailed()) {  // WP10: a failed RI setup has reported its own error
            // Oct 27 2026: master's rule (SCF_MODES.md "Failure handling"): the wrappers turn this into an error
            // unless -scf_allow_unconverged true, which keeps the energy of the last density with a warning.
            if (m_scf_allow_unconverged)
                CurcumaLogger::warn(fmt::format(
                    "QM {} SCF did not converge in {} iterations; energy of the last density accepted "
                    "(-scf_allow_unconverged true)", scfLabel(m_functional), m_scf_max_iter));
            else if (!xcSetupFailed())
                CurcumaLogger::error(fmt::format(
                    "QM {} SCF did not converge in {} iterations", scfLabel(m_functional), m_scf_max_iter));
        }
        if (riActive()) riReport();
        if (cosxActive()) cosxReport();
    }
    m_total_energy = m_e_elec + e_nn;
    // Wavefunction I/O: the converged state again, now with the energy (the write at convergence has no E_nn yet)
    if (!m_wf_save.empty() && m_scf_converged && !m_pbc) {
        if (m_open_shell) wfWrite(m_scf_iterations, true, nullptr, &m_density_a, &m_density_b, true);
        else wfWrite(m_scf_iterations, true, &m_density, nullptr, nullptr, true);
    }

    // WP8: analytic gradient from the converged density (energy-only callers skip it).
    // With -qm.ri j|jk the two-electron part is the derivative of the RI energy (qm_ri.cpp section 6);
    // if it cannot be formed, m_gradient_failed is set and QMMethod reports an error (no number returned).
    m_gradient_failed = false;
    m_gradient_error.clear();
    if (gradient) {
        // WP11 stage 2 (Oct 2026): meta-GGAs take the same path (v_tau terms in qmxc::buildXCGradient)
        if (isKohnSham() && xcSetupFailed()) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "QM: DFT grid could not be built -- no analytic gradient";
        } else if (m_scf_converged) {
            if (m_pbc)
                periodicGradient();  // QM_PERIODIC G1 (Nov 2026, qm_periodic.cpp)
            else if (m_open_shell)
                computeGradientUHF();  // stage 5b
            else
                computeGradient();
        }
        else {
            // Oct 27 2026: a failed gradient, not a zero one (a zero gradient let -opt report convergence)
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "QM: SCF not converged -- no analytic gradient";
        }
    }

    // QM_PERIODIC V1 (Nov 2026): virial of the converged periodic state (pressure, barostat, -qm.pbc_virial)
    m_pbc_virial_valid = false;
    if (m_pbc && m_scf_converged && (m_pbc_want_virial || m_pbc_virial_print) && !periodicVirial())
        CurcumaLogger::error("QM periodic: virial failed: " + m_pbc_error);
    if (CurcumaLogger::get_verbosity() >= 1) {
        // RI label (WP7): a pure density functional only fits J (jk = J with the JKFIT aux); a hybrid with ri j fits
        // J and keeps the exact exchange; ri jk fits both, as HF.
        const bool pure_dft = isKohnSham() && m_xc.exact_exchange == 0.0;
        const char* ri_label = !riActive() ? ""
            : m_ri_mode == "j"             ? (isKohnSham() && !pure_dft ? " RI-J (exact K)" : " RI-J")
            : pure_dft                     ? " RI-J (JK aux)"
                                           : " RI-JK";
        // COSX (Nov 2026): the exchange of hf/hybrids comes from the seminumerical grid
        const std::string cosx_label = cosxActive() ? std::string(" COSX(") + m_cosx_opt.grid + (m_cosx_opt.fit_overlap ? ", fit)" : ", no fit)") : std::string();
        // QM_PERIODIC P2 (Nov 2026): Gamma-point periodic RHF with density-fitted J/K (qm_periodic.cpp)
        const std::string pbc_label = m_pbc ? fmt::format(" periodic Gamma RI-JK {:.4f} x {:.4f} x {:.4f} A (exxdiv ewald)",
                                                          m_pbc_edges[0] / Length::ANGSTROM_TO_BOHR, m_pbc_edges[1] / Length::ANGSTROM_TO_BOHR,
                                                          m_pbc_edges[2] / Length::ANGSTROM_TO_BOHR)
                                            : std::string();
        // stage 5b: open shell names the reference and the spin occupation
        const std::string spin_label = m_open_shell
            ? fmt::format(" (unrestricted, n_alpha {}, n_beta {}{})", m_nalpha, m_nbeta,
                          m_scf_converged ? fmt::format(", <S^2> {:.6f}", m_s2) : std::string())
            : std::string();
        if (isKohnSham())
            CurcumaLogger::result(fmt::format("native QM -- {}{} {}/{}{} grid {} SCF {} ({} iterations){}",
                m_open_shell ? "U" : "", scfLabel(m_functional), m_xc.label(), m_basis_name, std::string(ri_label) + cosx_label + pbc_label, m_grid_options.level,
                m_scf_converged ? "converged" : "NOT converged", m_scf_iterations, spin_label));
        else
            CurcumaLogger::result(fmt::format("native QM -- {}HF/{}{} SCF {} ({} iterations){}",
                m_open_shell ? "U" : "", m_basis_name, std::string(ri_label) + cosx_label + pbc_label, m_scf_converged ? "converged" : "NOT converged",
                m_scf_iterations, spin_label));
        if (m_scf_converged && CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::param("E_elec", fmt::format("{:.10f} Eh", m_e_elec));
            CurcumaLogger::param("E_nn  ", fmt::format("{:.10f} Eh", e_nn));
            if (m_pbc)  // S1 (Nov 2026): cost of the periodic J/K builds of this SCF
                CurcumaLogger::info(fmt::format("QM periodic: {} J/K builds, {:.0f} ms, exchange {}", m_pbc_builds, m_pbc_build_ms,
                                                m_pbc_k_screen > 0.0 ? fmt::format("factorised (P = L L^T), screening {:g}", m_pbc_k_screen)
                                                                     : std::string("per aux function (B P B)")));
            if (isKohnSham()) {
                CurcumaLogger::param("E_xc  ", fmt::format("{:.10f} Eh (E_x {:.10f}, E_c {:.10f})", m_exc, m_exc_x, m_exc_c));
                CurcumaLogger::param("N_grid", fmt::format("{:.8f} (electrons on the grid, {} exact)", m_exc_nelec,
                                                           m_num_electrons));
            }
        }
        CurcumaLogger::energy_abs(m_total_energy, isKohnSham() ? "total " + scfLabel(m_functional) + " energy"
                                                               : std::string(m_open_shell ? "total UHF energy" : "total HF energy"));
    }
    return m_total_energy;
}

Matrix QMEngine::atomPositionsBohr() const
{
    Matrix pos(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = Length::angstrom_to_bohr(m_geometry(i, k));
    return pos;
}

// WP4 (Claude Generated, Oct 2026): molecular DFT grid of the current geometry (qm_grid.cpp).
bool QMEngine::buildGrid(qmgrid::MolecularGrid& grid, std::string& why) const
{
    const auto t0 = std::chrono::steady_clock::now();
    if (m_pbc) {  // QM_PERIODIC K1 (Nov 2026): atomic grids of the home atoms, local fuzzy cells over the images
        if (!periodicGrid(grid, why)) return false;
    } else if (!qmgrid::buildMolecularGrid(m_atoms, atomPositionsBohr(), m_grid_options, grid, why, m_threads)) return false;
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format("QM: DFT grid {} ({} radial x {} angular per atom, {} partition, radii {}): "
                                        "{} points in {:.1f} ms",
            m_grid_options.level, grid.n_radial, grid.n_angular, m_grid_options.partition,
            m_grid_options.radii_adjust, grid.size(),
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()));
    }
    return true;
}

std::string QMEngine::getMethodNameStr() const
{
    return functionalName(m_functional);
}

// =================================================================================
// QMDriver pure-virtual hooks
// =================================================================================

Matrix QMEngine::MakeOverlap(Basisset& basisset)
{
    (void)basisset;  // DFT uses its own m_gto_basis, not the STO Basisset typedef
    return m_S;
}

Matrix QMEngine::MakeH(const Matrix& S, const Basisset& basisset)
{
    (void)S;
    (void)basisset;
    return m_H;  // Hc = T + V (nuclear repulsion is separate)
}

// =================================================================================
// 1-electron integral assembly (WP1)
// =================================================================================

void QMEngine::buildOneElectronIntegrals()
{
    // Atom positions in Bohr (the integrals use atomic units).
    Matrix atomPosBohr = Matrix::Zero(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int k = 0; k < 3; ++k)
            atomPosBohr(i, k) = Length::angstrom_to_bohr(m_geometry(i, k));

    // OpenMP team for the row-parallel 1e builders (bit-identical for any count; Claude Generated, Oct 2026)
    curcuma::ScopedBlasThreads omp_guard(std::max(1, m_threads));
    const Matrix Scart = qmint::buildOverlap(m_gto_basis);
    const Matrix Tcart = qmint::buildKinetic(m_gto_basis);
    Matrix Vcart = qmint::buildNuclearAttraction(m_gto_basis, m_core_charges, atomPosBohr);
    // Claude Generated (Nov 2026): ECP (local + semi-local) is part of the one-electron potential V.
    if (!m_ecp_centres.empty()) {
        for (auto& c : m_ecp_centres) {
            c.x = atomPosBohr(c.atom, 0);
            c.y = atomPosBohr(c.atom, 1);
            c.z = atomPosBohr(c.atom, 2);
        }
        qmecp::EcpOptions eo;
        eo.threads = std::max(1, m_threads);
        Matrix Vecp;
        std::string why;
        const auto te0 = std::chrono::steady_clock::now();
        if (!gpuBuildECP(Vecp) && !qmecp::buildECP(m_gto_basis, m_ecp_centres, eo, Vecp, m_ecp_levels, why))
            throw std::runtime_error(why);
        Vcart += Vecp;
        if (CurcumaLogger::get_verbosity() >= 3) {
            std::string lv;
            for (int l : m_ecp_levels.level) lv += (lv.empty() ? "" : ",") + std::to_string((1 << l) - 1);
            CurcumaLogger::info(fmt::format("QM: ECP matrix for {} centres in {:.1f} ms (radial points {}; {})",
                                            m_ecp_centres.size(),
                                            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - te0).count(), lv,
                                            m_gpu_ecp_info.empty() ? std::string("CPU") : m_gpu_ecp_info));
        }
    }
    const Matrix Hcart = Tcart + Vcart;

    // New geometry -> invalidate the WP3 active-basis ERI and SCF caches.
    resetRI();  // WP10: fitted tensor belongs to the old geometry
    invalidateXC();  // WP5: DFT grid, AO evaluator (basis centres) and V_xc of the old geometry
    m_eri_active_ready = false;
    m_direct = qmint::DirectJK();
    m_direct_erf = qmint::DirectJK();
    m_gpu_jk.reset();
    m_gpu_djk.reset();
    m_gpu_jk_checked = false;
    m_scf_ready = false;
    m_Q = Matrix();  // rebuilt in the spherical branch; stays empty for cartesian_d

    if (m_cartesian_d) {
        m_S = Scart;
        m_T = Tcart;
        m_V = Vcart;
        m_H = Hcart;
        m_nbf = static_cast<int>(Scart.rows());
        return;
    }

    // Spherical 5d (ORCA def2-SVP default): M_sph = Q^T M_cart Q. s/p pass
    // through; each 6d shell collapses to 5d. If the basis has no d, Q is empty
    // and the cartesian matrices are kept unchanged. Q is cached in m_Q so the
    // WP3 SCF can build the active-basis ERI (applySphericalTransformERI) without
    // recomputing it.
    const Matrix Q = qmint::buildSphericalTransform(m_gto_basis, Scart);
    m_Q = Q;
    m_eri_active_ready = false;  // geometry change invalidates the active ERI
    m_direct = qmint::DirectJK();
    m_direct_erf = qmint::DirectJK();
    m_gpu_jk.reset();
    m_gpu_djk.reset();
    m_gpu_jk_checked = false;
    if (Q.size() == 0) {
        m_S = Scart;
        m_T = Tcart;
        m_V = Vcart;
        m_H = Hcart;
        m_nbf = static_cast<int>(Scart.rows());
        return;
    }
    m_S = qmint::applySphericalTransform(Scart, Q);
    m_T = qmint::applySphericalTransform(Tcart, Q);
    m_V = qmint::applySphericalTransform(Vcart, Q);
    m_H = qmint::applySphericalTransform(Hcart, Q);
    m_nbf = static_cast<int>(Q.cols());
}

// =================================================================================
// 2-electron integral assembly (WP2) -- lazy
// =================================================================================

const qmint::ERITensor& QMEngine::cartesianERI() const
{
    // Built on first request and cached. NOT called by Calculation() (the
    // scaffold -sp path returns E_nn only), so the ERI cost is paid only by the
    // WP2 dumper and (later) the WP3 SCF. Built in the cartesian basis
    // (m_gto_basis); the spherical 5d transform is the caller's job via
    // qmint::applySphericalTransformERI.
    if (!m_eri_ready) {
        if (!m_integrals_ready) {
            // InitialiseMolecule is non-const; the lazy build requires the 1e
            // basis to exist. Guard: if not ready, return the empty tensor
            // (caller must have called InitialiseMolecule first).
            return m_eri_cart;
        }
        const auto t0 = std::chrono::steady_clock::now();
        m_eri_cart = qmint::buildERI(m_gto_basis, m_threads, m_eri_screening);
        m_eri_ready = true;
        if (CurcumaLogger::get_verbosity() >= 2) {
            const int nc = (int)m_gto_basis.size();
            CurcumaLogger::info(fmt::format(
                "QM: built 4-centre ERI (cartesian, {} basis functions, {:.1f} MB) in {:.1f} ms ({} threads)",
                nc, (double)nc * nc * nc * nc * 8.0 / 1.0e6,
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(),
                m_threads));
        }
    }
    return m_eri_cart;
}

// =================================================================================
// WP8: analytic RHF nuclear gradient (Claude Generated, Sep 2026)
// =================================================================================

// dE/dR_A of E_nn = sum_{i<j} Z_i Z_j / R_ij:  -Z_A Z_B (R_A - R_B) / R_AB^3  [Eh/Bohr]
Matrix QMEngine::calculateCoreRepulsionGradient() const
{
    Matrix g = Matrix::Zero(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int j = i + 1; j < m_atomcount; ++j) {
            double d[3], r2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                d[k] = Length::angstrom_to_bohr(m_geometry(i, k) - m_geometry(j, k));
                r2 += d[k] * d[k];
            }
            if (r2 < 1.0e-24) continue;
            const double f = -(double)m_core_charges[i] * m_core_charges[j] / (r2 * std::sqrt(r2));
            for (int k = 0; k < 3; ++k) {
                g(i, k) += f * d[k];
                g(j, k) -= f * d[k];
            }
        }
    return g;
}

// Gradient = one-electron (T, V incl. Hellmann-Feynman, -W dS) + two-electron
// + nuclear repulsion; see the WP8 block in qm_integrals.cpp for the formulas.
// The integrals are differentiated in the CARTESIAN basis, so the active-basis
// density P and energy-weighted density W are taken back with the 6d->5d map Q:
// E = Tr(P_sph H_sph) = Tr(P_sph Q^T H_cart Q) = Tr((Q P_sph Q^T) H_cart). Q only
// mixes components of one shell on one atom, so it does not depend on geometry.
bool QMEngine::computeGradient(bool defer_cpu_two_electron, bool& two_electron_deferred)
{
    two_electron_deferred = false;
    if (cosxActive()) {
        // COSX (Nov 2026): no analytic gradient of the seminumerical exchange energy; never the exact-exchange one
        m_gradient = Matrix::Zero(m_atomcount, 3);
        m_gradient_failed = true;
        m_gradient_error = "analytic gradient not implemented for -qm.exchange_method cosx (energy only; use "
                           "-qm.exchange_method exact or -qm.ri jk for -opt/-md/gradients)";
        CurcumaLogger::error("QM: " + m_gradient_error);
        return false;
    }
    const int n_occ = m_num_electrons / 2;
    Matrix W = Matrix::Zero(m_nbf, m_nbf);
    for (int i = 0; i < n_occ; ++i)
        W += 2.0 * m_energies(i) * (m_mo.col(i) * m_mo.col(i).transpose());

    Matrix Pc = m_density, Wc = W;
    if (m_Q.size() != 0) {
        Pc = m_Q * m_density * m_Q.transpose();
        Wc = m_Q * W * m_Q.transpose();
    }

    Matrix posBohr = Matrix::Zero(m_atomcount, 3);
    for (int i = 0; i < m_atomcount; ++i)
        for (int k = 0; k < 3; ++k)
            posBohr(i, k) = Length::angstrom_to_bohr(m_geometry(i, k));

    // RI (Oct 2026): the two-electron part comes from riGradientTwoElectron, so the exact-path device
    // 2e gradient (Q-G7) is not asked for; the 1e part (Q-G8) is the same as without RI.
    const bool ri = riActive();
    // Q-G7/Q-G8: the device gradient parts read one set of tables (cartesian, Hermite tables raised by
    // one on both shells), built once per gradient on the host when at least one part runs there.
    const std::string be1 = gpuGradBackend(m_gpu_grad1e, "gpu_grad1e", "qm_grad1e", m_gpu_grad1e_failed);
    // Kohn-Sham (WP8): exchange weight kx = a_x of the 2e part; the device 2e kernel takes it (GPU KS-DFT, Oct 2026).
    const bool ks = isKohnSham();
    const double kx = ks ? m_xc.exact_exchange : 1.0;
    const std::string be2 = ri ? std::string() : gpuGradBackend(m_gpu_grad, "gpu_grad", "qm_grad", m_gpu_grad_failed);
    qmint::EriGpuTables tables;
    std::string tab_why;
    bool tables_ok = false;
    const auto t_tab0 = std::chrono::steady_clock::now();
    if (!be1.empty() || !be2.empty())
        tables_ok = qmint::buildEriGradGpuTables(m_gto_basis, m_eri_screening, tables, tab_why);
    const auto t_tab = std::chrono::steady_clock::now();

    // One-electron part (T, V incl. Hellmann-Feynman, -W dS): device (Q-G8) or CPU.
    Matrix g1;
    std::string dev1_info;
    const bool on_device1 = !be1.empty()
        && gpuGradientOneElectron(tables_ok ? &tables : nullptr, tab_why, be1, posBohr, Pc, Wc, g1, dev1_info);
    if (!on_device1) g1 = qmint::gradientOneElectron(m_gto_basis, m_core_charges, posBohr, Pc, Wc, m_threads);
    if (hasECP()) g1 += ecpGradient(Pc);  // ECP term, CPU on every path (Nov 2026)
    const auto t1 = std::chrono::steady_clock::now();
    // Two-electron part: RI (-qm.ri j|jk), device (Q-G7) or CPU.
    Matrix g2;
    std::string dev_info;
    bool on_device = false;
    if (ri) {
        if (!riGradientTwoElectron(Pc, g2, dev_info)) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = dev_info.empty() ? std::string("RI gradient failed") : dev_info;
            CurcumaLogger::error("QM: " + m_gradient_error);
            return false;
        }
        on_device = dev_info.find("device") != std::string::npos;
    } else {
        on_device = !be2.empty() && gpuGradientTwoElectron(tables_ok ? &tables : nullptr, tab_why, be2, Pc, kx, g2, dev_info);
        if (!on_device && defer_cpu_two_electron) {
            g2 = Matrix::Zero(m_atomcount, 3);  // formed by the caller in its own pass (double hybrids)
            two_electron_deferred = true;
        } else if (!on_device)
            g2 = ks ? qmint::gradientTwoElectronScaled(m_gto_basis, Pc, kx, m_atomcount, m_threads, m_eri_screening,
                                                       m_Q.size() != 0 ? &m_Q : nullptr)
                    : qmint::gradientTwoElectron(m_gto_basis, Pc, m_atomcount, m_threads, m_eri_screening,
                                                 m_Q.size() != 0 ? &m_Q : nullptr);
    }
    if (ks && m_xc.omega > 0.0 && m_xc.exact_exchange_lr != 0.0 && !two_electron_deferred) {
        // range-separated functional (GQC-Rxn-3c): the erf part of the exchange, CPU; refused where it has no path
        if (on_device) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "range-separated exchange (gqc-rxn-3c): the gradient exists for the CPU only (no -gpu)";
            CurcumaLogger::error("QM: " + m_gradient_error);
            return false;
        }
        // -qm.ri jk: the erf part was added by riGradientTwoElectron (erf-fitted); otherwise exact erf integrals
        if (!(ri && m_ri_mode == "jk"))
            g2 += qmint::gradientTwoElectronErfExchange(m_gto_basis, Pc, m_xc.exact_exchange_lr, m_xc.omega, m_atomcount,
                                                        m_threads, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr);
    }
    const auto t2 = std::chrono::steady_clock::now();
    const Matrix gn = calculateCoreRepulsionGradient();
    if (!ks) {
        m_gradient = g1 + g2 + gn;
        m_gradient_parts = { g1, g2, gn };
    } else {
        // WP8 DFT: W above holds the KS orbital energies, so -W dS is the Pulay term of the KS Fock matrix
        qmcite::ksGradient(m_grid_response);
        Matrix gxc, gresp;
        std::string why;
        if (!xcGradient(gxc, gresp, why)) {
            m_gradient = Matrix::Zero(m_atomcount, 3);
            m_gradient_failed = true;
            m_gradient_error = "XC gradient failed: " + why;
            CurcumaLogger::error("QM: " + m_gradient_error);
            return false;
        }
        m_gradient = g1 + g2 + gn + gxc + gresp;
        m_gradient_parts = { g1, g2, gn, gxc, gresp };
    }
    const auto t3 = std::chrono::steady_clock::now();

    auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    // Diagnostic (Q-G7/Q-G8): -opt silences the method; CURCUMA_QM_SCF_TRACE=1 (the Q-G4 switch) also
    // prints one ASCII line per gradient with the place and time of each part.
    if (const char* tr = std::getenv("CURCUMA_QM_SCF_TRACE"); tr && tr[0] == '1')
        fmt::print(stderr, "QM gradient trace: 1e={} 2e={} tables_ms={:.1f} 2e_ms={:.1f} 1e_ms={:.1f}\n",
                   on_device1 ? "device" : "cpu", on_device ? "device" : "cpu", ms(t_tab0, t_tab), ms(t1, t2), ms(t_tab, t1));
    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format(
            "QM: analytic gradient |g| = {:.6e} Eh/Bohr (device tables {:.1f} ms; 1e {:.1f} ms {}; 2e {:.1f} ms {}; {}{} threads)",
            m_gradient.norm(), ms(t_tab0, t_tab), ms(t_tab, t1), on_device1 ? "on the device: " + dev1_info : "CPU",
            ms(t1, t2), ri ? dev_info : (on_device ? "on the device: " + dev_info : (two_electron_deferred ? "CPU, deferred to the double-hybrid pass" : "CPU")),
            ks ? fmt::format("XC {:.1f} ms (grid response {}); ", ms(t2, t3), m_grid_response ? "on" : "off") : std::string(),
            m_threads));
        if (ks) {
            const Eigen::RowVector3d sum = m_gradient.colwise().sum();
            CurcumaLogger::info(fmt::format("QM: sum of the gradient over atoms ({:.3e}, {:.3e}, {:.3e}) Eh/Bohr "
                                            "(zero up to rounding with grid response, else the grid error)",
                                            sum(0), sum(1), sum(2)));
        }
    }
    return true;
}

// Claude Generated (Oct 2026, Q-G7/Q-G8): which backend a device gradient part runs on, "" = CPU.
std::string QMEngine::gpuGradBackend(const std::string& mode, const char* option, const char* tag, bool& failed) const
{
    if (!gpuRequested() || failed) return std::string();
    if (mode == "off" || mode == "false") return std::string();
    if (mode != "auto" && mode != "on" && mode != "true") {
        static bool warned[2] = { false, false };
        bool& w = warned[std::string(tag) == "qm_grad1e" ? 1 : 0];
        if (!w && CurcumaLogger::get_verbosity() >= 1) {
            w = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.{} '{}' (use auto|on|off); using auto", option, mode));
        }
    }
    const std::string backend = m_gpu;
    if (backend == "none" || !gpu_plugin::available(backend)) {
        failed = true;
        curcuma::reportGpuFallback(tag, "no GPU plugin for -gpu " + m_gpu);
        return std::string();
    }
    return backend;
}

// Claude Generated (Oct 2026, Q-G7): two-electron gradient on the device. Tables are rebuilt per
// gradient (they depend on the geometry; the gradient is formed once per geometry) and shared with
// the 1e part (Q-G8). The device sees the same cartesian density as qmint::gradientTwoElectron and the
// same canonical quartets; the only difference is the density-weighted quartet screen (threshold
// -qm.eri_screening / 100, 0 = all quartets, as the CPU). CURCUMA_QM_GPU_GRAD_CHECK=1 also runs the CPU
// reference and prints one comparison line (test_cases/qm_gpu/check_qm_gpu_grad.py parses it).
bool QMEngine::gpuGradientTwoElectron(const qmint::EriGpuTables* tables, const std::string& why_tables,
                                      const std::string& backend, const Matrix& Pc, double kx, Matrix& g2,
                                      std::string& info) const
{
    const auto t0 = std::chrono::steady_clock::now();
    std::string why = why_tables;
    std::unique_ptr<qmint::QMGpuGrad2e> dev;
    if (tables) {
        qmint::QMGpuGradExtra extra;
        extra.natoms = m_atomcount;
        extra.sh_atom = tables->sh_atom.data();
        extra.nprimpair = (int)tables->pp_ea.size();
        extra.pp_ea = tables->pp_ea.data();
        extra.pp_eb = tables->pp_eb.data();
        dev = gpu_plugin::createQmGrad2e(backend, tables->view(), extra, m_gpu_device, why);
    }
    const auto t1 = std::chrono::steady_clock::now();
    Matrix g = Matrix::Zero(m_atomcount, 3);
    const Matrix P = Pc;  // row-major, contiguous
    // The derivative integrals are not bounded by the Schwarz factors of the undifferentiated ones
    // (the centre derivative brings factors 2 alpha), so the quartet screen runs two orders tighter
    // than the ERI screen: benzene/def2-SVP 2.6e-10 (1e-12) vs 6.2e-12 Eh/Bohr (1e-14) from the
    // unscreened CPU gradient, for 5 % more quartets. 0 keeps every quartet (as the CPU).
    // Stage 6b (Nov 2026): with f/g shells the bound is weaker still (CH4/def2-QZVP 1.0e-10 Eh/Bohr at 1e-14,
    // 4.5e-13 at 1e-16, for 0.8 % more quartets and the same kernel time), so f/g bases screen at 1e-4.
    const double grad_thr = qmint::gpuGradScreen(m_eri_screening, tables ? tables->maxL : 0);
    if (!dev || !dev->compute(P.data(), grad_thr, kx, g.data())) {
        m_gpu_grad_failed = true;
        curcuma::reportGpuFallback("qm_grad", "device 2e gradient " + std::string(dev ? "kernel failed" : "not possible: " + why));
        return false;
    }
    g2 = g;
    const auto t2 = std::chrono::steady_clock::now();
    auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    info = fmt::format("{} ({}; setup {:.1f} ms)", dev->name(), dev->stats(), ms(t0, t1));
    if (const char* chk = std::getenv("CURCUMA_QM_GPU_GRAD_CHECK"); chk && chk[0] == '1') {
        const auto c0 = std::chrono::steady_clock::now();
        const Matrix gc = kx == 1.0 ? qmint::gradientTwoElectron(m_gto_basis, Pc, m_atomcount, m_threads)
                                    : qmint::gradientTwoElectronScaled(m_gto_basis, Pc, kx, m_atomcount, m_threads);
        const double cpu_ms = ms(c0, std::chrono::steady_clock::now());
        const Eigen::RowVector3d sd = g2.colwise().sum(), sc = gc.colwise().sum();
        CurcumaLogger::result(fmt::format(
            "QM GPU grad check: natoms={} max|dev-cpu|={:.3e} max|cpu|={:.3e} sum_dev=({:.3e},{:.3e},{:.3e}) "
            "sum_cpu=({:.3e},{:.3e},{:.3e}) quartets={} dev_ms={:.1f} cpu_ms={:.1f}",
            m_atomcount, (g2 - gc).cwiseAbs().maxCoeff(), gc.cwiseAbs().maxCoeff(), sd(0), sd(1), sd(2), sc(0), sc(1),
            sc(2), dev->lastQuartets(), ms(t0, t2), cpu_ms));
    }
    return true;
}

// Claude Generated (Oct 2026, Q-G8): one-electron gradient on the device from the Q-G7 tables plus
// shell centres, nuclei and nuclear charges. Same quantity as qmint::gradientOneElectron (no
// screening on either side). CURCUMA_QM_GPU_GRAD_CHECK=1 also runs the CPU 1e gradient from the same
// P, W and prints "QM GPU grad1e check: ..." (parsed by test_cases/qm_gpu/check_qm_gpu_grad.py).
bool QMEngine::gpuGradientOneElectron(const qmint::EriGpuTables* tables, const std::string& why_tables,
                                      const std::string& backend, const Matrix& posBohr, const Matrix& Pc,
                                      const Matrix& Wc, Matrix& g1, std::string& info) const
{
    const auto t0 = std::chrono::steady_clock::now();
    std::string why = why_tables;
    std::unique_ptr<qmint::QMGpuGrad1e> dev;
    if (tables) {
        const int ns = (int)tables->sh_atom.size();
        std::vector<double> sh_xyz(3 * (size_t)ns), atom_xyz(3 * (size_t)m_atomcount), atom_Z(m_atomcount);
        for (int s = 0; s < ns; ++s) {
            // cartesian tables: sh_out_first is the index of the shell's first function in m_gto_basis
            const GTO::Orbital& o = m_gto_basis[tables->sh_out_first[s]];
            sh_xyz[3 * s] = o.x;
            sh_xyz[3 * s + 1] = o.y;
            sh_xyz[3 * s + 2] = o.z;
        }
        for (int i = 0; i < m_atomcount; ++i) {
            for (int k = 0; k < 3; ++k) atom_xyz[3 * i + k] = posBohr(i, k);
            atom_Z[i] = (double)m_core_charges[i];
        }
        qmint::QMGpuGrad1eExtra extra;
        extra.base.natoms = m_atomcount;
        extra.base.sh_atom = tables->sh_atom.data();
        extra.base.nprimpair = (int)tables->pp_ea.size();
        extra.base.pp_ea = tables->pp_ea.data();
        extra.base.pp_eb = tables->pp_eb.data();
        extra.sh_xyz = sh_xyz.data();
        extra.atom_xyz = atom_xyz.data();
        extra.atom_Z = atom_Z.data();
        dev = gpu_plugin::createQmGrad1e(backend, tables->view(), extra, m_gpu_device, why);
    }
    const auto t1 = std::chrono::steady_clock::now();
    Matrix g = Matrix::Zero(m_atomcount, 3);
    const Matrix P = Pc, W = Wc;  // row-major, contiguous
    if (!dev || !dev->compute(P.data(), W.data(), g.data())) {
        m_gpu_grad1e_failed = true;
        curcuma::reportGpuFallback("qm_grad1e", "device 1e gradient " + std::string(dev ? "kernel failed" : "not possible: " + why));
        return false;
    }
    g1 = g;
    const auto t2 = std::chrono::steady_clock::now();
    auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    info = fmt::format("{} ({}; setup {:.1f} ms)", dev->name(), dev->stats(), ms(t0, t1));
    if (const char* chk = std::getenv("CURCUMA_QM_GPU_GRAD_CHECK"); chk && chk[0] == '1') {
        const auto c0 = std::chrono::steady_clock::now();
        const Matrix gc = qmint::gradientOneElectron(m_gto_basis, m_core_charges, posBohr, Pc, Wc, m_threads);
        const double cpu_ms = ms(c0, std::chrono::steady_clock::now());
        const Eigen::RowVector3d sd = g1.colwise().sum(), sc = gc.colwise().sum();
        CurcumaLogger::result(fmt::format(
            "QM GPU grad1e check: natoms={} max|dev-cpu|={:.3e} max|cpu|={:.3e} sum_dev=({:.3e},{:.3e},{:.3e}) "
            "sum_cpu=({:.3e},{:.3e},{:.3e}) dev_ms={:.1f} cpu_ms={:.1f}",
            m_atomcount, (g1 - gc).cwiseAbs().maxCoeff(), gc.cwiseAbs().maxCoeff(), sd(0), sd(1), sd(2), sc(0), sc(1),
            sc(2), ms(t0, t2), cpu_ms));
    }
    return true;
}

// =================================================================================
// Energy components
// =================================================================================

double QMEngine::calculateCoreRepulsionEnergy() const
{
    if (m_pbc && m_pbc_sys) return periodicNuclearRepulsion();  // QM_PERIODIC P2: Ewald sum (qm_periodic.cpp)
    // E_nn = sum_{i<j} Z_i * Z_j / R_ij  in atomic units (Hartree).
    // m_core_charges: Z, or Z - n_core for an atom with an ECP (Nov 2026); m_geometry is in Angstrom.
    double e_nn = 0.0;
    const int n = m_atomcount;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            const double dx = m_geometry(i, 0) - m_geometry(j, 0);
            const double dy = m_geometry(i, 1) - m_geometry(j, 1);
            const double dz = m_geometry(i, 2) - m_geometry(j, 2);
            const double r_ang = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r_ang < 1.0e-12) continue;  // skip coincident atoms
            const double r_bohr = Length::angstrom_to_bohr(r_ang);
            e_nn += (m_core_charges[i] * m_core_charges[j]) / r_bohr;
        }
    }
    return e_nn;
}