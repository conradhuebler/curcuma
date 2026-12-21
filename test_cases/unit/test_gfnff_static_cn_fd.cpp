/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * Finite-difference gate of the frozen-CN surface (-gfnff.static_cn true) - Claude Generated (Dec 20, 2026).
 *
 * With frozen CN the force is the derivative of the energy E(x; CN0), CN0 captured after the first call, without the CN
 * chain rule (docs/GFNFF_PME_ROCM_PORT.md, "static_cn force convention"). One method instance per molecule:
 *   call 1 at x0 captures CN0 (unfrozen gradient, kept for the negative control),
 *   call 2 at x0 is the frozen gradient g,
 *   calls at x0 +- h e_k (all 3N coordinates, h = 2e-4 A, central) give the FD gradient of the frozen surface.
 * Checks: max |g - g_FD| <= LIMIT (1e-6 Eh/A); the unfrozen gradient of call 1 must miss g_FD by more than 20 x LIMIT
 * (otherwise the test cannot tell the surfaces apart).
 * Usage: test_gfnff_static_cn_fd [cpu|rocm|cuda] [static_cn|static_charges|static_all] (frozen charges: E(x; q0), no response term); exit 77 when rocm or cuda is requested and no device answers or it is not built.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/qm_methods/gfnff_method.h"
#ifdef GFNFF_STATICFD_ROCM
#include "src/core/energy_calculators/qm_methods/gfnff_hip_method.h"
#endif
#ifdef GFNFF_STATICFD_CUDA
#include "src/core/energy_calculators/qm_methods/gfnff_gpu_method.h"
#endif
#include "src/core/molecule.h"
#include "test_molecule_registry.h"
#include "json.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>

using json = nlohmann::json;

#include "generated/parameter_registry.h"
static struct RegistryInitializer {
    RegistryInitializer() { initialize_generated_registry(); }
} registry_initializer;

static const double LIMIT = 1e-6;
static const double H = 2e-4;
static int g_failures = 0;

static const char* g_mode = "static_cn";   // static_cn | static_charges | static_all

static bool g_cuda = false;   // CUDA device method (built with GFNFF_STATICFD_CUDA)

static std::unique_ptr<ComputationalMethod> make(bool rocm, const json& cfg)
{
#ifdef GFNFF_STATICFD_CUDA
    if (g_cuda)
        return std::make_unique<GFNFFGPUComputationalMethod>("gfnff", cfg);
#endif
#ifdef GFNFF_STATICFD_ROCM
    if (rocm)
        return std::make_unique<GFNFFHipComputationalMethod>("gfnff", cfg);
#endif
    (void)rocm;
    return std::make_unique<GFNFFComputationalMethod>("gfnff", cfg);
}

/// 0 = pass, 1 = fail, 77 = no device
static int runCase(bool rocm, const char* name)
{
    json cfg = json::object();
    cfg["verbosity"] = 0;
    cfg["threads"] = 1;
    cfg["cache_topology"] = false;
    cfg[g_mode] = true;
    cfg["hb_update_force_every"] = 1;
    Mol m = TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo();
    auto meth = make(rocm, cfg);
    if (!meth->setMolecule(m) || meth->hasError()) {
        std::printf("  set-up failed for %s: %s\n", name, meth->getErrorMessage().c_str());
        return (rocm || g_cuda) ? 77 : 1;
    }
    const int n = static_cast<int>(m.m_geometry.rows());
    const double e1 = meth->calculateEnergy(true);
    const Matrix g_unfrozen = meth->getGradient();
    const double e2 = meth->calculateEnergy(true);
    const Matrix g = meth->getGradient();

    Matrix fd(n, 3);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k) {
            Matrix xp = m.m_geometry, xm = m.m_geometry;
            xp(i, k) += H;
            xm(i, k) -= H;
            meth->updateGeometry(xp);
            const double ep = meth->calculateEnergy(false);
            meth->updateGeometry(xm);
            const double em = meth->calculateEnergy(false);
            fd(i, k) = (ep - em) / (2.0 * H);
        }
    const double d_frozen = (g - fd).cwiseAbs().maxCoeff();
    const double d_unfrozen = (g_unfrozen - fd).cwiseAbs().maxCoeff();
    std::printf("  %s (%d atoms): E call1 %.10f call2 %.10f\n", name, n, e1, e2);
    const bool ok1 = d_frozen <= LIMIT;
    // static_charges alone: the Hellmann-Feynman gradient has no charge-response term, frozen and live gradient coincide
    const bool control = std::strcmp(g_mode, "static_charges") != 0;
    const bool ok2 = d_unfrozen > 20 * LIMIT;
    std::printf("  [%s] frozen gradient vs FD: max |dg| = %.3e Eh/A (limit %.1e)\n", ok1 ? "PASS" : "FAIL", d_frozen, LIMIT);
    std::printf("  [%s] negative control, unfrozen gradient of call 1 vs FD: %.3e Eh/A (must exceed %.1e%s)\n",
        (ok2 || !control) ? "PASS" : "FAIL", d_unfrozen, 20 * LIMIT, control ? "" : "; not applicable for static_charges");
    // Freeze visible: at a geometry moved by up to 0.05 A the frozen instance and a live instance (no static option) differ.
    Matrix xd = m.m_geometry;
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k)
            xd(i, k) += 0.05 * std::sin(1.7 * i + 2.3 * k + 0.4);
    meth->updateGeometry(xd);
    const double e_frozen = meth->calculateEnergy(false);
    json live = cfg;
    live[g_mode] = false;
    auto ref = make(rocm, live);
    ref->setMolecule(m);
    ref->updateGeometry(xd);
    const double e_live = ref->calculateEnergy(false);
    const bool ok3 = std::abs(e_frozen - e_live) > 1e-6;
    std::printf("  [%s] freeze visible, |E frozen - E live| at a displaced geometry: %.3e Eh (must exceed 1e-6)\n", ok3 ? "PASS" : "FAIL",
        std::abs(e_frozen - e_live));
    return (ok1 && (ok2 || !control) && ok3) ? 0 : 1;
}

int main(int argc, char** argv)
{
    const bool rocm = argc > 1 && std::strcmp(argv[1], "rocm") == 0;
#ifndef GFNFF_STATICFD_ROCM
    if (rocm) {
        std::printf("built without ROCm: skipped\n");
        return 77;
    }
#endif
    g_cuda = argc > 1 && std::strcmp(argv[1], "cuda") == 0;
#ifndef GFNFF_STATICFD_CUDA
    if (g_cuda) {
        std::printf("built without CUDA: skipped\n");
        return 77;
    }
#endif
    if (argc > 2)
        g_mode = argv[2];
    std::printf("mode -gfnff.%s true, %s\n", g_mode, rocm ? "ROCm" : (g_cuda ? "CUDA" : "CPU"));
    CurcumaLogger::set_verbosity(0);
    for (const char* name : { "caffeine", "acetic_acid_dimer" }) {
        const int r = runCase(rocm, name);
        if (r == 77)
            return 77;
        g_failures += r;
    }
    std::printf("%s: %d failure(s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures);
    return g_failures == 0 ? 0 : 1;
}
