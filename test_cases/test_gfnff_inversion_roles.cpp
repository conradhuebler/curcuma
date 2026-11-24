/*
 * <GFN-FF inversion role-rule test>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Oct 2026): checks the -gfnff.inversion_role_rule options. This constructs
 * GFNFF directly (no method-name dispatch), so "default" here means the PARAM's own default,
 * "reference" - the same one plain -method gfnff uses. Method revgfnff/gfnff-rev override it
 * to "orbit" by default in method_factory.cpp's createNativeGfnff(), not tested here.
 *
 *   1. the default equals an explicit "reference" (no behaviour change without the flag);
 *   2. "sorted", "orbit" and, since the xtb sort default of Nov 24, 2026, "reference" are invariant
 *      under atom permutations (the reference with the pprcht ssort, inversion_sort_xtb false, is not -
 *      RSE43/P25 and BHPERI/04ts spread by 3-4 / 2.4 kcal/mol, which the test also checks so
 *      that it would notice if the input no longer exercised the bug);
 *   3. the analytic gradient of "sorted" and "orbit" matches the full finite difference
 *      (GFNFF::NumGrad, EEQ + CN recomputed) like the default does.
 *
 * Usage: test_gfnff_inversion_roles <dir with RSE43_P25.xyz and BHPERI_04ts.xyz>
 */

#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/curcuma_logger.h"
#include "src/core/molecule.h"

#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using json = nlohmann::json;

static constexpr double H2K = 627.5094740631;

static double energyOf(const Mol& mol, const std::string& rule, Matrix* grad = nullptr, Matrix* numgrad = nullptr,
                       int sort_xtb = -1)
{
    json config = json::object();
    if (sort_xtb >= 0)   // Nov 24, 2026 (merge of devel/methods): inversion_sort_xtb, -1 = PARAM default (true)
        config["inversion_sort_xtb"] = (sort_xtb == 1);
    config["verbosity"] = 0;
    config["threads"] = 1;
    config["cache_topology"] = false;
    if (!rule.empty())
        config["inversion_role_rule"] = rule;
    GFNFF gfnff(config);
    if (!gfnff.InitialiseMolecule(mol))
        return std::nan("");
    const double e = gfnff.Calculation(grad != nullptr);
    if (grad)
        *grad = gfnff.Gradient();
    if (numgrad)
        *numgrad = gfnff.NumGrad();
    return e;
}

static Mol permuted(const Mol& in, const std::vector<int>& perm)
{
    Mol out = in;
    out.m_bonds.clear();
    out.m_partial_charges = Vector();
    out.m_topology = Matrix();
    for (size_t k = 0; k < perm.size(); ++k) {
        out.m_atoms[k] = in.m_atoms[perm[k]];
        out.m_geometry.row(k) = in.m_geometry.row(perm[k]);
    }
    return out;
}

int main(int argc, char* argv[])
{
    CurcumaLogger::set_verbosity(0);
    const std::string dir = argc > 1 ? argv[1] : ".";
    int failures = 0;

    // tolerances: the energy print floor of these structures is ~1e-8 Eh; the "sorted"/"orbit"
    // spread may still carry the separate neutral-Coulomb order dependence (~4e-7 Eh on P25,
    // REV_GFNFF_TODO #12), so 1e-6 Eh is the invariance gate, while the reference spread must
    // exceed 1e-3 Eh (it is 3.4e-3 / 3.9e-3 Eh here).
    const double tol_invariant = 1.0e-6;
    const double min_ref_spread = 1.0e-3;

    for (const std::string name : { "RSE43_P25", "BHPERI_04ts" }) {
        curcuma::Molecule cmol(dir + "/" + name + ".xyz");
        const Mol mol = cmol.getMolInfo();
        const int n = mol.m_number_atoms;
        std::cout << "--- " << name << " (" << n << " atoms) ---\n";

        // (1) default == explicit reference
        const double e_def = energyOf(mol, "");
        const double e_ref = energyOf(mol, "reference");
        const bool same = (e_def == e_ref);
        std::cout << "  default " << std::setprecision(12) << e_def << "  reference " << e_ref
                  << (same ? "  [PASS]\n" : "  [FAIL]\n");
        failures += same ? 0 : 1;

        // (2) permutation invariance: identity, reverse, 8 seeded random orders
        std::vector<std::vector<int>> perms;
        std::vector<int> id(n);
        for (int i = 0; i < n; ++i) id[i] = i;
        perms.push_back(id);
        perms.push_back(std::vector<int>(id.rbegin(), id.rend()));
        std::mt19937 rng(20261009);
        for (int k = 0; k < 8; ++k) {
            std::vector<int> p = id;
            std::shuffle(p.begin(), p.end(), rng);
            perms.push_back(p);
        }
        // Since Nov 24, 2026 (devel/methods, inversion_sort_xtb default true) the "reference" rule sorts with the
        // xtb selection sort and is order-independent up to the neutral-Coulomb part; the numbering defect of the
        // pprcht ssort is checked as "pprcht" (reference + inversion_sort_xtb false), so the test still notices
        // when the input stops exercising it.
        for (const std::string rule : { "pprcht", "reference", "sorted", "orbit" }) {
            double emin = 1e30, emax = -1e30;
            for (const auto& p : perms) {
                const double e = (rule == "pprcht") ? energyOf(permuted(mol, p), "reference", nullptr, nullptr, 0)
                                                    : energyOf(permuted(mol, p), rule);
                emin = std::min(emin, e);
                emax = std::max(emax, e);
            }
            const double spread = emax - emin;
            bool ok = (rule == "pprcht") ? (spread > min_ref_spread) : (spread < tol_invariant);
            std::cout << "  " << std::setw(9) << rule << " spread over " << perms.size()
                      << " orders: " << std::scientific << std::setprecision(3) << spread << " Eh ("
                      << std::fixed << std::setprecision(4) << spread * H2K << " kcal/mol)"
                      << (ok ? "  [PASS]\n" : "  [FAIL]\n");
            failures += ok ? 0 : 1;
        }

        // (3) analytic vs full finite-difference gradient, all three rules
        for (const std::string rule : { "reference", "sorted", "orbit" }) {
            Matrix g, gn;
            energyOf(mol, rule, &g, &gn);
            const double maxdiff = (g - gn).cwiseAbs().maxCoeff();
            const bool ok = std::isfinite(maxdiff) && maxdiff < 1.0e-5;
            std::cout << "  " << std::setw(9) << rule << " max|g_anal - g_FD| = " << std::scientific
                      << std::setprecision(3) << maxdiff << (ok ? "  [PASS]\n" : "  [FAIL]\n");
            failures += ok ? 0 : 1;
        }
    }
    std::cout << (failures == 0 ? "ALL PASSED\n" : "FAILURES: " + std::to_string(failures) + "\n");
    return failures == 0 ? 0 : 1;
}
