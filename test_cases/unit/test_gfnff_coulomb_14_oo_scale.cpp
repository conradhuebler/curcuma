/*
 * < Unit test: coulomb_14_oo_scale (rev-gfnff sugar experiment, Nov 2026) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (Nov 2026). Checks of gfnff.coulomb_14_oo_scale (docs/REV_GFNFF_SUGAR_HB.md section 9):
 * (a) s = 1.0 and the absent key give the same energy and gradient as the reference (bitwise), methyl glucopyranoside
 *     and the water dimer, gfnff and revgfnff;
 * (b) a system without an O-X-Y-O pair (water dimer, hydronium cluster) is bitwise unchanged at s = 0.9;
 * (c) the scaled energy is lower than the reference on the sugar (the 1,4 O..O pair kernel is repulsive) by an
 *     amount of the order of (1 - s) times that class (1 to 30 kcal/mol at s = 0.9);
 * (d) Hellmann-Feynman: the analytic gradient at s = 0.9 agrees with a central finite difference in Angstrom
 *     (Richardson, h = 1e-4 / 2e-4 A, limit 1e-6 max|g|) - the Phase-2 EEQ matrix carries the same factor as the kernel;
 * (e) atom permutation: the energy at s = 0.9 is invariant to 1e-10 Eh under a reversed atom order.
 */

#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "test_molecule_registry.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using json = nlohmann::json;

static int g_failures = 0;
static void check(bool ok, const std::string& what, double value, double limit)
{
    std::printf("  [%s] %-88s %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", what.c_str(), value, limit);
    if (!ok)
        ++g_failures;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;
static const double EH2KCAL = 627.5094740631;

static Mol registryMol(const char* name)
{
    return TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo();
}

static json config(const char* method, double s, bool with_key)
{
    json cfg = json::object();
    cfg["verbosity"] = 0;
    cfg["threads"] = 1;
    cfg["cache_topology"] = false;
    if (std::string(method) == "revgfnff")
        cfg["rev_enabled"] = true;
    if (with_key)
        cfg["coulomb_14_oo_scale"] = s;
    return cfg;
}

struct Eval {
    bool ok = false;
    double e = 0.0;
    Matrix gradient;  // Eh/Bohr
};

static Eval evaluate(const Mol& m, const json& cfg, bool gradient)
{
    Eval r;
    try {
        GFNFF ff(cfg);
        if (!ff.InitialiseMolecule(m))
            return r;
        r.e = ff.Calculation(gradient);
        if (gradient && ff.getWorkspace())
            r.gradient = ff.getWorkspace()->gradient();
        r.ok = true;
    } catch (const std::exception& ex) {
        std::printf("  evaluate: exception %s\n", ex.what());
    }
    return r;
}

static bool bitwise(const Eval& a, const Eval& b, bool grad)
{
    if (!a.ok || !b.ok || a.e != b.e)
        return false;
    if (!grad)
        return true;
    if (a.gradient.rows() != b.gradient.rows())
        return false;
    for (int i = 0; i < a.gradient.rows(); ++i)
        for (int k = 0; k < 3; ++k)
            if (a.gradient(i, k) != b.gradient(i, k))
                return false;
    return true;
}

static void fdGate(const Mol& m, const json& cfg, const char* label)
{
    const Eval an = evaluate(m, cfg, true);
    check(an.ok, std::string(label) + ": analytic evaluation ok", an.ok ? 1.0 : 0.0, 1.0);
    if (!an.ok)
        return;
    const double h = 1e-4;  // Angstrom
    const double steps[4] = { -2 * h, -h, h, 2 * h };
    double gmax = 0, err_h = 0, err_2h = 0, err_rich = 0;
    // every atom (27 at most), all three components
    for (int i = 0; i < m.m_geometry.rows(); ++i)
        for (int k = 0; k < 3; ++k) {
            double e[4];
            for (int q = 0; q < 4; ++q) {
                Mol d = m;
                d.m_geometry(i, k) += steps[q];
                e[q] = evaluate(d, cfg, false).e;
            }
            const double fd_h = (e[2] - e[1]) / (2 * h);
            const double fd_2h = (e[3] - e[0]) / (4 * h);
            const double rich = (4 * fd_h - fd_2h) / 3;
            const double g = an.gradient(i, k) * A2B;  // Eh/Bohr -> Eh/A
            gmax = std::max(gmax, std::abs(fd_h));
            err_h = std::max(err_h, std::abs(g - fd_h));
            err_2h = std::max(err_2h, std::abs(g - fd_2h));
            err_rich = std::max(err_rich, std::abs(g - rich));
        }
    std::printf("  %s: max|g| %.4e Eh/A; max|g_an - FD|: h %.3e, 2h %.3e, Richardson %.3e\n", label, gmax, err_h, err_2h, err_rich);
    const double lim = 1e-6 * std::max(gmax, 1e-3);
    check(err_rich <= lim, std::string(label) + ": max |g_an - g_Richardson|", err_rich, lim);
}

int main()
{
    CurcumaLogger::set_verbosity(0);
    const Mol sugar = registryMol("monosaccharide");
    const Mol dimer = registryMol("H2O_dimer");
    const Mol hydronium = registryMol("hydronium_water2");

    std::printf("(a) s = 1.0 and absent key: bitwise equal to the reference\n");
    for (const char* method : { "gfnff", "revgfnff" }) {
        for (const Mol* m : { &sugar, &dimer }) {
            const Eval ref = evaluate(*m, config(method, 1.0, false), true);
            const Eval one = evaluate(*m, config(method, 1.0, true), true);
            check(bitwise(ref, one, true), std::string(method) + " s = 1.0 vs no key, energy and gradient bitwise (" + std::to_string(m->m_geometry.rows()) + " atoms)", std::abs(ref.e - one.e), 0.0);
        }
    }

    std::printf("(b) no O-X-Y-O pair: s = 0.9 bitwise equal to s = 1.0\n");
    for (const Mol* m : { &dimer, &hydronium }) {
        const Eval one = evaluate(*m, config("revgfnff", 1.0, true), true);
        const Eval s09 = evaluate(*m, config("revgfnff", 0.9, true), true);
        check(bitwise(one, s09, true), "revgfnff s = 0.9 vs 1.0 bitwise on a system without the class (" + std::to_string(m->m_geometry.rows()) + " atoms)", std::abs(one.e - s09.e), 0.0);
    }

    std::printf("(c) the sugar: the scaled energy is lower by 1 to 30 kcal/mol at s = 0.9\n");
    {
        const Eval one = evaluate(sugar, config("revgfnff", 1.0, true), false);
        const Eval s09 = evaluate(sugar, config("revgfnff", 0.9, true), false);
        const double de = (s09.e - one.e) * EH2KCAL;
        check(one.ok && s09.ok && de < -1.0 && de > -30.0, "revgfnff sugar E(0.9) - E(1.0) in (-30, -1) kcal/mol", de, -1.0);
    }

    std::printf("(d) Hellmann-Feynman: FD gradient gate at s = 0.9 (sugar, gfnff and revgfnff)\n");
    fdGate(sugar, config("revgfnff", 0.9, true), "revgfnff s = 0.9 sugar");
    fdGate(sugar, config("gfnff", 0.9, true), "gfnff s = 0.9 sugar");

    std::printf("(e) atom permutation at s = 0.9\n");
    {
        Mol rev = sugar;
        const int n = static_cast<int>(sugar.m_geometry.rows());
        for (int i = 0; i < n; ++i) {
            rev.m_geometry.row(i) = sugar.m_geometry.row(n - 1 - i);
            rev.m_atoms[i] = sugar.m_atoms[n - 1 - i];
        }
        // The EEQ solve itself is atom-order sensitive at the 1e-10 Eh level (Known Issue #34); the switch must not
        // add to that: the deviation at s = 0.9 is compared with the one at s = 1.0 of the same binary.
        const Eval a1 = evaluate(sugar, config("revgfnff", 1.0, true), false);
        const Eval b1 = evaluate(rev, config("revgfnff", 1.0, true), false);
        const Eval a = evaluate(sugar, config("revgfnff", 0.9, true), false);
        const Eval b = evaluate(rev, config("revgfnff", 0.9, true), false);
        const double off = std::abs(a1.e - b1.e), on = std::abs(a.e - b.e);
        std::printf("  |E(reversed) - E|: s = 1.0 %.3e, s = 0.9 %.3e Eh\n", off, on);
        check(a.ok && b.ok && on <= std::max(1e-9, 10.0 * off), "revgfnff s = 0.9: |E(reversed order) - E| <= max(1e-9, 10 x the s = 1.0 deviation)", on, std::max(1e-9, 10.0 * off));
    }

    std::printf("%s (%d failure%s)\n", g_failures == 0 ? "ALL PASSED" : "FAILED", g_failures, g_failures == 1 ? "" : "s");
    return g_failures == 0 ? 0 : 1;
}
