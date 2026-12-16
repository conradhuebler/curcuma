/*
 * Phase-2 projected-PCG start vector from eeq_extrapolation (H8), GFN-FF on the CPU.
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026, lever H8). GPL-3.0.
 *
 * One EnergyCalculator per mode walks the same geometry sequence in-process, so the solver history is used:
 *   off   : solve_method ppcg, eeq_extrapolation none (start = previous charges, the default)
 *   aspc  : solve_method ppcg, eeq_extrapolation aspc, order 2
 *   exact : solve_method cholesky (direct solve, the tight reference)
 * Sequence: a smooth path with equal steps (MD-like), central 4-point finite differences of the energy for a few
 * coordinates (irregular steps of +-h, +-2h, as a numerical Hessian or FD test), then a jump of 0.5 Angstrom and back.
 *
 * Asserts
 *   (A) the first two frames (no history) are bitwise equal for off and aspc;
 *   (B) the extrapolation fired on the smooth path, and the jump reset the history (counter of guard resets > 0);
 *   (C) energies and gradients of aspc are not further from the exact solve than off: max over frames of
 *       |aspc - exact| <= 10 x max |off - exact| + 1e-11 (Eh, Eh/A); both maxima are printed;
 *   (D) finite differences: max |FD - analytic| with aspc <= 2 x the same with off + 1e-9 Eh/A (warm-start noise
 *       must not degrade an in-process FD derivative).
 *
 *   test_eeq_ppcg_warmstart <molecule.xyz>
 */

#include "src/core/energycalculator.h"
#include "src/core/molecule.h"
#include "src/core/global.h"
#include "src/core/energy_calculators/computational_method.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/eeq_solver.h"

#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using json = nlohmann::json;

namespace {

struct Run {
    std::vector<double> E;          // per frame (Eh)
    std::vector<Matrix> G;          // per frame (Eh/A)
    std::vector<double> fd_err;     // |FD - analytic| per checked coordinate (Eh/A)
    long extrap = -1, resets = -1;
    bool ok = false;
};

json makeConfig(const std::string& solver, const std::string& extrap)
{
    return json{ { "verbosity", 0 }, { "threads", 1 }, { "gfnff", json::object() },
        { "eeq_solver", { { "solve_method", solver }, { "eeq_extrapolation", extrap }, { "eeq_extrapolation_order", 2 } } } };
}

// Smooth path (equal steps), 4-point FD of the energy for ncheck coordinates, then a jump and back.
Run walk(const Mol& base, const std::string& solver, const std::string& extrap, int nsmooth, int ncheck, double h)
{
    Run r;
    EnergyCalculator ec("gfnff", makeConfig(solver, extrap));
    Mol mol = base;
    const int nat = mol.m_number_atoms;
    const Geometry g0 = mol.m_geometry;
    ec.setMolecule(mol);
    auto eval = [&](const Matrix& g, bool grad) {
        ec.updateGeometry(g);
        const double e = ec.CalculateEnergy(grad);
        if (grad) r.G.push_back(ec.Gradient());
        return e;
    };
    Matrix g = g0;
    for (int k = 0; k <= nsmooth; ++k) {
        for (int i = 0; i < nat; ++i)
            for (int d = 0; d < 3; ++d)
                g(i, d) = g0(i, d) + 0.004 * std::sin(0.25 * k + 0.7 * i + 1.3 * d);
        const double e = eval(g, true);
        if (!std::isfinite(e)) return r;
        r.E.push_back(e);
    }
    // FD on the last smooth geometry (analytic gradient first, then +-h, +-2h per coordinate)
    const double e_ref = eval(g, true);
    r.E.push_back(e_ref);
    const Matrix ga = r.G.back();
    for (int c = 0; c < ncheck; ++c) {
        const int a = (c * 37) % nat, d = c % 3;
        Matrix gp = g, gm = g, gp2 = g, gm2 = g;
        gp(a, d) += h; gm(a, d) -= h; gp2(a, d) += 2 * h; gm2(a, d) -= 2 * h;
        const double ep = eval(gp, false), em = eval(gm, false), ep2 = eval(gp2, false), em2 = eval(gm2, false);
        const double fd = (8.0 * (ep - em) - (ep2 - em2)) / (12.0 * h);
        r.fd_err.push_back(std::fabs(fd - ga(a, d)));
    }
    // jump: every atom 0.5 A along x (above eeq_extrapolation_max_step_bohr 0.5), then back
    Matrix gj = g;
    for (int i = 0; i < nat; ++i) gj(i, 0) += (i % 2 == 0) ? 0.5 : -0.5;
    r.E.push_back(eval(gj, true));
    r.E.push_back(eval(g, true));
    if (GFNFF* ff = ec.Interface() ? ec.Interface()->gfnffInstance() : nullptr) {
        if (const EEQSolver* s = ff->eeqSolver()) {
            r.extrap = s->ppcgExtrapolationCount();
            r.resets = s->ppcgExtrapolationResets();
        }
    }
    r.ok = true;
    return r;
}

double maxDiffE(const Run& a, const Run& b)
{
    double m = 0.0;
    for (size_t k = 0; k < a.E.size(); ++k) m = std::max(m, std::fabs(a.E[k] - b.E[k]));
    return m;
}

double maxDiffG(const Run& a, const Run& b)
{
    double m = 0.0;
    for (size_t k = 0; k < a.G.size(); ++k) m = std::max(m, (a.G[k] - b.G[k]).cwiseAbs().maxCoeff());
    return m;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s <molecule.xyz>\n", argv[0]);
        return 2;
    }
    curcuma::Molecule molecule(argv[1]);
    const Mol base = molecule.getMolInfo();
    if (base.m_number_atoms <= 0) {
        std::fprintf(stderr, "failed to load %s\n", argv[1]);
        return 2;
    }
    const int nsmooth = 14, ncheck = 6;
    const double h = 5e-4;   // Angstrom
    const Run off = walk(base, "ppcg", "none", nsmooth, ncheck, h);
    const Run on = walk(base, "ppcg", "aspc", nsmooth, ncheck, h);
    const Run ex = walk(base, "cholesky", "none", nsmooth, ncheck, h);
    if (!off.ok || !on.ok || !ex.ok || off.E.size() != on.E.size() || off.E.size() != ex.E.size()
        || off.G.size() != on.G.size() || off.G.size() != ex.G.size()) {
        std::printf("FAIL: a run did not finish\n");
        return 1;
    }
    bool ok = true;
    // (A) no history: bitwise equal
    const bool first_equal = off.E[0] == on.E[0] && off.E[1] == on.E[1] && (off.G[0] - on.G[0]).cwiseAbs().maxCoeff() == 0.0
        && (off.G[1] - on.G[1]).cwiseAbs().maxCoeff() == 0.0;
    std::printf("(A) frames 0,1 bitwise equal off/aspc: %s\n", first_equal ? "yes" : "NO");
    ok &= first_equal;
    // (B) activation and jump guard
    std::printf("(B) aspc: extrapolated starts %ld, guard resets %ld (off: %ld / %ld)\n", on.extrap, on.resets, off.extrap, off.resets);
    ok &= on.extrap > 0 && on.resets >= 2 && off.extrap == 0;
    // (C) distance to the exact solve
    const double dEoff = maxDiffE(off, ex), dEon = maxDiffE(on, ex), dGoff = maxDiffG(off, ex), dGon = maxDiffG(on, ex);
    std::printf("(C) max|E - exact|: off %.3e  aspc %.3e Eh ; max|G - exact|: off %.3e  aspc %.3e Eh/A ; max|E aspc - off| %.3e\n",
                dEoff, dEon, dGoff, dGon, maxDiffE(on, off));
    ok &= dEon <= 10.0 * dEoff + 1e-11 && dGon <= 10.0 * dGoff + 1e-11;
    // (D) finite differences
    const double fdoff = *std::max_element(off.fd_err.begin(), off.fd_err.end());
    const double fdon = *std::max_element(on.fd_err.begin(), on.fd_err.end());
    const double fdex = *std::max_element(ex.fd_err.begin(), ex.fd_err.end());
    std::printf("(D) 4-point FD h=%.0e A, %d coordinates: max|FD - analytic| off %.3e  aspc %.3e  exact %.3e Eh/A\n", h, ncheck,
                fdoff, fdon, fdex);
    ok &= fdon <= 2.0 * fdoff + 1e-9;
    std::printf("%s\n", ok ? "ALL PASS" : "FAILURES");
    return ok ? 0 : 1;
}
