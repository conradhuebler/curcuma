/*
 * <Native GFN1/GFN2 on a GPU along a series of geometries against fresh calculations.>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026).
 *
 * MD and optimisation reuse one calculator: warm start, orbitals of the previous geometry, buffers larger than the current pair
 * list. A single point sees none of that. Two errors were found only this way (docs/SQM_SYCL.md): band energies up to
 * 0.42 Eh too low (oneMKL dot read old data behind the end) and gradient errors that grew with the age of the orbitals.
 *
 * Every geometry: energy and gradient of the series (default SCF threshold) against a fresh calculator with scf_threshold 1e-9.
 * The largest gradient deviation scatters by a factor of three between geometries, so the median over the series is the sharp
 * criterion; the limit per geometry is wide.
 *
 * Usage: test_xtb_gpu_series <backend> <structure.xyz> <geometries> <method>      exit 77 = skipped (no usable device)
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energycalculator.h"
#include "src/core/molecule.h"

#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using json = nlohmann::json;

namespace {
constexpr double kEnergyLimit = 2.0e-7;    // Eh; measured 2.3e-8 at 1410 atoms, the band energy error was 0.16
constexpr double kGradientLimit = 3.0e-6;  // Eh/Angstrom, one geometry; measured 1.3e-6, without the coupled angles up to 4.3e-5
constexpr double kMedianLimit = 7.0e-7;    // Eh/Angstrom, median; this series 5.9e-7 (gfn2) and 3.6e-7 (gfn1), without them 7.8e-7 and 9.7e-7
}

int main(int argc, char** argv)
{
    if (argc < 5) {
        std::printf("usage: %s <backend> <structure.xyz> <geometries> <method>\n", argv[0]);
        return 2;
    }
    const std::string backend = argv[1];
    const int steps = std::atoi(argv[3]);
    CurcumaLogger::set_verbosity(0);
    const curcuma::Molecule start(argv[2]);
    const int n = start.AtomCount();
    if (n < 2 || steps < 2) return 2;
    const Matrix x0 = start.getGeometry();

    // Smooth motion: every coordinate swings with its own period (12 to 60 geometries), amplitude 0.03 Angstrom (standard deviation).
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    Matrix amp(n, 3), period(n, 3), phase(n, 3);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k) {
            amp(i, k) = 0.03 * std::sqrt(-2.0 * std::log(1.0 - unit(rng))) * std::cos(2.0 * M_PI * unit(rng));
            period(i, k) = 12.0 + 48.0 * unit(rng);
            phase(i, k) = 2.0 * M_PI * unit(rng);
        }
    const auto geometry = [&](int t) {
        Matrix x = x0;
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k)
                x(i, k) += amp(i, k) * (std::sin(2.0 * M_PI * t / period(i, k) + phase(i, k)) - std::sin(phase(i, k)));
        return x;
    };

    bool good = true;
    {
        const std::string method = argv[4];
        // as -md: extrapolated charges
        const json config = { { "verbosity", 0 }, { "threads", 4 }, { "gpu", backend }, { "gpu_strict", true },
            { "xtb", { { "scf_extrapolation", "aspc" } } } };
        const auto fresh = [&](const Matrix& x, Matrix& gradient) {
            json c = config;
            c["xtb"] = { { "scf_extrapolation", "none" }, { "scf_threshold", 1.0e-9 } };
            curcuma::Molecule m = start;
            m.setGeometry(x);
            EnergyCalculator calculator(method, c);
            calculator.setMolecule(m.getMolInfo());
            const double e = calculator.CalculateEnergy(true);
            gradient = calculator.Gradient();
            return e;
        };
        EnergyCalculator series(method, config);
        series.setMolecule(start.getMolInfo());
        double worst_e = 0.0;
        std::vector<double> deviation;
        for (int t = 0; t < steps; ++t) {
            const Matrix x = geometry(t);
            series.updateGeometry(x);
            const double e = series.CalculateEnergy(true);
            const Matrix g = series.Gradient();
            Matrix ref;
            const double de = std::fabs(e - fresh(x, ref));
            const double dg = (g - ref).cwiseAbs().maxCoeff();
            const bool ok = std::isfinite(e) && e < 0.0 && de <= kEnergyLimit && dg <= kGradientLimit;   // false for NaN
            if (!ok) std::printf("%s geometry %d: E %.8f, |dE| %.2e Eh, max|dG| %.2e Eh/A FAIL\n", method.c_str(), t, e, de, dg);
            good = good && ok;
            worst_e = std::max(worst_e, de);
            deviation.push_back(dg);
        }
        std::sort(deviation.begin(), deviation.end());
        const double median = deviation[deviation.size() / 2];
        const bool ok = median <= kMedianLimit;
        good = good && ok;
        std::printf("%s, %d atoms, %d geometries on %s: max |dE| %.2e Eh, max|dG| median %.2e, largest %.2e Eh/A%s\n", method.c_str(), n,
            steps, backend.c_str(), worst_e, median, deviation.back(), ok ? "" : " FAIL (median)");
        std::fflush(stdout);
    }
    return good ? 0 : 1;
}
