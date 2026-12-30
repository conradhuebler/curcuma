/*
 * <Iteration table of the native QM SCF loops>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

#pragma once

// Claude Generated (Dec 2026): one table for the host, device and UHF loops, laid out as the one of the native xTB SCF
// (xtb_native.cpp): header once, then iter, E, |dE|, convergence measures and the wall time of the iteration.

#include "src/core/curcuma_logger.h"

#include <chrono>
#include <cmath>
#include <string>

#include <fmt/format.h>

namespace qmscf {

class IterationTable {
public:
    /// Prints the header. mode: the SCF accelerator (diis, adiis, plain).
    IterationTable(const std::string& mode, const std::string& guess)
    {
        if (CurcumaLogger::get_verbosity() < 1) return;
        CurcumaLogger::result(fmt::format("SCF iterations (mode={}, guess={}):", mode, guess));
        CurcumaLogger::result("  iter            E_elec/Eh            dE            dP          |g|     t/ms");
    }

    /// One row; note (may be empty) is appended in brackets.
    void row(int iter, double energy, double delta_P, double gradient, std::chrono::steady_clock::time_point t0,
             const std::string& note = std::string())
    {
        const double dE = m_have ? std::fabs(energy - m_energy) : 0.0;
        m_energy = energy;
        m_have = true;
        if (CurcumaLogger::get_verbosity() < 1) return;
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        CurcumaLogger::result(fmt::format("  {:4d}   {:18.10f}   {:10.2e}   {:10.2e}   {:10.2e}   {:6.1f}{}", iter, energy, dE,
                                          delta_P, gradient, ms, note.empty() ? note : "   [" + note + "]"));
    }

private:
    double m_energy = 0.0;
    bool m_have = false;
};

} // namespace qmscf
