/*
 * <react bookkeeping profile for the revgfnff react mode (stage R5 of docs/REV_GFNFF_REACT_GPU.md)>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 */

#pragma once

// Claude Generated (Dec 5, 2026, stage R5 spike, docs/REV_GFNFF_REACT_R5.md): CURCUMA_REACT_R5_PROF=1 sums the
// wall time of every react bookkeeping phase (scan, transition begin/finish, corner and slot parameter generation and
// its sub-phases, workspace install, the dE_jump diagnostic evaluations, the corner loop) over the whole run and
// prints one REACT_R5_PROF line per bucket at program exit (stderr). Timing only: no numerical path reads it, and
// with the variable unset every hook is one load of a static bool. Header-only, one instance per process (inline
// function with a static local), so GFNFF and FFWorkspace share it without a class-layout change (plugin ABI unchanged).

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <string>
#include <vector>

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"

namespace curcuma {
namespace react_r5 {

struct Profile {
    bool on = false;
    std::mutex mtx;
    struct Bucket {
        std::string name;
        double ms = 0.0;
        long n = 0;
    };
    std::vector<Bucket> acc;

    Profile()
    {
        const char* e = curcuma::gfnff::devopt("dev_react_r5_prof");   // former CURCUMA_REACT_R5_PROF
        on = e && e[0] == '1';
    }
    static Profile& instance();

    void add(const char* name, double ms, long count = 1)
    {
        if (!on)
            return;
        std::lock_guard<std::mutex> lock(mtx);
        for (auto& b : acc)
            if (b.name == name) {
                b.ms += ms;
                b.n += count;
                return;
            }
        acc.push_back(Bucket { name, ms, count });
    }
    /// forget everything recorded so far (called at the end of the molecule set-up, so the run is profiled alone)
    void reset()
    {
        if (!on)
            return;
        std::lock_guard<std::mutex> lock(mtx);
        acc.clear();
    }
    void report()
    {
        if (!on)
            return;
        std::lock_guard<std::mutex> lock(mtx);
        for (const auto& b : acc)
            std::fprintf(stderr, "REACT_R5_PROF %-48s total_ms %12.3f n %9ld mean_ms %10.4f\n", b.name.c_str(), b.ms, b.n,
                b.n > 0 ? b.ms / static_cast<double>(b.n) : 0.0);
        std::fflush(stderr);
    }
};

inline Profile& Profile::instance()
{
    static Profile p;
    // registered after p is complete, so the report runs before p is destroyed
    static const bool registered = p.on && (std::atexit([] { Profile::instance().report(); }) == 0);
    (void)registered;
    return p;
}

inline bool profiling() { return Profile::instance().on; }

/// RAII wall-time stamp into one bucket (no clock read when profiling is off)
struct Scope {
    const char* name;
    bool on;
    std::chrono::steady_clock::time_point t0;
    explicit Scope(const char* n)
        : name(n)
        , on(profiling())
    {
        if (on)
            t0 = std::chrono::steady_clock::now();
    }
    ~Scope()
    {
        if (on)
            Profile::instance().add(name, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    }
};

} // namespace react_r5
} // namespace curcuma
