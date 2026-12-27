/*
 * <How long idle OpenMP threads wait actively>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). libgomp lets idle threads spin 300000 times (some ms) before they sleep. They keep the cores from the other
 * threads of the program and from other programs on the same cores: GFN-FF with as many cores as threads took twice as long, two gfn2 runs on
 * the same four cores more than ten times as long (docs/SQM_THREADING.md, "Waiting threads"). GOMP_SPINCOUNT is the only way to change it, and
 * libgomp reads it when it is loaded. So the program starts itself once more with the variable set, before any library is initialised.
 * GOMP_SPINCOUNT or OMP_WAIT_POLICY of the user are kept, nothing is started again then.
 */
#if defined(__linux__) && defined(__GLIBC__) && defined(__GNUC__) && defined(_OPENMP)
#include <cstdlib>
#include <cstring>
#include <sys/auxv.h>
#include <unistd.h>

namespace {
char g_spin[] = "GOMP_SPINCOUNT=1000";
char g_mark[] = "CURCUMA_SPINCOUNT_SET=1";
char* g_environment[4096];   // no malloc here: the C library is not initialised yet

bool starts(const char* text, const char* name) { return std::strncmp(text, name, std::strlen(name)) == 0; }

void restartWithSpinCount(int, char** argv, char** envp)
{
    if (!argv || !argv[0] || !envp || getauxval(AT_BASE) == 0 || getauxval(AT_SECURE) != 0) return;   // AT_BASE 0: started through ld.so
    int n = 0;
    for (; envp[n]; ++n) {
        if (n + 3 >= 4096 || starts(envp[n], "GOMP_SPINCOUNT=") || starts(envp[n], "OMP_WAIT_POLICY=") || starts(envp[n], "CURCUMA_SPINCOUNT_SET=")) return;
        g_environment[n] = envp[n];
    }
    g_environment[n++] = g_spin;
    g_environment[n++] = g_mark;
    g_environment[n] = nullptr;
    execve("/proc/self/exe", argv, g_environment);   // returns only if it fails: then the default of libgomp stays
}

__attribute__((section(".preinit_array"), used)) void (*const g_restart)(int, char**, char**) = restartWithSpinCount;

/// Programs that curcuma starts (ORCA, xtb) get the environment of the user.
const bool g_cleaned = [] {
    if (std::getenv("CURCUMA_SPINCOUNT_SET")) {
        unsetenv("CURCUMA_SPINCOUNT_SET");
        unsetenv("GOMP_SPINCOUNT");
    }
    return true;
}();
} // namespace
#endif
