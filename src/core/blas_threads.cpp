/*
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Windows half of the BLAS thread-count lookup in blas_threads.h (Claude Generated, Dec 2026).
 * Linux and macOS resolve the symbols inline with dlsym; Windows has no global symbol namespace,
 * so the loaded OpenBLAS DLL is asked by name. Empty on other platforms.
 */

#include "blas_threads.h"

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

void* curcuma::detail::findWindowsBlasSymbol(const char* symbol)
{
    static const char* const modules[] = { "libopenblas.dll", "openblas.dll", "libopenblas64_.dll" };
    for (const char* module : modules) {
        if (HMODULE handle = GetModuleHandleA(module)) {
            if (FARPROC address = GetProcAddress(handle, symbol))
                return reinterpret_cast<void*>(address);
        }
    }
    return nullptr;
}
#endif
