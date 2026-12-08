/*
 * setenv/unsetenv for the unit tests on Windows (MinGW and MSVC have only _putenv_s).
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated (Dec 2026).
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

#pragma once

#include <cstdlib>

#ifdef _WIN32
/// POSIX setenv on Windows; `overwrite` is honoured like POSIX does.
inline int setenv(const char* name, const char* value, int overwrite)
{
    if (!overwrite && std::getenv(name))
        return 0;
    return _putenv_s(name, value);
}

/// POSIX unsetenv on Windows: an empty value removes the variable.
inline int unsetenv(const char* name)
{
    return _putenv_s(name, "");
}
#endif
