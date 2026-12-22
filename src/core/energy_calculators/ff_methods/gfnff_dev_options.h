/*
 * <Developer options of GFN-FF, given as -gfnff.dev_* command line parameters.>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Replaces the CURCUMA_* environment variables of the GFN-FF code (CPU, CUDA, ROCm).
 */

#pragma once

#include <string>

#include "json.hpp"

namespace curcuma {
namespace gfnff {

/// Value of a developer option (PARAM name without scope), nullptr when not given. true/false arrive as "1"/"0".
const char* devopt(const char* name);
/// True when the option is given and is neither "0" nor empty.
bool devflag(const char* name);
/// Take over every developer option present in a GFN-FF parameter object. Process-wide, keys that are absent stay as they are.
void loadDevOptions(const nlohmann::json& parameters);
/// Set (value != nullptr) or clear one option; for unit tests.
void setDevOption(const char* name, const char* value);

} // namespace gfnff
} // namespace curcuma
