/*
 * <Wavefunction / SCF state file>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated. See docs/WAVEFUNCTION_IO.md.
 */

#pragma once

#include <string>

#include "json.hpp"

/* The file is one JSON document ("format": "curcuma-wavefunction"). A path ending in .cbor is written and
 * read as CBOR (same document, binary). Method-independent: the blocks inside belong to the method. */
namespace curcuma::wfio {

inline constexpr const char* kFormat = "curcuma-wavefunction";
inline constexpr int kVersion = 1;

/// Write atomically (temporary file + rename). Adds "format" and "version". false: reason in `error`.
bool write(const std::string& path, nlohmann::json doc, std::string& error);

/// Read and check "format" and "version". false: reason in `error`.
bool read(const std::string& path, nlohmann::json& doc, std::string& error);

} // namespace curcuma::wfio
