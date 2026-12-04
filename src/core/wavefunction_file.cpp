/*
 * <Wavefunction / SCF state file>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated. See docs/WAVEFUNCTION_IO.md.
 */

#include "wavefunction_file.h"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <vector>

namespace curcuma::wfio {

namespace {
bool isCbor(const std::string& path) { return std::filesystem::path(path).extension() == ".cbor"; }
}

bool write(const std::string& path, nlohmann::json doc, std::string& error)
{
    doc["format"] = kFormat;
    doc["version"] = kVersion;
    const std::string tmp = path + ".tmp";
    try {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        if (!out) { error = "cannot open " + tmp; return false; }
        if (isCbor(path)) {
            const std::vector<std::uint8_t> bytes = nlohmann::json::to_cbor(doc);
            out.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        } else {
            out << doc.dump() << '\n';
        }
        out.close();
        if (!out) { error = "write to " + tmp + " failed"; return false; }
        std::filesystem::rename(tmp, path);
    } catch (const std::exception& e) {
        error = e.what();
        return false;
    }
    return true;
}

bool read(const std::string& path, nlohmann::json& doc, std::string& error)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) { error = "cannot open " + path; return false; }
    try {
        doc = isCbor(path) ? nlohmann::json::from_cbor(in) : nlohmann::json::parse(in);
        if (doc.value("format", std::string()) != kFormat) { error = path + " is not a curcuma wavefunction file"; return false; }
        if (doc.value("version", 0) != kVersion) { error = path + ": unsupported format version"; return false; }
    } catch (const std::exception& e) {
        error = path + ": " + e.what();
        return false;
    }
    return true;
}

} // namespace curcuma::wfio
