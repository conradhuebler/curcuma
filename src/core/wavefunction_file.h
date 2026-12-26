/*
 * <Wavefunction / SCF state file>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated. See docs/WAVEFUNCTION_IO.md.
 */

#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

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

/* Helpers shared by the writers of the native methods (xTB, ab-initio QM). Matrices go out as one array per column. */
inline std::vector<double> toStd(const Eigen::VectorXd& v) { return { v.data(), v.data() + v.size() }; }

inline Eigen::VectorXd toEigen(const nlohmann::json& j)
{
    const auto v = j.get<std::vector<double>>();
    return Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(v.size()));
}

template <typename M>
nlohmann::json columns(const M& m)
{
    nlohmann::json out = nlohmann::json::array();
    for (Eigen::Index c = 0; c < m.cols(); ++c) out.push_back(toStd(m.col(c)));
    return out;
}

/// Inverse of columns(); throws std::runtime_error on a wrong shape.
inline Eigen::MatrixXd fromColumns(const nlohmann::json& j, int rows, int cols)
{
    if (static_cast<int>(j.size()) != cols) throw std::runtime_error("wrong number of columns");
    Eigen::MatrixXd m(rows, cols);
    for (int c = 0; c < cols; ++c) {
        const Eigen::VectorXd v = toEigen(j[c]);
        if (v.size() != rows) throw std::runtime_error("wrong column length");
        m.col(c) = v;
    }
    return m;
}

} // namespace curcuma::wfio
