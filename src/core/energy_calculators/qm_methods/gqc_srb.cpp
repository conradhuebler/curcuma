/*
 * <GQC-Rxn-3c: pairwise short-range basis (1-SRB) correction>, see gqc_srb.h
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated (Dec 2026).
 *
 * This program is free software under GPL-3.0
 */

#include "gqc_srb.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace gqc {

namespace {
constexpr double kAngToBohr = 1.8897261246257702;  // the reference repository's constant (CODATA 2018 is 1.8897261246...)
constexpr double kSsrb = 5171.0 / 523000.0, kEta = 9.0 / 2.0, kGamma = 3.0 / 2.0;

// Pyykkoe and Atsumi single-bond covalent radii (Angstrom), Z = 1..86, as used by the reference repository
// (src/gqc_rxn/datasets.py). They differ from curcuma's CovalentRadius (elements.h) for La and Z = 72..86.
const double kRadiusAng[86] = {
    0.32, 0.46, 1.33, 1.02, 0.85, 0.75, 0.71, 0.63, 0.64, 0.67,  // Z 1-10
    1.55, 1.39, 1.26, 1.16, 1.11, 1.03, 0.99, 0.96, 1.96, 1.71,  // Z 11-20
    1.48, 1.36, 1.34, 1.22, 1.19, 1.16, 1.11, 1.1, 1.12, 1.18,  // Z 21-30
    1.24, 1.21, 1.21, 1.16, 1.14, 1.17, 2.1, 1.85, 1.63, 1.54,  // Z 31-40
    1.47, 1.38, 1.28, 1.25, 1.25, 1.2, 1.28, 1.36, 1.42, 1.4,  // Z 41-50
    1.4, 1.36, 1.33, 1.31, 2.32, 1.96, 1.8, 1.63, 1.76, 1.74,  // Z 51-60
    1.73, 1.72, 1.68, 1.69, 1.68, 1.67, 1.66, 1.65, 1.64, 1.7,  // Z 61-70
    1.62, 1.52, 1.46, 1.37, 1.31, 1.29, 1.22, 1.23, 1.24, 1.33,  // Z 71-80
    1.44, 1.44, 1.51, 1.45, 1.47, 1.42,  // Z 81-86
};
}  // namespace

double srbValenceCount(int z)
{
    if (z < 1 || z > 86) throw std::invalid_argument("SRB valence count: Z = " + std::to_string(z) + " outside 1..86");
    if (z <= 2) return z;
    if (z <= 10) return z - 2;
    if (z <= 18) return z - 10;
    if (z <= 30) return z - 18;
    if (z <= 36) return z - 28;
    if (z <= 48) return z - 36;
    if (z <= 54) return z - 46;
    if (z <= 56) return z - 54;
    if (z <= 71) return 3.0;
    if (z <= 80) return z - 68;
    return z - 78;
}

double srbEnergyGradient(const std::vector<int>& z, const Matrix& pos, Matrix* grad)
{
    const int n = (int)z.size();
    if (grad) *grad = Matrix::Zero(n, 3);
    double energy = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            const double dx = pos(i, 0) - pos(j, 0), dy = pos(i, 1) - pos(j, 1), dz = pos(i, 2) - pos(j, 2);
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r < 1.0e-12) continue;
            const double r0 = (kRadiusAng[z[i] - 1] + kRadiusAng[z[j] - 1]) * kAngToBohr;
            const double u = r / r0;
            const double e = -kSsrb * srbValenceCount(z[i]) * srbValenceCount(z[j]) * std::exp(-kEta * std::pow(u, kGamma));
            energy += e;
            if (grad) {
                const double de_dr = -e * kEta * kGamma * std::pow(u, kGamma - 1.0) / r0;
                const double f = de_dr / r;  // dE/dR_i = (de/dr) (R_i - R_j) / r
                (*grad)(i, 0) += f * dx; (*grad)(i, 1) += f * dy; (*grad)(i, 2) += f * dz;
                (*grad)(j, 0) -= f * dx; (*grad)(j, 1) -= f * dy; (*grad)(j, 2) -= f * dz;
            }
        }
    return energy;
}

}  // namespace gqc
