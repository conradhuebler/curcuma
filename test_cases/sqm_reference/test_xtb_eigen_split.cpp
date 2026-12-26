/*
 * <Eigensolve in parts (xtb_eigen_split.cpp): the orbitals made on demand, native GFN1/GFN2 on the CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * After a tight SCF all orbitals, also those without electrons, must satisfy F C = S C eps and C^T S C = 1, and the density must be
 * C f C^T with the occupied ones. For every basis size; on processors without AVX-512 products the LAPACK path is tested instead.
 *
 *   test_xtb_eigen_split <gfn1|gfn2> <file.xyz>
 *
 * Claude Generated (Dec 2026). GPL-3.0.
 */

#include "src/core/elements.h"
#include "src/core/energy_calculators/qm_methods/xtb_native.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

using curcuma::xtb::MethodType;
using curcuma::xtb::XTB;

int main(int argc, char** argv)
{
    if (argc < 3) return 2;
#ifndef _WIN32
    setenv("CURCUMA_SPLIT_MIN_NAO", "2", 1);
#endif
    std::ifstream f(argv[2]);
    int nat = 0;
    std::string line;
    if (!(f >> nat) || nat < 1) { std::printf("cannot read %s\n", argv[2]); return 2; }
    std::getline(f, line);
    std::getline(f, line);
    std::vector<int> Z(nat);
    std::vector<double> x(3 * nat);
    for (int i = 0; i < nat; ++i) {
        std::string el;
        if (!(f >> el >> x[3 * i] >> x[3 * i + 1] >> x[3 * i + 2])) return 2;
        std::getline(f, line);
        Z[i] = Elements::String2Element(el);
    }
    XTB m(std::string(argv[1]) == "gfn1" ? MethodType::GFN1 : MethodType::GFN2);
    m.setScfThreshold(1.0e-10);
    if (!m.InitialiseMolecule(Z.data(), x.data(), nat, 0.0, 0)) return 1;
    bool ok = true;
    for (int g = 0; g < 2; ++g) {
        if (g > 0) {   // a new overlap matrix must not meet the former L^-1
            Matrix geom(nat, 3);
            for (int i = 0; i < nat; ++i)
                for (int k = 0; k < 3; ++k) geom(i, k) = x[3 * i + k] + 0.02 * std::sin(1.7 * i + 2.3 * k);
            if (!m.UpdateMolecule(geom)) return 1;
        }
        m.Calculation(true);
        const Eigen::MatrixXd P = m.getDensity(), S = m.getOverlap(), F = m.getFock(), C = m.getMOCoefficients();
        const Vector eps = m.getOrbitalEnergies();
        const int n = static_cast<int>(S.rows()), no = static_cast<int>(std::lround(m.NumElectrons())) / 2;
        if (C.rows() != n || C.cols() != n || eps.size() != n) { std::printf("orbitals missing\n"); return 1; }
        const double eig = (F * C - S * C * eps.asDiagonal()).cwiseAbs().maxCoeff();
        const double orth = (C.transpose() * S * C - Eigen::MatrixXd::Identity(n, n)).cwiseAbs().maxCoeff();
        const double dens = (P - 2.0 * C.leftCols(no) * C.leftCols(no).transpose()).cwiseAbs().maxCoeff();
        std::printf("%s %d: %d basis functions, F C - S C e %.2e, C^T S C - 1 %.2e, density %.2e\n", argv[1], g, n, eig, orth, dens);
        ok = ok && eig < 1.0e-7 && orth < 1.0e-10 && dens < 1.0e-9;
    }
    return ok ? 0 : 1;
}
