/*
 * <Carried orbitals (-scf_carry_orbitals) against eigensolves, native GFN1/GFN2 on the CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Several geometries, one moved a little against the other. One XTB object carries its orbitals along, a second one solves the
 * eigenvalue problem in every iteration. Tight SCF threshold, so both must reach the same fixed point: energy, gradient and the
 * occupied orbital energies plus the LUMO, C^T S C = 1. The rotation steps must really have been taken.
 *
 *   test_xtb_carry_orbitals <gfn1|gfn2> <file.xyz> [geometries] [dense]
 *
 * Claude Generated (Dec 2026). GPL-3.0.
 */

#include "src/core/elements.h"
#include "src/core/energy_calculators/qm_methods/xtb_native.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

using curcuma::xtb::MethodType;
using curcuma::xtb::XTB;

int main(int argc, char** argv)
{
    if (argc < 3) return 2;
    const std::string name = argv[1];
    const int frames = argc > 3 ? std::atoi(argv[3]) : 5;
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
    const MethodType mt = name == "gfn1" ? MethodType::GFN1 : MethodType::GFN2;
    XTB carry(mt), full(mt);
    carry.setCarryOrbitals(true);
    carry.setCarryMinNao(1);
    if (argc > 4 && std::string(argv[4]) == "dense") carry.setRefineMaxAngle(0.0);   // xtb_orbital_carry.cpp also where xtb_eigen_split.cpp could do it
    for (XTB* m : { &carry, &full }) {
        m->setScfThreshold(1.0e-9);
        m->setWarmStart(true);
        m->setFp32ThresholdCpu(1.0e-4);   // as NativeXtbMethod does; refineCarry() goes on from an SCF that ended on a rotation step
        if (!m->InitialiseMolecule(Z.data(), x.data(), nat, 0.0, 0)) return 1;
    }
    bool ok = true;
    int steps = 0;
    for (int g = 0; g < frames; ++g) {
        if (g > 0) {
            Matrix geom(nat, 3);
            for (int i = 0; i < nat; ++i)
                for (int k = 0; k < 3; ++k) geom(i, k) = x[3 * i + k] + 0.01 * std::sin(1.7 * i + 2.3 * k + 0.9 * g);
            if (!carry.UpdateMolecule(geom) || !full.UpdateMolecule(geom)) return 1;
        }
        const double e = carry.Calculation(true), r = full.Calculation(true);
        steps += carry.carrySteps();
        const double dg = (carry.Gradient() - full.Gradient()).cwiseAbs().maxCoeff();
        const Vector ec = carry.Energies(), ef = full.Energies();
        const int no = static_cast<int>(std::lround(full.NumElectrons())) / 2;
        const double deps = (ec - ef).head(no + 1).cwiseAbs().maxCoeff();
        const Eigen::MatrixXd C = carry.getMOCoefficients(), Cf = full.getMOCoefficients(), S = full.getOverlap();
        const double orth = (C.transpose() * S * C - Eigen::MatrixXd::Identity(C.cols(), C.cols())).cwiseAbs().maxCoeff();
        std::printf("%s %d: iterations %d, %d rotation steps (full %d), dE %.2e, max|dG| %.2e, orbital energies %.2e, C^T S C - 1 %.2e\n",
                    name.c_str(), g, carry.scfIterations(), carry.carrySteps(), full.scfIterations(), e - r, dg, deps, orth);
        ok = ok && std::fabs(e - r) < 2.0e-8 && dg < 1.0e-7 && deps < 2.0e-6 && orth < 5.0e-5
            && (g == 0 || carry.carrySteps() > 0) && carry.scfIterations() <= full.scfIterations() + 3;
    }
    std::printf("%s: %d rotation steps: %s\n", name.c_str(), steps, ok ? "passed" : "FAILED");
    return ok ? 0 : 1;
}
