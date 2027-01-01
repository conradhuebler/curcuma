/*
 * <FP64 SCF iterations by rotation of the FP32 orbitals (XTB::refineStep), native GFN1/GFN2 on the CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Energy, gradient, HOMO and LUMO against the same SCF with an eigensolve in every iteration, also when every rotation is refused; three equal
 * runs with four threads must be bitwise equal. Two geometries with the same object. Without AVX-512 products both sides are the LAPACK path.
 *
 * Charge and unpaired electrons (default 0 0): with fractional occupations some orbitals next to the gap are solved exactly in every step.
 *
 * With "spin": spin polarisation, both Fock matrices by the eigensolve in parts (XTB::splitSpinSolve) against LAPACK, and the gradient of the
 * former against central differences of its energy.
 *
 *   test_xtb_fp64_refine <gfn1|gfn2> <file.xyz> [charge] [unpaired electrons] [spin]
 *
 * Claude Generated (Dec 2026). GPL-3.0.
 */

#include "src/core/elements.h"
#include "src/core/energy_calculators/qm_methods/xtb_native.h"

#include "src/core/energy_calculators/qm_methods/avx512_product.h"
#include "src/core/energy_calculators/qm_methods/symmetric_eigensolver.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

using curcuma::xtb::MethodType;
using curcuma::xtb::XTB;

namespace {
// Claude Generated (Jan 1, 2027): the rotation steps run in the split solver (eig::SymmetricSolver), which exists only with BLAS and the
// AVX-512 kernels (CURCUMA_SYMMETRIC_EIGENSOLVER); without it refineSteps() is 0 by construction, so "steps > 0" cannot be demanded.
constexpr bool solverBuilt()
{
#ifdef CURCUMA_SYMMETRIC_EIGENSOLVER
    return true;
#else
    return false;
#endif
}
struct Result { double e[2], homo[2], lumo[2]; Eigen::MatrixXd g[2]; int steps = 0; };
}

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
    const double charge = argc > 3 ? std::atof(argv[3]) : 0.0;
    const int unpaired = argc > 4 ? std::atoi(argv[4]) : 0;
    const auto run = [&](double angle, double threshold) {
        XTB m(std::string(argv[1]) == "gfn1" ? MethodType::GFN1 : MethodType::GFN2);
        m.setScfThreshold(threshold);
        m.setFp32ThresholdCpu(1.0e-4);
        m.setRefineMaxAngle(angle);
        m.setIntraThreads(4);
        Result r;
        if (!m.InitialiseMolecule(Z.data(), x.data(), nat, charge, unpaired)) { r.steps = -1; return r; }
        for (int g = 0; g < 2; ++g) {
            if (g > 0) {
                Matrix geom(nat, 3);
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) geom(i, k) = x[3 * i + k] + 0.02 * std::sin(1.7 * i + 2.3 * k);
                if (!m.UpdateMolecule(geom)) { r.steps = -1; return r; }
            }
            r.e[g] = m.Calculation(true);
            r.g[g] = m.Gradient();
            r.steps += m.refineSteps();
            r.homo[g] = m.getHOMOEnergy();
            r.lumo[g] = m.getLUMOEnergy();
        }
        return r;
    };
    if (argc > 5 && std::string(argv[5]) == "spin") {
        Result r[2];
        bool ok = true;
        for (int parts = 0; parts < 2; ++parts) {
            XTB m(std::string(argv[1]) == "gfn1" ? MethodType::GFN1 : MethodType::GFN2);
            m.setScfThreshold(1.0e-10);
            m.setFp32ThresholdCpu(1.0e-4);
            m.setSpinPolarization(true, 1.0);
            m.setIntraThreads(4);
            if (parts == 0) m.setPseudoDiagCpu(true, 0.0, 0, 0);   // no eigensolve in parts with this option, and no other effect here
            if (!m.InitialiseMolecule(Z.data(), x.data(), nat, charge, unpaired)) return 1;
            Matrix geom(nat, 3);
            for (int g = 0; g < 2; ++g) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) geom(i, k) = x[3 * i + k] + (g > 0 ? 0.02 * std::sin(1.7 * i + 2.3 * k) : 0.0);
                if (g > 0 && !m.UpdateMolecule(geom)) return 1;
                r[parts].e[g] = m.Calculation(true);
                r[parts].g[g] = m.Gradient();
                r[parts].steps += m.refineSteps();
                r[parts].homo[g] = m.getHOMOEnergy();
                r[parts].lumo[g] = m.getLUMOEnergy();
            }
            if (parts == 0) continue;
            const double h = 0.0025;   // error of the differences at one atom (GFN1, triplet): 5.6e-6 at 0.005, 16 times less at half the step
            double worst = 0.0;
            for (int q = 0; q < 6; ++q) {
                const int i = (q * nat) / 6, k = q % 3;
                double e[4];
                for (int s = 0; s < 4; ++s) {
                    Matrix moved = geom;
                    moved(i, k) += h * (s < 2 ? s - 2 : s - 1);
                    if (!m.UpdateMolecule(moved)) return 1;
                    e[s] = m.Calculation(false);
                }
                worst = std::max(worst, std::abs((e[0] - 8.0 * e[1] + 8.0 * e[2] - e[3]) / (12.0 * h) - r[1].g[1](i, k)));
            }
            std::printf("%s spin polarisation: gradient against differences %.1e Eh/A\n", argv[1], worst);
            ok = ok && worst < 1.0e-6;
        }
        for (int g = 0; g < 2; ++g) {
            const double de = std::abs(r[0].e[g] - r[1].e[g]), dg = (r[0].g[g] - r[1].g[g]).cwiseAbs().maxCoeff();
            const double dl = std::max(std::abs(r[0].homo[g] - r[1].homo[g]), std::abs(r[0].lumo[g] - r[1].lumo[g]));
            std::printf("%s spin polarisation, geometry %d: dE %.1e Eh, gradient %.1e Eh/A, HOMO and LUMO %.1e Eh\n", argv[1], g, de, dg, dl);
            ok = ok && de < 1.0e-8 && dg < 5.0e-9 && dl < 1.0e-7;
        }
        std::printf("%s spin polarisation: %d rotation steps\n", argv[1], r[1].steps);
        if (solverBuilt() && curcuma::avx512::available<double>()) ok = ok && r[1].steps > 0;
        return ok ? 0 : 1;
    }
    const Result full = run(0.0, 1.0e-10);
    bool ok = full.steps == 0;
    for (const double angle : { 0.02, 1.0e-12 }) {
        const Result r = run(angle, 1.0e-10);
        if (r.steps < 0) return 1;
        for (int g = 0; g < 2; ++g) {
            const double de = std::abs(r.e[g] - full.e[g]), dg = (r.g[g] - full.g[g]).cwiseAbs().maxCoeff();
            const double dl = std::max(std::abs(r.homo[g] - full.homo[g]), std::abs(r.lumo[g] - full.lumo[g]));
            std::printf("%s largest angle %.0e, geometry %d: %d rotation steps so far, dE %.1e Eh, gradient %.1e Eh/A, HOMO and LUMO %.1e Eh\n", argv[1], angle, g, r.steps, de, dg, dl);
            ok = ok && de < 1.0e-8 && dg < 5.0e-9 && dl < 1.0e-7;
        }
        if (angle > 0.01 && solverBuilt() && curcuma::avx512::available<double>()) ok = ok && r.steps > 0;
    }
    const Result a = run(0.02, 2.0e-5);
    for (int k = 0; k < 2; ++k) {
        const Result b = run(0.02, 2.0e-5);
        for (int g = 0; g < 2; ++g) {
            const bool same = a.e[g] == b.e[g] && (a.g[g].array() == b.g[g].array()).all();
            if (!same) std::printf("equal runs differ: geometry %d, gradient by %.1e\n", g, (a.g[g] - b.g[g]).cwiseAbs().maxCoeff());
            ok = ok && (same || !solverBuilt());   // bitwise equality is a property of the split solver; without it runs differ by ~1e-15 (thread reduction order)
        }
    }
    return ok ? 0 : 1;
}
