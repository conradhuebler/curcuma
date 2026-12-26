/*
 * Periodic Gamma-point integrals of the native QM engine (qm_periodic.cpp, QM_PERIODIC P2): kernel checks.
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * (1) vacuum kernels: qmpbc::vacuumBlocks (own Hermite/Boys code, no images, full 1/r) against qmint::buildOverlap /
 *     buildKinetic / buildNuclearAttraction and qmri::coulombMetric, water def2-SVP cartesian + JKFIT aux;
 * (2) Ewald E_nn and Madelung constant of water in an 8 A cubic cell against PySCF 2.14 (cell.energy_nuc(),
 *     tools.pbc.madelung; PySCF converts Angstrom with BOHR = 0.52917721092, curcuma with CODATA 2018, 2e-11 relative);
 * (3) omega independence: S, T, V, (P|Q), (P|ij) for omega 0.3, 0.5, 1.0 agree (the Ewald split is exact);
 * (4) precision 1e-14 vs 1e-16 and 1 vs 4 threads (bitwise).
 *
 * Claude Generated (Nov 2026). AI-generated, machine-tested. GPL-3.0.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/qm_methods/qm_basis_embedded.h"
#include "src/core/energy_calculators/qm_methods/qm_engine.h"
#include "src/core/energy_calculators/qm_methods/qm_integrals.hpp"
#include "src/core/energy_calculators/qm_methods/qm_periodic.h"
#include "src/core/energy_calculators/qm_methods/qm_ri.h"
#include "src/core/units.h"

#include <cmath>
#include <cstdio>

static Mol water()
{
    Mol m;
    m.m_number_atoms = 3;
    m.m_atoms = { 8, 1, 1 };
    m.m_geometry = Matrix(3, 3);
    m.m_geometry << 0.0, 0.0, 0.0, 0.757, 0.586, 0.0, -0.757, 0.586, 0.0;
    m.m_charge = 0;
    m.m_spin = 0;
    return m;
}

static double maxDiff(const Matrix& a, const Matrix& b) { return (a - b).cwiseAbs().maxCoeff(); }

int main()
{
    CurcumaLogger::set_verbosity(0);
    bool ok = true;
    auto report = [&](const char* what, double d, double tol) {
        const bool good = d <= tol;
        std::printf("%-58s max|d| = %.3e  (tol %.0e)  %s\n", what, d, tol, good ? "ok" : "FAIL");
        ok &= good;
    };
    const Mol mol = water();
    Matrix pos(3, 3);
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = CurcumaUnit::Length::angstrom_to_bohr(mol.m_geometry(i, k));

    // (1) vacuum kernels, cartesian
    {
        QMEngine eng(QMFunctional::HF, json{ { "basis", "def2-SVP" }, { "cartesian_d", true } });
        eng.QMInterface::InitialiseMolecule(mol);
        const auto& basis = eng.gtoBasis();
        const auto aux = qmri::auxiliaryShells(qmri::parseTurbomoleBasis(qmri::resolveAuxBasisFile("auto", "jk")), mol.m_atoms, pos);
        Matrix S, T, V, j2c, j3c;
        qmpbc::vacuumBlocks(basis, aux, mol.m_atoms, pos, S, T, V, j2c, j3c);
        report("(1) S vs qmint::buildOverlap", maxDiff(S, qmint::buildOverlap(basis)), 1e-13);
        report("(1) T vs qmint::buildKinetic", maxDiff(T, qmint::buildKinetic(basis)), 1e-11);
        report("(1) V vs qmint::buildNuclearAttraction", maxDiff(V, qmint::buildNuclearAttraction(basis, mol.m_atoms, pos)), 1e-11);
        report("(1) (P|Q) vs qmri::coulombMetric", maxDiff(j2c, qmri::coulombMetric(aux, false)), 1e-11);
        // (ij|P) symmetric in i, j
        const int n = (int)S.rows();
        double asym = 0.0;
        for (int P = 0; P < j3c.rows(); ++P)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < i; ++j) asym = std::max(asym, std::abs(j3c(P, (Eigen::Index)i * n + j) - j3c(P, (Eigen::Index)j * n + i)));
        report("(1) (P|ij) - (P|ji)", asym, 1e-12);
    }

    // (2) Ewald and Madelung, cubic 8 A
    qmpbc::Cell cell;
    for (int k = 0; k < 3; ++k) cell.L[k] = 8.0 * CurcumaUnit::Length::ANGSTROM_TO_BOHR;
    report("(2) E_nn Ewald vs PySCF cell.energy_nuc() -0.15319402794620363",
           std::abs(qmpbc::ewaldEnergy({ 8.0, 1.0, 1.0 }, pos, cell, 1e-14) - (-0.15319402794620363)), 1e-9);
    report("(2) Madelung vs PySCF tools.pbc.madelung 0.18767914584273715",
           std::abs(qmpbc::madelungConstant(cell, 1e-14) - 0.18767914584273715), 1e-9);

    // (3)/(4) periodic system, spherical
    QMEngine eng(QMFunctional::HF, json{ { "basis", "def2-SVP" } });
    eng.QMInterface::InitialiseMolecule(mol);
    const auto& basis = eng.gtoBasis();
    const Matrix Q = eng.sphericalTransform();
    const auto aux = qmri::auxiliaryShells(qmri::parseTurbomoleBasis(qmri::resolveAuxBasisFile("auto", "jk")), mol.m_atoms, pos);
    auto build = [&](double omega, double prec, int threads) {
        qmpbc::Options o;
        o.omega = omega;
        o.precision = prec;
        o.threads = threads;
        qmpbc::System s;
        std::string why;
        if (!qmpbc::buildSystem(basis, Q, aux, true, mol.m_atoms, pos, cell, o, s, why, true)) {
            std::printf("buildSystem failed: %s\n", why.c_str());
            ok = false;
        }
        return s;
    };
    const qmpbc::System s5 = build(0.5, 1e-14, 4);
    for (double om : { 0.3, 1.0 }) {
        const qmpbc::System so = build(om, 1e-14, 4);
        char buf[128];
        std::snprintf(buf, sizeof buf, "(3) omega %.1f vs 0.5: V", om);
        report(buf, maxDiff(so.V, s5.V), 1e-10);
        std::snprintf(buf, sizeof buf, "(3) omega %.1f vs 0.5: (P|Q)", om);
        report(buf, maxDiff(so.j2c, s5.j2c), 1e-10);
        std::snprintf(buf, sizeof buf, "(3) omega %.1f vs 0.5: (P|ij)", om);
        report(buf, maxDiff(so.j3c, s5.j3c), 1e-10);
    }
    const qmpbc::System sp = build(0.5, 1e-16, 4);
    report("(4) precision 1e-16 vs 1e-14: S", maxDiff(sp.S, s5.S), 1e-13);
    report("(4) precision 1e-16 vs 1e-14: (P|ij)", maxDiff(sp.j3c, s5.j3c), 1e-11);
    const qmpbc::System s1 = build(0.5, 1e-14, 1);
    report("(4) 1 vs 4 threads: S, V, B bitwise",
           std::max({ maxDiff(s1.S, s5.S), maxDiff(s1.V, s5.V), maxDiff(s1.B, s5.B) }), 0.0);
    std::printf("%s\n", ok ? "ALL OK" : "FAILED");
    return ok ? 0 : 1;
}
