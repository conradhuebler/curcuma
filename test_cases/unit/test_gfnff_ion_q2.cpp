/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * rev-gfnff opt-in investigation tool gfnff.ion_q2_k (ion-pair contact term) - Claude Generated (Nov 12, 2026).
 * docs/REV_GFNFF_ANION_HB.md section 8.
 *
 * Systems (built here, not minima): NH4+ ... Cl- contact pair plus a distant water (cluster), the same in a cubic cell
 * of 44 Bohr with the pair across the cell boundary, and two NH4+ Cl- pairs in that cell (four +- group pairs incl. cross pairs). charge_groups ionpairs gives Q = +-1.
 * (a) k = 0 against no key: total energy and gradient bitwise equal.
 * (b) energy identity: ionq2 = -k sum_{+- pairs} |Q_A Q_B| sum_ij g(r_ij) from an independent loop in this file
 *     (relative 1e-12), linear and saturated form; E_tot(on) - E_tot(off) = ionq2 (relative 1e-13); EEQ charges bitwise.
 * (c) FD of the total gradient (h = 1e-4, 2e-4 A, Richardson) <= 1e-6 max(max|g|, 1e-3) Eh/A, linear and saturated.
 * (d) virial (cell): trace of the ionq2 virial against an isotropic-strain FD of the term energy (relative 1e-6).
 * (e) a neutral water pair: ionq2 == 0, energy and gradient bitwise equal to k = 0.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using json = nlohmann::json;

static int g_failures = 0;
static void check(bool ok, const std::string& what, double value, double limit)
{
    std::printf("  [%s] %-90s %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", what.c_str(), value, limit);
    if (!ok)
        ++g_failures;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;
static const double kK = 20.0;  // kcal/mol/e^2, large on purpose so that the term dominates the FD signal

static void addAtom(Mol& m, int Z, const Eigen::Vector3d& x)
{
    const int n = static_cast<int>(m.m_geometry.rows());
    m.m_geometry.conservativeResize(n + 1, 3);
    m.m_geometry.row(n) = x.transpose();
    m.m_atoms.push_back(Z);
}

/// NH4+ at o (one N-H along +x), Cl- on that axis at r(N...Cl) = d
static void addIonPair(Mol& m, const Eigen::Vector3d& o, double d)
{
    const double rNH = 1.03;
    addAtom(m, 7, o);
    const Eigen::Vector3d t[4] = { { 1, 1, 1 }, { 1, -1, -1 }, { -1, 1, -1 }, { -1, -1, 1 } };
    const Eigen::Vector3d ax = t[0].normalized();
    for (const auto& v : t)
        addAtom(m, 1, o + rNH * v.normalized());
    addAtom(m, 17, o + d * ax);
}

static void addWater(Mol& m, const Eigen::Vector3d& o)
{
    addAtom(m, 8, o);
    addAtom(m, 1, o + Eigen::Vector3d(0.757, 0.586, 0.0));
    addAtom(m, 1, o + Eigen::Vector3d(-0.757, 0.586, 0.0));
}

static Mol finish(Mol m, double L)
{
    m.m_number_atoms = static_cast<int>(m.m_geometry.rows());
    m.m_charge = 0;
    m.m_has_pbc = (L > 0.0);
    if (L > 0.0) {
        Eigen::Matrix3d c = Eigen::Matrix3d::Zero();
        c(0, 0) = c(1, 1) = c(2, 2) = L;
        m.m_unit_cell = c;
        // shift by -4 A and wrap into [0, L): the first ion pair straddles the cell boundary, so the minimum image is exercised
        for (int i = 0; i < m.m_number_atoms; ++i)
            for (int k = 0; k < 3; ++k)
                m.m_geometry(i, k) = m.m_geometry(i, k) - 4.0 - L * std::floor((m.m_geometry(i, k) - 4.0) / L);
    }
    return m;
}

static Mol pairCluster(double L)
{
    Mol m;
    m.m_geometry = Geometry(0, 3);
    addIonPair(m, Eigen::Vector3d(4.0, 4.0, 4.0), 3.15);
    addWater(m, Eigen::Vector3d(4.0, 4.0, 10.5));
    return finish(m, L);
}

static Mol twoPairs(double L)
{
    Mol m;
    m.m_geometry = Geometry(0, 3);
    addIonPair(m, Eigen::Vector3d(3.0, 3.0, 3.0), 3.15);
    addIonPair(m, Eigen::Vector3d(3.5, 8.6, 4.2), 3.3);
    return finish(m, L);
}

static Mol waterPair()
{
    Mol m;
    m.m_geometry = Geometry(0, 3);
    addWater(m, Eigen::Vector3d(0, 0, 0));
    addWater(m, Eigen::Vector3d(0.3, 2.9, 0.4));
    return finish(m, 0.0);
}

static json config(double k, double sat, bool cell, bool ionpairs = true)
{
    json c = json::object();
    c["verbosity"] = 0;
    c["threads"] = 1;
    c["cache_topology"] = false;
    if (ionpairs)
        c["charge_groups"] = "ionpairs";
    if (k != 0.0)
        c["ion_q2_k"] = k;
    if (sat != 0.0)
        c["ion_q2_sat"] = sat;
    if (cell) {
        c["eeq_ewald_tol"] = 1e-14;
        c["ewald_tolerance"] = 1e-14;
        c["ewald_alpha"] = 0.32;
        c["ewald_r_cut"] = 19.0;
        c["dispersion_cutoff_bohr"] = 20.0;
    }
    return c;
}

struct Res {
    bool ok = false;
    double e = 0, eq2 = 0;
    Matrix g;  // Eh/Bohr
    Vector q;
    Eigen::Matrix3d xi = Eigen::Matrix3d::Zero();
};

static Res eval(const Mol& m, const json& cfg, bool gradient, bool virial = false)
{
    Res r;
    try {
        GFNFF ff(cfg);
        if (virial)
            ff.setWantVirial(true);
        if (!ff.InitialiseMolecule(m))
            return r;
        r.e = ff.Calculation(gradient || virial);
        r.eq2 = ff.IonQ2Energy();
        if ((gradient || virial) && ff.getWorkspace())
            r.g = ff.getWorkspace()->gradient();
        r.q = ff.Charges();
        if (virial && ff.virialComponents())
            r.xi = ff.virialComponents()->ionq2;
        r.ok = true;
    } catch (const std::exception& e) {
        std::printf("  eval threw: %s\n", e.what());
    }
    return r;
}

/// Independent loop: ions are NH4 (N + its 4 H, cation) and Cl (anion); all (cation, anion) pairs, minimum image in L
static double independent(const Mol& m, double k, double sat, double L)
{
    std::vector<std::vector<int>> cat, an;
    for (int i = 0; i < m.m_number_atoms; ++i) {
        if (m.m_atoms[i] == 7)
            cat.push_back({ i, i + 1, i + 2, i + 3, i + 4 });
        if (m.m_atoms[i] == 17)
            an.push_back({ i });
    }
    double E = 0.0;
    for (const auto& A : cat)
        for (const auto& B : an) {
            double N = 0.0;
            for (int i : A)
                for (int j : B) {
                    Eigen::Vector3d d = (m.m_geometry.row(i) - m.m_geometry.row(j)).transpose();
                    if (L > 0.0)
                        for (int c = 0; c < 3; ++c)
                            d[c] -= L * std::rint(d[c] / L);
                    const double r = d.norm() * A2B;
                    const double r0 = 1.78 * (4.0 / 3.0) * (GFNFFParameters::covalent_rad_d3[m.m_atoms[i] - 1] + GFNFFParameters::covalent_rad_d3[m.m_atoms[j] - 1]);
                    N += 0.5 * (1.0 + std::erf(-7.5 * (r - r0) / r0));
                }
            E += -k * 1.0 * (sat > 0.0 ? sat * (1.0 - std::exp(-N / sat)) : N);
        }
    return E / CurcumaUnit::Energy::HARTREE_TO_KCALMOL;
}

static Mol strained(const Mol& m, double eps)
{
    Mol s = m;
    s.m_geometry *= (1.0 + eps);
    s.m_unit_cell *= (1.0 + eps);
    return s;
}

static void testSystem(const char* label, const Mol& m, double sat)
{
    const bool cell = m.m_has_pbc;
    const double L = cell ? m.m_unit_cell(0, 0) : 0.0;
    std::printf("%s (%d atoms%s), sat %.1f\n", label, m.m_number_atoms, cell ? ", cell" : "", sat);
    const Res ref = eval(m, config(0.0, 0.0, cell), true);
    json cfg0 = config(0.0, 0.0, cell);
    cfg0["ion_q2_k"] = 0.0;
    const Res zero = eval(m, cfg0, true);
    const Res on = eval(m, config(kK, sat, cell), true);
    if (!ref.ok || !zero.ok || !on.ok) {
        check(false, "instances", 0, 0);
        return;
    }
    check(ref.e == zero.e && (ref.g - zero.g).cwiseAbs().maxCoeff() == 0.0, std::string(label) + ": (a) k = 0 == no key, energy and gradient bitwise", std::abs(ref.e - zero.e), 0.0);
    const double ind = independent(m, kK, sat, L);
    std::printf("  ionq2 %.12e Eh (%.4f kcal/mol), independent %.12e Eh\n", on.eq2, on.eq2 * CurcumaUnit::Energy::HARTREE_TO_KCALMOL, ind);
    check(on.eq2 != 0.0 && std::abs(on.eq2 - ind) <= 1e-12 * std::abs(ind), std::string(label) + ": (b) ionq2 = independent loop (relative)", std::abs(on.eq2 - ind) / std::max(std::abs(ind), 1e-300), 1e-12);
    check(std::abs((on.e - ref.e) - on.eq2) <= 1e-13 * std::abs(ref.e), std::string(label) + ": (b) E_tot(on) - E_tot(off) = ionq2 (relative to E_tot)", std::abs((on.e - ref.e) - on.eq2) / std::abs(ref.e), 1e-13);
    check((on.q - ref.q).cwiseAbs().maxCoeff() == 0.0, std::string(label) + ": (b) EEQ charges bitwise unchanged", (on.q - ref.q).cwiseAbs().maxCoeff(), 0.0);
    // (c) FD of the total gradient
    const json cfg = config(kK, sat, cell);
    const double h = 1e-4;
    double gmax = 0.0, err = 0.0;
    for (int i = 0; i < m.m_number_atoms; ++i)
        for (int c = 0; c < 3; ++c) {
            double e[4];
            const double st[4] = { -2 * h, -h, h, 2 * h };
            for (int s = 0; s < 4; ++s) {
                Mol d = m;
                d.m_geometry(i, c) += st[s];
                e[s] = eval(d, cfg, false).e;
            }
            const double f1 = (e[2] - e[1]) / (2 * h), f2 = (e[3] - e[0]) / (4 * h), rich = (4 * f1 - f2) / 3;
            gmax = std::max(gmax, std::abs(rich));
            err = std::max(err, std::abs(on.g(i, c) * A2B - rich));
        }
    std::printf("  FD: max|g| %.4e Eh/A, max|g_an - FD_Richardson| %.3e Eh/A\n", gmax, err);
    check(err <= 1e-6 * std::max(gmax, 1e-3), std::string(label) + ": (c) FD gate of the total gradient with the term on", err, 1e-6 * std::max(gmax, 1e-3));
    if (cell) {
        const Res v = eval(m, cfg, true, true);
        double ev[4];
        const double eps[4] = { -2e-5, -1e-5, 1e-5, 2e-5 };
        for (int s = 0; s < 4; ++s)
            ev[s] = eval(strained(m, eps[s]), cfg, false).eq2;
        const double fd = -(ev[2] - ev[1]) / 2e-5, fd2 = -(ev[3] - ev[0]) / 4e-5, rich = (4 * fd - fd2) / 3;
        std::printf("  virial ionq2: Xi_an %.9e FD %.9e Richardson %.9e Eh\n", v.xi.trace(), fd, rich);
        check(std::abs(v.xi.trace() - rich) <= 1e-6 * std::max(std::abs(rich), 1e-6), std::string(label) + ": (d) FD gate of the term virial (cell)", std::abs(v.xi.trace() - rich) / std::max(std::abs(rich), 1e-6), 1e-6);
    }
}

int main()
{
    CurcumaLogger::set_verbosity(0);
    testSystem("NH4+ Cl- + H2O, cluster", pairCluster(0.0), 0.0);
    testSystem("NH4+ Cl- + H2O, cluster", pairCluster(0.0), 1.0);
    testSystem("NH4+ Cl- + H2O, cell 23.3 A (44 Bohr)", pairCluster(44.0 / A2B), 0.0);
    testSystem("2 x NH4+ Cl-, cell 23.3 A (44 Bohr)", twoPairs(44.0 / A2B), 1.0);
    {
        std::printf("(e) neutral water pair\n");
        const Mol w = waterPair();
        const Res a = eval(w, config(0.0, 0.0, false, false), true);
        const Res b = eval(w, config(kK, 0.0, false, false), true);
        check(a.ok && b.ok && b.eq2 == 0.0 && a.e == b.e && (a.g - b.g).cwiseAbs().maxCoeff() == 0.0, "water pair: ionq2 == 0, energy and gradient bitwise", std::abs(a.e - b.e), 0.0);
    }
    std::printf("%s: %d failure(s)\n", g_failures ? "FAILED" : "PASSED", g_failures);
    return g_failures ? 1 : 0;
}
