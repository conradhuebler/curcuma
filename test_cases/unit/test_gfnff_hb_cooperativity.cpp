/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * rev-gfnff candidate gfnff.hb_cooperativity / hb_anticooperativity (factor 1 + c S - a T on the donor-bonded H-bond
 * triples) - Claude Generated (Nov 2026). docs/REV_GFNFF_HB_COOPERATIVITY.md.
 *
 * Checks (c = 0.15, a = 0.10 unless stated):
 * (a) c = a = 0 is the reference: every energy term, the per-case split, the EEQ charges and the gradient are bitwise
 *     those of an instance without the keys (dimer, 20-water cluster, cluster in a cell).
 * (b) energy identity against an independent re-implementation of S and T in this file: E_HB(c,a) - E_HB(0) =
 *     hbond_coop = sum_t (c S_t - a T_t) E_t(0) to 1e-12 relative, with E_t(0) from hydrogenBondEnergies() and S_t, T_t
 *     from the triple list, the geometry and the erf count; linear in (c, a) (both doubled); the isolated dimer has
 *     hbond_coop == 0 exactly; the other terms and the charges are bitwise unchanged.
 * (c) central finite difference of the total gradient in Angstrom (h = 1e-4 and 2e-4 A, Richardson):
 *     max |g_an - g_Richardson| <= 1e-6 max(max|g|, 1e-3) Eh/A, error quadratic in h (ratio 3.5-4.5); dimer,
 *     cluster, cluster in a cell; also with hb_scale 1.5 on top.
 * (d) virial: FD gate of the HB term and the model total at c = 0.15 (isotropic strain 1e-5, relative 1e-6, as
 *     pbc_virial) on the sparse 20-water box and the cluster in a cell; the other virial components bitwise unchanged.
 * (e) atom-order invariance: a random permutation of the cluster's atoms gives the same total energy (1e-10 Eh) and
 *     the same hbond_coop at c = 0.15.
 * (f) hb_coop_term (the adjacent-pair term, own component): see the block before main().
 * Structures as test_gfnff_hb_scale.cpp (registry water monomer; rigid placements, not minima).
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"
#include "src/core/energy_calculators/ff_methods/gfnff_parameters.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "test_molecule_registry.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <random>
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
static const double kL = 44.0;  // Bohr
static const double kC = 0.15;
static const double kA = 0.10;

static Mol registryMol(const char* name)
{
    return TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo();
}

static Mol waterUnit()
{
    const Mol dimer = registryMol("H2O_dimer");
    Mol w = dimer;
    w.m_geometry = dimer.m_geometry.topRows(3);
    w.m_atoms.assign(dimer.m_atoms.begin(), dimer.m_atoms.begin() + 3);
    w.m_number_atoms = 3;
    return w;
}

static Mol hbDimer()
{
    const Mol w = waterUnit();
    const Eigen::Vector3d o = w.m_geometry.row(0).transpose();
    const Eigen::Vector3d u = (w.m_geometry.row(1).transpose() - o).normalized();
    const Eigen::Vector3d b = 0.5 * (w.m_geometry.row(1) + w.m_geometry.row(2)).transpose() - o;
    const Eigen::Matrix3d R = Eigen::Quaterniond::FromTwoVectors(b, u).toRotationMatrix();
    Mol d = w;
    d.m_geometry.conservativeResize(6, 3);
    for (int i = 0; i < 3; ++i) {
        d.m_geometry.row(3 + i) = (o + 2.9 * u + R * (w.m_geometry.row(i).transpose() - o)).transpose();
        d.m_atoms.push_back(w.m_atoms[i]);
    }
    d.m_number_atoms = 6;
    d.m_charge = 0;
    return d;
}

static Mol waterPack(int n, double L_ang, unsigned seed, double min_any, bool cell)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const Mol unit = waterUnit();
    Mol m = unit;
    m.m_atoms.clear();
    m.m_geometry = Geometry(0, 3);
    auto mic = [&](Eigen::Vector3d v) {
        if (cell)
            for (int k = 0; k < 3; ++k)
                v[k] -= L_ang * std::rint(v[k] / L_ang);
        return v;
    };
    const Eigen::Vector3d centre = unit.m_geometry.colwise().mean().transpose();
    for (int w = 0; w < n; ++w) {
        for (long tries = 0; tries < 200000; ++tries) {
            Eigen::Vector3d p(u(rng) * L_ang, u(rng) * L_ang, u(rng) * L_ang);
            Eigen::Quaterniond qr(u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5);
            qr.normalize();
            const Eigen::Matrix3d R = qr.toRotationMatrix();
            Geometry x(3, 3);
            for (int i = 0; i < 3; ++i)
                x.row(i) = (p + R * (unit.m_geometry.row(i).transpose() - centre)).transpose();
            bool ok = true;
            for (int a = 0; a < 3 && ok; ++a)
                for (int b = 0; b < m.m_geometry.rows(); ++b)
                    if (mic(x.row(a).transpose() - m.m_geometry.row(b).transpose()).norm() < min_any) {
                        ok = false;
                        break;
                    }
            if (!ok)
                continue;
            const int n0 = static_cast<int>(m.m_geometry.rows());
            m.m_geometry.conservativeResize(n0 + 3, 3);
            m.m_geometry.bottomRows(3) = x;
            for (int i = 0; i < 3; ++i)
                m.m_atoms.push_back(unit.m_atoms[i]);
            break;
        }
    }
    m.m_number_atoms = static_cast<int>(m.m_geometry.rows());
    m.m_charge = 0;
    m.m_has_pbc = cell;
    if (cell) {
        Eigen::Matrix3d c = Eigen::Matrix3d::Zero();
        c(0, 0) = c(1, 1) = c(2, 2) = L_ang;
        m.m_unit_cell = c;
    }
    return m;
}

static json config(double c, bool cell, bool with_key = true, double hb_scale = 1.0)
{
    json cfg = json::object();
    cfg["verbosity"] = 0;
    cfg["threads"] = 1;
    cfg["cache_topology"] = false;
    cfg["hb_update_force_every"] = 1;
    cfg["hb_min_pair_energy_eh"] = 0.0;
    if (with_key) {
        cfg["hb_cooperativity"] = c;
        cfg["hb_anticooperativity"] = c * (kA / kC);  // a scales with c (0 at 0, kA at kC, 2 kA at 2 kC)
    }
    if (hb_scale != 1.0)
        cfg["hb_scale"] = hb_scale;
    if (cell) {
        cfg["eeq_ewald_tol"] = 1e-14;
        cfg["ewald_tolerance"] = 1e-14;
        cfg["ewald_alpha"] = 0.32;
        cfg["ewald_r_cut"] = 19.0;
        cfg["dispersion_cutoff_bohr"] = 20.0;
    }
    return cfg;
}

enum Term { T_BOND, T_ANGLE, T_DIHEDRAL, T_INVERSION, T_STORS, T_DISP, T_REP, T_COULOMB, T_HBOND, T_XBOND, T_BATM, T_TOTAL, NT };
static const char* kTermName[NT] = { "bond", "angle", "dihedral", "inversion", "stors", "dispersion", "repulsion", "coulomb",
    "hbond", "xbond", "batm", "TOTAL" };

struct Eval {
    bool ok = false;
    double e[NT] = {};
    double hb_case[4] = {};
    double hb_coop = 0.0;
    Eigen::Matrix3d xi[NT];
    Matrix gradient;  // Eh/Bohr
    Vector charges;
    std::vector<GFNFFHydrogenBond> triples;
    std::vector<GFNFFHBondEnergy> triple_e;
};

static Eval evaluate(const Mol& m, const json& cfg, bool gradient, bool virial, bool record = false)
{
    Eval r;
    for (auto& x : r.xi)
        x.setZero();
    try {
        GFNFF ff(cfg);
        if (virial)
            ff.setWantVirial(true);
        if (!ff.InitialiseMolecule(m))
            return r;
        if (record)
            ff.setRecordHBondEnergies(true);
        const double e_tot = ff.Calculation(gradient || virial);
        r.e[T_BOND] = ff.BondEnergy();
        r.e[T_ANGLE] = ff.AngleEnergy();
        r.e[T_DIHEDRAL] = ff.DihedralEnergy();
        r.e[T_INVERSION] = ff.InversionEnergy();
        r.e[T_STORS] = ff.STorsEnergy();
        r.e[T_DISP] = ff.DispersionEnergy() + ff.DispersionTailEnergy();
        r.e[T_REP] = ff.BondedRepulsionEnergy() + ff.NonbondedRepulsionEnergy();
        r.e[T_COULOMB] = ff.CoulombEnergy();
        r.e[T_HBOND] = ff.HydrogenBondEnergy();
        r.e[T_XBOND] = ff.HalogenBondEnergy();
        r.e[T_BATM] = ff.BatmEnergy();
        r.e[T_TOTAL] = e_tot;
        if (ff.getWorkspace()) {
            const FFEnergyComponents& ec = ff.getWorkspace()->energyComponents();
            r.hb_case[0] = ec.hbond_case1;
            r.hb_case[1] = ec.hbond_case2;
            r.hb_case[2] = ec.hbond_case3;
            r.hb_case[3] = ec.hbond_case4;
            r.hb_coop = ec.hbond_coop;
            if (gradient || virial)
                r.gradient = ff.getWorkspace()->gradient();
        }
        r.charges = ff.Charges();
        if (record) {
            r.triples = ff.getLastHBonds();
            r.triple_e = ff.hydrogenBondEnergies();
        }
        if (virial && ff.virialComponents()) {
            const FFVirialComponents& v = *ff.virialComponents();
            r.xi[T_BOND] = v.bondTotal();
            r.xi[T_ANGLE] = v.angle;
            r.xi[T_DIHEDRAL] = v.dihedral;
            r.xi[T_INVERSION] = v.inversion;
            r.xi[T_STORS] = v.stors;
            r.xi[T_DISP] = v.dispersionTotal();
            r.xi[T_REP] = v.repulsion;
            r.xi[T_COULOMB] = v.coulombTotal();
            r.xi[T_HBOND] = v.hbond;
            r.xi[T_XBOND] = v.xbond;
            r.xi[T_BATM] = v.batm;
            r.xi[T_TOTAL] = v.total();
        }
        r.ok = true;
    } catch (const std::exception& e) {
        std::printf("  evaluate threw: %s\n", e.what());
    }
    return r;
}

static double maxAbsDiff(const Matrix& a, const Matrix& b)
{
    if (a.rows() != b.rows() || a.cols() != b.cols())
        return 1.0;
    return (a - b).cwiseAbs().maxCoeff();
}

// (a) c = 0 is the reference, bitwise
static void testOffIsReference(const char* label, const Mol& m)
{
    const bool cell = m.m_has_pbc;
    std::printf("(a) c = 0 vs no key: %s (%d atoms%s)\n", label, m.m_number_atoms, cell ? ", cell" : "");
    const Eval ref = evaluate(m, config(0.0, cell, false), true, false);
    const Eval zero = evaluate(m, config(0.0, cell, true), true, false);
    if (!ref.ok || !zero.ok) {
        check(false, "instances", 0, 0);
        return;
    }
    double d = 0.0;
    for (int t = 0; t < NT; ++t)
        d = std::max(d, std::abs(ref.e[t] - zero.e[t]));
    for (int c = 0; c < 4; ++c)
        d = std::max(d, std::abs(ref.hb_case[c] - zero.hb_case[c]));
    check(d == 0.0, std::string(label) + ": every term and the per-case split bitwise equal (max abs, Eh)", d, 0.0);
    check(zero.hb_coop == 0.0, std::string(label) + ": hbond_coop == 0", std::abs(zero.hb_coop), 0.0);
    check(maxAbsDiff(ref.gradient, zero.gradient) == 0.0, std::string(label) + ": gradient bitwise equal (max abs, Eh/Bohr)",
        maxAbsDiff(ref.gradient, zero.gradient), 0.0);
    const double dq = (ref.charges - zero.charges).cwiseAbs().maxCoeff();
    check(dq == 0.0, std::string(label) + ": EEQ charges bitwise equal (max abs, e)", dq, 0.0);
}

/// Independent c S_t - a T_t: erf count over the other donor-bonded triples (HB-CN form); S excludes the same-pair
/// triples, T the triple itself
static double countS(const Mol& m, const std::vector<GFNFFHydrogenBond>& triples, int t, double c = kC, double a = kA)
{
    const auto& hb = triples[t];
    if (hb.case_type < 2)
        return 0.0;
    auto w = [&](const GFNFFHydrogenBond& o) {
        Eigen::Vector3d d = (m.m_geometry.row(o.j) - m.m_geometry.row(o.k)).transpose() * A2B;  // Bohr
        if (m.m_has_pbc) {
            const double L = m.m_unit_cell(0, 0) * A2B;
            for (int k = 0; k < 3; ++k)
                d[k] -= L * std::rint(d[k] / L);
        }
        const double r = d.norm();
        const double rcov = 1.78 * (4.0 / 3.0) * (GFNFFParameters::covalent_rad_d3[m.m_atoms[o.j] - 1] + GFNFFParameters::covalent_rad_d3[m.m_atoms[o.k] - 1]);
        return 0.5 * (1.0 + std::erf(-27.5 * (r - rcov) / rcov));
    };
    double S = 0.0, T = 0.0;
    for (std::size_t u = 0; u < triples.size(); ++u) {
        const auto& o = triples[u];
        if (o.case_type < 2)
            continue;
        if (o.k == hb.i && o.i != hb.k)  // the donor A accepts o
            S += w(o);
        if (o.i == hb.k && o.k != hb.i)  // the acceptor B donates o
            S += w(o);
        if (static_cast<int>(u) == t)
            continue;
        if (o.i == hb.i)  // the donor A donates o (double donor)
            T += w(o);
        if (o.k == hb.k)  // the acceptor B accepts o (double acceptor)
            T += w(o);
    }
    return c * S - a * T;
}

// (b) energy identity, linearity, other terms unchanged
static void testEnergy(const char* label, const Mol& m, bool expect_zero)
{
    const bool cell = m.m_has_pbc;
    std::printf("(b) energy: %s\n", label);
    const Eval e0 = evaluate(m, config(0.0, cell), false, false, true);
    const Eval e1 = evaluate(m, config(kC, cell), false, false, true);
    const Eval e2 = evaluate(m, config(2 * kC, cell), false, false, true);
    if (!e0.ok || !e1.ok || !e2.ok || e0.triple_e.size() != e0.triples.size()) {
        check(false, "instances / triple energies", e0.triple_e.size(), e0.triples.size());
        return;
    }
    double pred = 0.0;
    int n_active = 0;
    for (std::size_t t = 0; t < e0.triples.size(); ++t) {
        const double fm1 = countS(m, e0.triples, static_cast<int>(t));
        if (fm1 != 0.0)
            ++n_active;
        pred += fm1 * e0.triple_e[t].energy;
    }
    std::printf("  %zu triples, %d with S > 0; E_HB(0) %.12e, hbond_coop(c) %.12e, predicted %.12e Eh\n", e0.triples.size(), n_active,
        e0.e[T_HBOND], e1.hb_coop, pred);
    if (expect_zero) {
        check(e1.hb_coop == 0.0 && e1.e[T_HBOND] == e0.e[T_HBOND], std::string(label) + ": isolated dimer unchanged (S = 0), exactly",
            std::abs(e1.hb_coop) + std::abs(e1.e[T_HBOND] - e0.e[T_HBOND]), 0.0);
    } else {
        check(e1.hb_coop != 0.0, std::string(label) + ": hbond_coop != 0", e1.hb_coop, 0.0);
        const double rel = std::abs(e1.hb_coop - pred) / std::abs(pred);
        check(rel <= 1e-12, std::string(label) + ": hbond_coop = sum (c S_t - a T_t) E_t (independent S, T), relative", rel, 1e-12);
    }
    const double d_id = std::abs((e1.e[T_HBOND] - e0.e[T_HBOND]) - e1.hb_coop) / std::max(std::abs(e0.e[T_HBOND]), 1e-300);
    check(d_id <= 1e-12, std::string(label) + ": E_HB(c) - E_HB(0) = hbond_coop (rel. to |E_HB(0)|)", d_id, 1e-12);
    const double d_lin = std::abs(e2.hb_coop - 2.0 * e1.hb_coop) / std::max(std::abs(e1.hb_coop), 1e-300);
    check(expect_zero ? e2.hb_coop == 0.0 : d_lin <= 1e-12, std::string(label) + ": hbond_coop linear in (c, a) (doubled vs single)", d_lin, 1e-12);
    double d_case = 0.0, sum1 = 0.0;
    for (int c = 0; c < 4; ++c)
        sum1 += e1.hb_case[c];
    d_case = std::abs(sum1 - e1.e[T_HBOND]) / std::max(std::abs(e1.e[T_HBOND]), 1e-300);
    check(d_case <= 1e-12, std::string(label) + ": sum of cases = hbond at c", d_case, 1e-12);
    double d_other = 0.0;
    for (int t = 0; t < T_TOTAL; ++t)
        if (t != T_HBOND)
            d_other = std::max(d_other, std::abs(e1.e[t] - e0.e[t]));
    check(d_other == 0.0, std::string(label) + ": every other term bitwise unchanged (max abs, Eh)", d_other, 0.0);
    const double dq = (e1.charges - e0.charges).cwiseAbs().maxCoeff();
    check(dq == 0.0, std::string(label) + ": EEQ charges bitwise unchanged (max abs, e)", dq, 0.0);
    const double d_tot = std::abs((e1.e[T_TOTAL] - e0.e[T_TOTAL]) - e1.hb_coop) / std::abs(e0.e[T_TOTAL]);
    check(d_tot <= 1e-13, std::string(label) + ": E_tot(c) - E_tot(0) = hbond_coop (rel. to |E_tot|)", d_tot, 1e-13);
}

// (c) FD gradient
static void testGradientFD(const char* label, const Mol& m, int n_atoms, double hb_scale)
{
    const bool cell = m.m_has_pbc;
    const json cfg = config(kC, cell, true, hb_scale);
    std::printf("(c) FD gradient at c = %.2f, hb_scale %.2f: %s (%d of %d atoms)\n", kC, hb_scale, label, n_atoms, m.m_number_atoms);
    const Eval an = evaluate(m, cfg, true, false);
    if (!an.ok) {
        check(false, "analytic instance", 0, 0);
        return;
    }
    double gmax = 0.0, err_h = 0.0, err_2h = 0.0, err_rich = 0.0;
    const double h = 1e-4;  // Angstrom
    for (int i = 0; i < n_atoms; ++i)
        for (int k = 0; k < 3; ++k) {
            double e[4];
            const double steps[4] = { -2 * h, -h, h, 2 * h };
            for (int q = 0; q < 4; ++q) {
                Mol d = m;
                d.m_geometry(i, k) += steps[q];
                e[q] = evaluate(d, cfg, false, false).e[T_TOTAL];
            }
            const double fd_h = (e[2] - e[1]) / (2 * h);
            const double fd_2h = (e[3] - e[0]) / (4 * h);
            const double rich = (4 * fd_h - fd_2h) / 3;
            const double g = an.gradient(i, k) * A2B;  // Eh/Bohr -> Eh/A
            gmax = std::max(gmax, std::abs(fd_h));
            err_h = std::max(err_h, std::abs(g - fd_h));
            err_2h = std::max(err_2h, std::abs(g - fd_2h));
            err_rich = std::max(err_rich, std::abs(g - rich));
        }
    std::printf("  max|g| %.4e Eh/A; max|g_an - FD|: h %.3e, 2h %.3e, Richardson %.3e (ratio 2h/h %.2f)\n", gmax, err_h, err_2h,
        err_rich, err_2h / std::max(err_h, 1e-300));
    const double lim = 1e-6 * std::max(gmax, 1e-3);
    const double ratio = err_2h / std::max(err_h, 1e-300);
    check(ratio > 3.5 && ratio < 4.5, std::string(label) + ": FD error quadratic in h (ratio 2h/h, limit 3.5-4.5)", ratio, 4.0);
    check(err_rich <= lim, std::string(label) + ": max |g_an - g_Richardson|", err_rich, lim);
}

// (d) virial FD gate
static Mol strained(const Mol& m, double eps)
{
    Mol s = m;
    s.m_geometry *= (1.0 + eps);
    s.m_unit_cell *= (1.0 + eps);
    return s;
}

static void testVirial(const char* label, const Mol& m)
{
    std::printf("(d) virial at c = %.2f: %s\n", kC, label);
    const Eval v0 = evaluate(m, config(0.0, true), true, true);
    const Eval v1 = evaluate(m, config(kC, true), true, true);
    if (!v0.ok || !v1.ok) {
        check(false, "virial instances", 0, 0);
        return;
    }
    double d_other = 0.0;
    for (int t = 0; t < T_TOTAL; ++t)
        if (t != T_HBOND)
            d_other = std::max(d_other, (v1.xi[t] - v0.xi[t]).cwiseAbs().maxCoeff());
    check(d_other == 0.0, std::string(label) + ": every other virial component bitwise unchanged (max abs, Eh)", d_other, 0.0);
    const double eps_list[4] = { -2e-5, -1e-5, 1e-5, 2e-5 };
    Eval ev[4];
    for (int q = 0; q < 4; ++q) {
        ev[q] = evaluate(strained(m, eps_list[q]), config(kC, true), false, false);
        if (!ev[q].ok) {
            check(false, "strained instance", 0, 0);
            return;
        }
    }
    for (int t : { (int)T_HBOND, (int)T_TOTAL }) {
        const double fd = -(ev[2].e[t] - ev[1].e[t]) / (2e-5);
        const double fd2 = -(ev[3].e[t] - ev[0].e[t]) / (4e-5);
        const double rich = (4 * fd - fd2) / 3;
        const double an = v1.xi[t].trace();
        const double r1 = std::abs(an - fd) / std::max(std::abs(fd), 1e-6);
        std::printf("  %-8s Xi_an %.9e  FD %.9e  Richardson %.9e Eh\n", kTermName[t], an, fd, rich);
        check(r1 <= 1e-6, std::string(label) + ": FD gate c " + kTermName[t] + ": |Xi_an - Xi_FD| / max(|Xi_FD|, 1e-6)", r1, 1e-6);
    }
}

// (e) atom-order invariance
static void testPermutation(const char* label, const Mol& m)
{
    std::printf("(e) atom permutation at c = %.2f: %s\n", kC, label);
    std::vector<int> perm(m.m_number_atoms);
    std::iota(perm.begin(), perm.end(), 0);
    std::mt19937 rng(20261110);
    std::shuffle(perm.begin(), perm.end(), rng);
    Mol p = m;
    for (int i = 0; i < m.m_number_atoms; ++i) {
        p.m_geometry.row(i) = m.m_geometry.row(perm[i]);
        p.m_atoms[i] = m.m_atoms[perm[i]];
    }
    const Eval a = evaluate(m, config(kC, m.m_has_pbc), false, false);
    const Eval b = evaluate(p, config(kC, m.m_has_pbc), false, false);
    if (!a.ok || !b.ok) {
        check(false, "instances", 0, 0);
        return;
    }
    check(std::abs(a.e[T_TOTAL] - b.e[T_TOTAL]) <= 1e-10, std::string(label) + ": total energy invariant (abs, Eh)", std::abs(a.e[T_TOTAL] - b.e[T_TOTAL]), 1e-10);
    check(std::abs(a.hb_coop - b.hb_coop) <= 1e-12, std::string(label) + ": hbond_coop invariant (abs, Eh)", std::abs(a.hb_coop - b.hb_coop), 1e-12);
}


// ---------------------------------------------------------------------------------------------------------------
// (f) adjacent-pair cooperativity term hb_coop_term (own component, Claude Generated Nov 2026): gfnff with the
//     default auto is bitwise the reference; "on" gives hbcoop = an independent evaluation of
//     sum_pairs k w w (L L)^m G(theta) in this file (relative 1e-12) on the dataset-like H-bonded structures; the HB
//     term and every other term stay bitwise; FD gradient and FD virial (cell) with the term on; permutation.
// ---------------------------------------------------------------------------------------------------------------
static const double kKseq = -1.13, kKdd = -0.14, kKaa = 2.54, kKappa = 3.0, kBeta = 1.0;  // kappa != 0 here so that the angle derivative is exercised
static const int kM = 1;

static json configTerm(const char* mode, bool cell)
{
    json c = config(0.0, cell, false);
    c["hb_coop_term"] = mode;
    c["hb_coop_k_seq"] = kKseq;
    c["hb_coop_k_dd"] = kKdd;
    c["hb_coop_k_aa"] = kKaa;
    c["hb_coop_kappa"] = kKappa;
    c["hb_coop_beta"] = kBeta;
    c["hb_coop_lin_power"] = kM;
    return c;
}

static double termEnergy(const Mol& m, const json& cfg, bool gradient, Matrix* grad = nullptr, Eigen::Matrix3d* xi = nullptr, double* e_tot = nullptr, Vector* q = nullptr)
{
    GFNFF ff(cfg);
    if (xi)
        ff.setWantVirial(true);
    if (!ff.InitialiseMolecule(m))
        return std::nan("");
    const double e = ff.Calculation(gradient || xi);
    if (e_tot)
        *e_tot = e;
    if (grad && ff.getWorkspace())
        *grad = ff.getWorkspace()->gradient();
    if (xi && ff.virialComponents())
        *xi = ff.virialComponents()->hbcoop;
    if (q)
        *q = ff.Charges();
    return ff.HBCoopEnergy();
}

/// Independent evaluation: all O-H...O with w > 0 from the geometry (every such triple is a case-2 candidate)
static double termIndependent(const Mol& m)
{
    const int n = m.m_number_atoms;
    auto pos = [&](int i) { return Eigen::Vector3d(m.m_geometry.row(i).transpose() * A2B); };
    std::vector<int> O, H;
    for (int i = 0; i < n; ++i)
        (m.m_atoms[i] == 8 ? O : H).push_back(i);
    struct T { int A, H, B; double w, L; };
    std::vector<T> tr;
    for (int h : H) {
        int a = O[0];
        for (int o : O)
            if ((pos(h) - pos(o)).norm() < (pos(h) - pos(a)).norm())
                a = o;
        for (int b : O) {
            if (b == a)
                continue;
            const double r = (pos(h) - pos(b)).norm();
            const double rcov = 1.78 * (4.0 / 3.0) * (GFNFFParameters::covalent_rad_d3[0] + GFNFFParameters::covalent_rad_d3[7]);
            const double w = 0.5 * (1.0 + std::erf(-27.5 * (r - rcov) / rcov)) * std::exp(-kBeta * (r / A2B - 1.9));  // F = w exp(-beta (r - r0)), r in A
            if (w <= 0.0)
                continue;
            const Eigen::Vector3d v1 = pos(a) - pos(h), v2 = pos(b) - pos(h);
            tr.push_back({ a, h, b, w, 0.5 * (1.0 - v1.dot(v2) / (v1.norm() * v2.norm())) });
        }
    }
    const double cos0 = std::cos(109.47 * M_PI / 180.0);
    auto G = [&](int M, int h1, int h2) {
        const Eigen::Vector3d u1 = pos(h1) - pos(M), u2 = pos(h2) - pos(M);
        const double c = u1.dot(u2) / (u1.norm() * u2.norm());
        return std::exp(-kKappa * (c - cos0) * (c - cos0));
    };
    double E = 0.0;
    for (std::size_t t = 0; t < tr.size(); ++t)
        for (std::size_t u = 0; u < tr.size(); ++u) {
            if (t == u)
                continue;
            const T& a = tr[t];
            const T& b = tr[u];
            const double base = a.w * b.w * std::pow(a.L * b.L, kM);
            if (a.B == b.A && b.B != a.A)  // seq: a accepted by M = a.B, b donated by M (ordered pair, counted once)
                E += kKseq * base * G(a.B, a.H, b.H);
            if (t < u && a.A == b.A)  // dd
                E += kKdd * base;
            if (t < u && a.B == b.B)  // aa
                E += kKaa * base * G(a.B, a.H, b.H);
        }
    return E / CurcumaUnit::Energy::HARTREE_TO_KCALMOL;
}

static void testTerm(const char* label, const Mol& m, int n_fd_atoms)
{
    const bool cell = m.m_has_pbc;
    std::printf("(f) hb_coop_term: %s (%d atoms%s)\n", label, m.m_number_atoms, cell ? ", cell" : "");
    Matrix g_ref, g_off, g_on;
    double et_ref = 0, et_off = 0, et_on = 0;
    Vector q_ref, q_off, q_on;
    const Eval ref = evaluate(m, config(0.0, cell, false), true, false);
    const double e_auto = termEnergy(m, configTerm("auto", cell), true, &g_off, nullptr, &et_off, &q_off);
    const double e_on = termEnergy(m, configTerm("on", cell), true, &g_on, nullptr, &et_on, &q_on);
    if (!ref.ok || std::isnan(e_auto) || std::isnan(e_on)) {
        check(false, "instances", 0, 0);
        return;
    }
    check(e_auto == 0.0 && et_off == ref.e[T_TOTAL] && maxAbsDiff(g_off, ref.gradient) == 0.0,
        std::string(label) + ": gfnff with hb_coop_term auto: hbcoop 0, total energy and gradient bitwise the reference", std::abs(et_off - ref.e[T_TOTAL]), 0.0);
    const double e_ind = termIndependent(m);
    std::printf("  hbcoop %.12e Eh, independent %.12e Eh\n", e_on, e_ind);
    check(std::abs(e_on - e_ind) <= 1e-12 * std::max(std::abs(e_ind), 1e-30), std::string(label) + ": hbcoop = independent pair sum (relative)", std::abs(e_on - e_ind) / std::max(std::abs(e_ind), 1e-30), 1e-12);
    check(std::abs((et_on - ref.e[T_TOTAL]) - e_on) <= 1e-13 * std::abs(ref.e[T_TOTAL]), std::string(label) + ": E_tot(on) - E_tot(ref) = hbcoop (rel.)", std::abs((et_on - ref.e[T_TOTAL]) - e_on) / std::abs(ref.e[T_TOTAL]), 1e-13);
    check((q_on - ref.charges).cwiseAbs().maxCoeff() == 0.0, std::string(label) + ": EEQ charges bitwise unchanged", (q_on - ref.charges).cwiseAbs().maxCoeff(), 0.0);
    // FD gradient
    double gmax = 0.0, err_h = 0.0, err_2h = 0.0, err_rich = 0.0;
    const double h = 1e-4;
    const json cfg = configTerm("on", cell);
    for (int i = 0; i < n_fd_atoms; ++i)
        for (int k = 0; k < 3; ++k) {
            double e[4];
            const double steps[4] = { -2 * h, -h, h, 2 * h };
            for (int qq = 0; qq < 4; ++qq) {
                Mol d = m;
                d.m_geometry(i, k) += steps[qq];
                termEnergy(d, cfg, false, nullptr, nullptr, &e[qq]);
            }
            const double fd_h = (e[2] - e[1]) / (2 * h), fd_2h = (e[3] - e[0]) / (4 * h), rich = (4 * fd_h - fd_2h) / 3;
            const double g = g_on(i, k) * A2B;
            gmax = std::max(gmax, std::abs(fd_h));
            err_h = std::max(err_h, std::abs(g - fd_h));
            err_2h = std::max(err_2h, std::abs(g - fd_2h));
            err_rich = std::max(err_rich, std::abs(g - rich));
        }
    std::printf("  FD: max|g| %.4e Eh/A; |g_an - FD| h %.3e, 2h %.3e, Richardson %.3e (ratio %.2f)\n", gmax, err_h, err_2h, err_rich, err_2h / std::max(err_h, 1e-300));
    check(err_rich <= 1e-6 * std::max(gmax, 1e-3), std::string(label) + ": FD gate of the total gradient with the term on", err_rich, 1e-6 * std::max(gmax, 1e-3));
    if (cell) {
        Eigen::Matrix3d xi;
        termEnergy(m, cfg, true, nullptr, &xi);
        double ev[4];
        const double eps_list[4] = { -2e-5, -1e-5, 1e-5, 2e-5 };
        for (int qq = 0; qq < 4; ++qq)
            ev[qq] = termEnergy(strained(m, eps_list[qq]), cfg, false);
        const double fd = -(ev[2] - ev[1]) / 2e-5, fd2 = -(ev[3] - ev[0]) / 4e-5, rich = (4 * fd - fd2) / 3;
        std::printf("  virial hbcoop: Xi_an %.9e FD %.9e Richardson %.9e Eh\n", xi.trace(), fd, rich);
        check(std::abs(xi.trace() - fd) <= 1e-6 * std::max(std::abs(fd), 1e-6), std::string(label) + ": FD gate of the term virial (cell)", std::abs(xi.trace() - fd) / std::max(std::abs(fd), 1e-6), 1e-6);
    }
    // permutation
    std::vector<int> perm(m.m_number_atoms);
    std::iota(perm.begin(), perm.end(), 0);
    std::mt19937 rng(20261111);
    std::shuffle(perm.begin(), perm.end(), rng);
    Mol pm = m;
    for (int i = 0; i < m.m_number_atoms; ++i) {
        pm.m_geometry.row(i) = m.m_geometry.row(perm[i]);
        pm.m_atoms[i] = m.m_atoms[perm[i]];
    }
    const double e_perm = termEnergy(pm, cfg, false);
    check(std::abs(e_perm - e_on) <= 1e-12, std::string(label) + ": hbcoop invariant under an atom permutation (abs, Eh)", std::abs(e_perm - e_on), 1e-12);
}

/// Ring hexamer-like cluster: six waters on a ring of radius R (A), each donating one H to the next; a dense
/// H-bond network with chain, double-donor and double-acceptor pairs when a seventh water is put in the centre.
static Mol waterRing7(double R)
{
    const Mol w = waterUnit();
    const Eigen::Vector3d o = w.m_geometry.row(0).transpose();
    Mol m = w;
    m.m_atoms.clear();
    m.m_geometry = Geometry(0, 3);
    auto place = [&](const Eigen::Vector3d& centre, const Eigen::Matrix3d& Rm) {
        const int n0 = static_cast<int>(m.m_geometry.rows());
        m.m_geometry.conservativeResize(n0 + 3, 3);
        for (int i = 0; i < 3; ++i) {
            m.m_geometry.row(n0 + i) = (centre + Rm * (w.m_geometry.row(i).transpose() - o)).transpose();
            m.m_atoms.push_back(w.m_atoms[i]);
        }
    };
    for (int k = 0; k < 6; ++k) {
        const double a = 2.0 * M_PI * k / 6.0;
        const Eigen::Vector3d c(R * std::cos(a), R * std::sin(a), (k % 2) ? 0.3 : -0.3);
        const Eigen::Vector3d next(R * std::cos(a + M_PI / 3.0), R * std::sin(a + M_PI / 3.0), ((k + 1) % 2) ? 0.3 : -0.3);
        const Eigen::Vector3d u = (w.m_geometry.row(1).transpose() - o).normalized();
        const Eigen::Matrix3d Rm = Eigen::Quaterniond::FromTwoVectors(u, (next - c).normalized()).toRotationMatrix();
        place(c, Rm);
    }
    place(Eigen::Vector3d(0.0, 0.0, 0.2), Eigen::Matrix3d::Identity());
    m.m_number_atoms = static_cast<int>(m.m_geometry.rows());
    m.m_charge = 0;
    return m;
}

// (g) strength weighting (Nov 10, 2026): water bonds have s = 1 (p = 1 bitwise equal to p = 0); with the reference
//     doubled every s is 1/2, so hbcoop must be 1/4 (p = 1) resp. 1/2 (p = 0.5) of the unweighted value; gradient rows scale alike.
static void testStrength(const char* label, const Mol& m)
{
    std::printf("(g) strength weighting: %s\n", label);
    json c0 = configTerm("on", m.m_has_pbc);
    c0["hb_coop_strength_power"] = 0.0;
    json c1 = c0;
    c1["hb_coop_strength_power"] = 1.0;
    Matrix g0, g1, gh;
    const double e0 = termEnergy(m, c0, true, &g0), e1 = termEnergy(m, c1, true, &g1);
    // s = 1 up to the last bits: the topology charges of the water molecules of one cluster agree to about 1e-15, not bitwise
    check(std::abs(e1 - e0) <= 1e-13 * std::abs(e0) && maxAbsDiff(g0, g1) <= 1e-13 * g0.cwiseAbs().maxCoeff(), std::string(label) + ": water s = 1: p = 1 equals p = 0 (energy rel., gradient max abs rel.)", std::abs(e1 - e0) / std::abs(e0), 1e-13);
    json c2 = c1;
    c2["hb_coop_strength_ref"] = 2.0 * 0.087702942359245445;
    const double e2 = termEnergy(m, c2, true, &gh);
    check(std::abs(e2 - 0.25 * e0) <= 1e-14 * std::abs(e0), std::string(label) + ": reference doubled, p = 1: hbcoop = 1/4 (rel.)", std::abs(e2 - 0.25 * e0) / std::max(std::abs(e0), 1e-30), 1e-14);
    json c3 = c2;
    c3["hb_coop_strength_power"] = 0.5;
    const double e3 = termEnergy(m, c3, false);
    check(std::abs(e3 - 0.5 * e0) <= 1e-14 * std::abs(e0), std::string(label) + ": reference doubled, p = 0.5: hbcoop = 1/2 (rel.)", std::abs(e3 - 0.5 * e0) / std::max(std::abs(e0), 1e-30), 1e-14);
    // the term's own gradient scales with the same factor: difference of total gradients (p=1, ref doubled) - (off) = 1/4 of (p=0) - (off)
    Matrix goff;
    json coff = configTerm("off", m.m_has_pbc);
    termEnergy(m, coff, true, &goff);
    const double d = maxAbsDiff(gh - goff, 0.25 * (g0 - goff));
    check(d <= 1e-14 * std::max((g0 - goff).cwiseAbs().maxCoeff(), 1e-30), std::string(label) + ": term gradient scales by 1/4 (max abs diff, Eh/Bohr)", d, 1e-14 * (g0 - goff).cwiseAbs().maxCoeff());
}

int main()
{
    {
        CurcumaLogger::set_verbosity(0);
        testStrength("ring hexamer + centre", waterRing7(2.75));
    }
    {
        // (f) first on the H-bonded structures, then the former checks
        CurcumaLogger::set_verbosity(0);
        const Mol ring7 = waterRing7(2.75);
        Mol ring7c = ring7;
        ring7c.m_geometry.array() -= 1.5;
        ring7c.m_has_pbc = true;
        ring7c.m_unit_cell = Eigen::Matrix3d::Identity() * (kL / A2B);
        testTerm("water dimer", hbDimer(), 6);
        testTerm("ring hexamer + centre", ring7, 9);
        testTerm("ring hexamer + centre in cell", ring7c, 9);
        testTerm("20 H2O cluster", waterPack(20, 9.0, 20261108, 2.4, false), 6);
    }
    CurcumaLogger::set_verbosity(0);
    const Mol dimer = hbDimer();
    const Mol cluster = waterPack(20, 9.0, 20261108, 2.4, false);
    const Mol box20 = waterPack(20, kL / A2B, 20261105, 2.6, true);
    Mol boxc = cluster;
    boxc.m_geometry.array() -= 2.0;
    boxc.m_has_pbc = true;
    boxc.m_unit_cell = Eigen::Matrix3d::Identity() * (kL / A2B);
    testOffIsReference("water dimer", dimer);
    testOffIsReference("20 H2O cluster", cluster);
    testOffIsReference("20 H2O cluster in cell", boxc);
    testEnergy("water dimer", dimer, true);
    testEnergy("20 H2O cluster", cluster, false);
    testEnergy("20 H2O cluster in cell", boxc, false);
    testGradientFD("water dimer", dimer, dimer.m_number_atoms, 1.0);
    testGradientFD("20 H2O cluster", cluster, 12, 1.0);
    testGradientFD("20 H2O cluster in cell", boxc, 12, 1.0);
    testGradientFD("20 H2O cluster, hb_scale 1.5", cluster, 12, 1.5);
    testVirial("20 H2O box (sparse)", box20);
    testVirial("20 H2O cluster in cell", boxc);
    testPermutation("20 H2O cluster", cluster);
    std::printf("%s: %d failure(s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures);
    return g_failures == 0 ? 0 : 1;
}
