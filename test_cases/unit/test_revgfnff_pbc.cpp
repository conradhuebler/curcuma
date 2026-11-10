/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * rev-gfnff (method revgfnff, static topology) with an orthorhombic periodic cell - Claude Generated (Nov 2026).
 *
 * Pattern of test_gfnff_term_scale. Structures are built in code (rigid placement of a water monomer, the
 * hydronium-water2 cluster of test_cases/structures/clusters); they are start structures, not minima.
 * Checks:
 * (a) the rev terms are active: E_over != 0, and on H5O2+ (shared proton, rev_bo_center 1.5) the valence-share virial
 *     (chain rule of the share factor) != 0; energies printed.
 * (b) central finite difference (Angstrom, Richardson from h and 2h) of the fully assembled revgfnff gradient:
 *     max |g_an - g_Rich| / max |g| <= 1e-6, every displaced geometry a fresh instance.
 * (c) finite-difference virial: isotropic strain (trace) and two uniaxial strains (Xi_xx, Xi_zz) of the model
 *     total, |Xi_an - Xi_FD| / max(|Xi_FD|, 1e-6) <= 1e-6; also the rev components alone (E_over).
 * (d) a molecule moved by a lattice vector: |dE| <= 1e-10 Eh; the box folded so that molecules are torn across a face:
 *     energy (without the plain-distance BATM), bond energy and E_over equal to the intact box.
 * The charged H3O+ box gates (Xi_an - Xi_FD) of revgfnff against that of gfnff (pre-existing charged-cell gap).
 * (e) large cell (vacuum, coulomb_ewald false, dispersion_tail false): |E_cell - E_free| <= 1e-8 Eh.
 * Not tested here: react topology (refused with a cell), rev_charge_model sqe (refused), triclinic cells, GPU.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

using json = nlohmann::json;

static int g_failures = 0;
static int g_checks = 0;
static void check(bool ok, const std::string& what, double value, double limit)
{
    ++g_checks;
    std::printf("  [%s] %-96s %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", what.c_str(), value, limit);
    if (!ok)
        ++g_failures;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;

static Mol makeMol(const std::vector<int>& z, const std::vector<Eigen::Vector3d>& x, int charge)
{
    Mol m;
    m.m_number_atoms = static_cast<int>(z.size());
    m.m_atoms = z;
    m.m_geometry = Geometry(z.size(), 3);
    for (size_t i = 0; i < z.size(); ++i)
        m.m_geometry.row(i) = x[i].transpose();
    m.m_charge = charge;
    m.m_spin = 0;
    return m;
}

static void setCell(Mol& m, double L_ang)
{
    m.m_has_pbc = true;
    m.m_unit_cell = Eigen::Matrix3d::Identity() * L_ang;
}

/// water monomer (Angstrom, centred near the origin)
static const std::vector<Eigen::Vector3d> kWater = { { 0.0, 0.0, 0.1173 }, { 0.0, 0.7572, -0.4692 }, { 0.0, -0.7572, -0.4692 } };

/// test_cases/structures/clusters/hydronium-water2.xyz (10 atoms, charge +1)
static Mol hydroniumWater2()
{
    const std::vector<int> z = { 8, 1, 1, 8, 1, 1, 8, 1, 1, 1 };
    const std::vector<Eigen::Vector3d> x = {
        { 0.42771165951880, 0.16719461370557, 2.09948906458505 }, { 0.91022249951474, -0.51373639189021, 2.58098696828025 },
        { 0.20266311003135, 0.86880281997991, 2.72113742114914 }, { 0.42771165951880, 0.16719461370557, -2.09948906458505 },
        { 0.91022249951474, -0.51373639189021, -2.58098696828025 }, { 0.20266311003135, 0.86880281997991, -2.72113742114914 },
        { -0.89266658956578, -0.10707197493993, 0.0 }, { -0.34091521709497, -0.04213132456032, 0.88069071545768 },
        { -0.34091521709497, -0.04213132456032, -0.88069071545768 }, { -1.50669751437405, -0.85318745953000, 0.0 }
    };
    return makeMol(z, x, 1);
}

/// rigid waters on a jittered cubic grid of n per edge (spacing sp, Angstrom), random orientations; `seed` fixed
static void addWaterGrid(std::vector<int>& z, std::vector<Eigen::Vector3d>& x, int nedge, double sp, unsigned seed,
    const Eigen::Vector3d& skip_centre = Eigen::Vector3d::Constant(1e9), double skip_r = 0.0)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int i = 0; i < nedge; ++i)
        for (int j = 0; j < nedge; ++j)
            for (int k = 0; k < nedge; ++k) {
                Eigen::Vector3d c = (Eigen::Vector3d(i, j, k) + Eigen::Vector3d::Constant(0.5)) * sp;
                c += Eigen::Vector3d(u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5) * 0.3;
                Eigen::Quaterniond q(u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5);
                q.normalize();
                if ((c - skip_centre).norm() < skip_r)
                    continue;
                for (int a = 0; a < 3; ++a) {
                    z.push_back(a == 0 ? 8 : 1);
                    x.push_back(c + q.toRotationMatrix() * kWater[a]);
                }
            }
}

/// GFN-FF needs L_min/2 above its fixed search radii (HB 21.2 Bohr, repulsion and XB 20 Bohr), i.e. L >= 42.5 Bohr;
/// the boxes are 44 Bohr (23.28 A), as test_gfnff_term_scale. 64 waters on a jittered grid (density 0.16 g/cm^3).
static const double kL = 44.0 / CurcumaUnit::Length::ANGSTROM_TO_BOHR;

static Mol waterBox64()
{
    std::vector<int> z;
    std::vector<Eigen::Vector3d> x;
    const double L = kL;
    addWaterGrid(z, x, 4, L / 4.0, 20261110);
    Mol m = makeMol(z, x, 0);
    setCell(m, L);
    return m;
}

/// H5O2+ (Zundel, O...O 2.5 A, the shared proton bonded to both O: H over-coordinated, share factor 0.5) plus a
/// Cl- counter-ion (neutral cell) and grid waters away from both
static Mol zundelBox()
{
    const double oo = 1.25;
    const std::vector<int> zz = { 8, 8, 1, 1, 1, 1, 1, 17 };
    const std::vector<Eigen::Vector3d> xz = { { -oo, 0, 0 }, { oo, 0, 0 }, { 0.0, 0.05, 0.02 }, { -oo - 0.4, 0.8, 0.45 },
        { -oo - 0.4, -0.8, 0.45 }, { oo + 0.4, 0.45, 0.8 }, { oo + 0.4, 0.45, -0.8 }, { 0.0, 0.0, 6.0 } };
    std::vector<int> z = zz;
    std::vector<Eigen::Vector3d> x;
    const Eigen::Vector3d shift = Eigen::Vector3d::Constant(0.5 * kL);
    for (const auto& v : xz)
        x.push_back(v + shift);
    std::vector<int> zw;
    std::vector<Eigen::Vector3d> xw;
    addWaterGrid(zw, xw, 4, kL / 4.0, 20261112, shift + Eigen::Vector3d(0, 0, 3.0), 6.8);
    z.insert(z.end(), zw.begin(), zw.end());
    x.insert(x.end(), xw.begin(), xw.end());
    Mol m = makeMol(z, x, 0);
    setCell(m, kL);
    return m;
}

/// hydronium-water2 (E_over active, net charge +1) in a box with the grid waters away from it
static Mol hydroniumBox()
{
    const Mol h = hydroniumWater2();
    std::vector<int> z = h.m_atoms;
    std::vector<Eigen::Vector3d> x;
    const double L = kL;
    const Eigen::Vector3d shift = Eigen::Vector3d::Constant(0.5 * L);
    for (int i = 0; i < h.m_number_atoms; ++i)
        x.push_back(h.m_geometry.row(i).transpose() + shift);
    addWaterGrid(z, x, 4, L / 4.0, 20261111, shift, 4.4);
    Mol m = makeMol(z, x, 1);
    setCell(m, L);
    return m;
}

/// extra keys merged into every configuration (set per system in main)
static json g_extra = json::object();

static json config(bool cell, double L_bohr)
{
    json c = json::object();
    c["verbosity"] = 0;
    c["threads"] = 1;
    c["rev_enabled"] = true;               // method revgfnff (createNativeGfnff preset)
    c["react_valence_cap"] = false;
    c["inversion_role_rule"] = "orbit";
    c["topology_mode"] = "constant";
    c["cache_topology"] = false;
    c["hb_update_force_every"] = 1;      // HB lists from the geometry at hand
    c["hb_min_pair_energy_eh"] = 0.0;
    c["frag_charge_model"] = "reference";  // charged box: the ensemble blend has no atomic virial
    if (cell) {  // fixed Ewald parameters and an absolute D4 cutoff under the strain (as pbc_virial)
        const double rc = std::min(19.0, 0.5 * L_bohr - 0.3);
        c["eeq_ewald_tol"] = 1e-14;
        c["ewald_tolerance"] = 1e-14;
        c["ewald_alpha"] = rc < 12.0 ? 0.45 : 0.32;
        c["ewald_r_cut"] = rc;
        c["dispersion_cutoff_bohr"] = rc;
    }
    for (const auto& [k, v] : g_extra.items())  // per-system rev settings (main)
        c[k] = v;
    return c;
}

struct Eval {
    bool ok = false;
    double e = 0, e_over = 0, e_bond = 0, e_batm = 0;
    Matrix gradient;  // Eh/Bohr
    FFVirialComponents comp;
    bool has_virial = false;
};

static Eval evaluate(const Mol& m, const json& cfg, bool gradient, bool virial = true)
{
    Eval r;
    r.comp.reset();
    try {
        GFNFF ff(cfg);
        if (gradient && virial && m.m_has_pbc)
            ff.setWantVirial(true);
        if (!ff.InitialiseMolecule(m))
            return r;
        r.e = ff.Calculation(gradient);
        r.e_over = ff.OverCoordEnergy();
        r.e_bond = ff.BondEnergy();
        r.e_batm = ff.BatmEnergy();
        if (gradient && ff.getWorkspace())
            r.gradient = ff.getWorkspace()->gradient();
        if (gradient && ff.virialComponents()) {
            r.comp = *ff.virialComponents();
            r.has_virial = true;
        }
        r.ok = true;
    } catch (const std::exception& e) {
        std::printf("  evaluate threw: %s\n", e.what());
    }
    return r;
}

static double cellBohr(const Mol& m) { return m.m_has_pbc ? m.m_unit_cell(0, 0) * A2B : 0.0; }

static void testActive(const char* label, const Mol& m, bool expect_share)
{
    std::printf("(a) rev terms active: %s (%d atoms)\n", label, m.m_number_atoms);
    const Eval v = evaluate(m, config(true, cellBohr(m)), true);
    if (!v.ok || !v.has_virial) {
        check(false, std::string(label) + ": instance with virial", 0, 0);
        return;
    }
    std::printf("  E %.12f  E_bond %.12f  E_over %.6e Eh; |Xi| share %.3e over_coord %.3e Eh\n", v.e, v.e_bond,
        v.e_over, v.comp.share.cwiseAbs().maxCoeff(), v.comp.over_coord.cwiseAbs().maxCoeff());
    check(v.e_over != 0.0 && v.comp.over_coord.cwiseAbs().maxCoeff() > 0.0, std::string(label) + ": E_over and its virial != 0",
        std::abs(v.e_over), 0.0);
    if (expect_share)
        check(v.comp.share.cwiseAbs().maxCoeff() > 1e-8, std::string(label) + ": valence-share chain-rule virial != 0",
            v.comp.share.cwiseAbs().maxCoeff(), 1e-8);
}

static void testGradientFD(const char* label, const Mol& m, const std::vector<int>& atoms)
{
    const json cfg = config(m.m_has_pbc, cellBohr(m));
    std::printf("(b) FD gradient: %s (%zu of %d atoms)\n", label, atoms.size(), m.m_number_atoms);
    const Eval an = evaluate(m, cfg, true);
    if (!an.ok) {
        check(false, std::string(label) + ": analytic instance", 0, 0);
        return;
    }
    double gmax = 0.0, err_h = 0.0, err_2h = 0.0, err_rich = 0.0;
    const double h = 1e-4;  // Angstrom
    for (int i : atoms)
        for (int k = 0; k < 3; ++k) {
            double e[4];
            const double steps[4] = { -2 * h, -h, h, 2 * h };
            for (int q = 0; q < 4; ++q) {
                Mol d = m;
                d.m_geometry(i, k) += steps[q];
                e[q] = evaluate(d, cfg, false).e;
            }
            const double fd_h = (e[2] - e[1]) / (2 * h);
            const double fd_2h = (e[3] - e[0]) / (4 * h);
            const double rich = (4 * fd_h - fd_2h) / 3;
            const double g = an.gradient(i, k) * A2B;  // Eh/Bohr -> Eh/A
            gmax = std::max(gmax, std::abs(g));
            err_h = std::max(err_h, std::abs(g - fd_h));
            err_2h = std::max(err_2h, std::abs(g - fd_2h));
            err_rich = std::max(err_rich, std::abs(g - rich));
        }
    std::printf("  max|g| %.4e Eh/A; max|g_an - FD|: h %.3e, 2h %.3e, Richardson %.3e\n", gmax, err_h, err_2h, err_rich);
    const double rel = err_rich / std::max(gmax, 1e-300);
    check(rel <= 1e-6, std::string(label) + ": max |g_an - g_Richardson| / max |g|", rel, 1e-6);
}

/// strain: diag(1 + eps s_x, 1 + eps s_y, 1 + eps s_z) on atoms and cell
static Mol strained(const Mol& m, double eps, const Eigen::Vector3d& s)
{
    Mol r = m;
    for (int k = 0; k < 3; ++k) {
        r.m_geometry.col(k) *= (1.0 + eps * s[k]);
        r.m_unit_cell(k, k) *= (1.0 + eps * s[k]);
    }
    return r;
}

/// returns Xi_an - Xi_FD per strain mode; gate = false only prints (see the charged box in main)
static std::vector<double> testVirialFD(const char* label, const Mol& m, bool gate = true)
{
    std::vector<double> diff;
    const json cfg = config(true, cellBohr(m));
    std::printf("(c) FD virial: %s\n", label);
    const Eval v = evaluate(m, cfg, true);
    if (!v.ok || !v.has_virial) {
        check(false, std::string(label) + ": virial instance", 0, 0);
        return diff;
    }
    struct Mode {
        const char* name;
        Eigen::Vector3d s;
    } modes[4] = { { "isotropic (trace)", { 1, 1, 1 } }, { "uniaxial x (Xi_xx)", { 1, 0, 0 } }, { "uniaxial y (Xi_yy)", { 0, 1, 0 } },
        { "uniaxial z (Xi_zz)", { 0, 0, 1 } } };
    const Eigen::Matrix3d X = v.comp.total();
    const Eigen::Matrix3d Xo = v.comp.over_coord;
    for (const Mode& md : modes) {
        const double eps_list[4] = { -2e-5, -1e-5, 1e-5, 2e-5 };
        double e[4], eo[4];
        for (int q = 0; q < 4; ++q) {
            const Eval s = evaluate(strained(m, eps_list[q], md.s), cfg, false);
            if (!s.ok) {
                check(false, "strained instance", 0, 0);
                return diff;
            }
            e[q] = s.e;
            eo[q] = s.e_over;
        }
        auto rich = [](const double* x) {
            const double f1 = -(x[2] - x[1]) / 2e-5, f2 = -(x[3] - x[0]) / 4e-5;
            return (4 * f1 - f2) / 3;
        };
        const double fd = rich(e), fdo = rich(eo);
        double an = 0, ano = 0;
        for (int k = 0; k < 3; ++k) {
            an += md.s[k] * X(k, k);
            ano += md.s[k] * Xo(k, k);
        }
        const double r = std::abs(an - fd) / std::max(std::abs(fd), 1e-6);
        const double ro = std::abs(ano - fdo) / std::max(std::abs(fdo), 1e-6);
        std::printf("  %-20s Xi_an %.10e FD %.10e Eh; E_over part %.6e / %.6e\n", md.name, an, fd, ano, fdo);
        diff.push_back(an - fd);
        if (gate)
            check(r <= 1e-6, std::string(label) + " " + md.name + ": total, |Xi_an - Xi_FD| / max(|Xi_FD|, 1e-6)", r, 1e-6);
        check(ro <= 1e-6, std::string(label) + " " + md.name + ": E_over part", ro, 1e-6);
    }
    return diff;
}

static void testLatticeShift(const char* label, const Mol& m, int first_atom, int natoms_mol)
{
    std::printf("(d) lattice-vector shift: %s (atoms %d-%d)\n", label, first_atom + 1, first_atom + natoms_mol);
    const json cfg = config(true, cellBohr(m));
    const Eval e0 = evaluate(m, cfg, false);
    double dmax = 0.0;
    for (int k = 0; k < 3; ++k) {
        Mol s = m;
        for (int a = first_atom; a < first_atom + natoms_mol; ++a)
            s.m_geometry(a, k) += (k == 1 ? -1.0 : 1.0) * m.m_unit_cell(k, k);
        const Eval e1 = evaluate(s, cfg, false);
        if (!e0.ok || !e1.ok) {
            check(false, "shift instance", 0, 0);
            return;
        }
        dmax = std::max(dmax, std::abs(e1.e - e0.e));
    }
    std::printf("  E %.12f Eh\n", e0.e);
    check(dmax <= 1e-10, std::string(label) + ": max |E(shifted by +a, -b, +c) - E| (Eh)", dmax, 1e-10);
}

/// every atom folded into [0, L) after a shift along z by dz: the molecules near the faces are torn apart
static Mol tornCopy(const Mol& m, double dz)
{
    Mol t = m;
    for (int a = 0; a < t.m_number_atoms; ++a)
        for (int k = 0; k < 3; ++k) {
            const double L = t.m_unit_cell(k, k);
            double x = t.m_geometry(a, k) + (k == 2 ? dz : 0.0);
            x -= L * std::floor(x / L);
            t.m_geometry(a, k) = x;
        }
    return t;
}

/// the torn copy must give the energy of the intact one: every rev distance is a minimum image
static void testTornEnergy(const char* label, const Mol& intact, const Mol& torn)
{
    std::printf("(d) torn across a face against intact: %s\n", label);
    const json cfg = config(true, cellBohr(intact));
    const Eval a = evaluate(intact, cfg, true), b = evaluate(torn, cfg, true);
    if (!a.ok || !b.ok) {
        check(false, "torn instances", 0, 0);
        return;
    }
    const double dg = (a.gradient - b.gradient).cwiseAbs().maxCoeff();
    const double dx = (a.comp.total() - b.comp.total()).cwiseAbs().maxCoeff();
    // The bonded ATM (batm) uses plain distances with a cell (pre-existing GFN-FF limitation, WP-PERIODIC-NONBONDED
    // A4a: "wrong for torn molecules"), so it is excluded from the energy comparison; when it differs, the gradient
    // and virial comparison is skipped (both carry it) and the FD checks on the torn structure stand in.
    const double d_batm = std::abs(a.e_batm - b.e_batm);
    const double d_e = std::abs((a.e - a.e_batm) - (b.e - b.e_batm));
    std::printf("  E %.12f / %.12f Eh, E_over %.6e / %.6e, |dE_batm| %.3e Eh\n", a.e, b.e, a.e_over, b.e_over, d_batm);
    check(d_e <= 1e-10, std::string(label) + ": |(E - E_batm)_torn - (E - E_batm)_intact| (Eh)", d_e, 1e-10);
    check(std::abs(a.e_bond - b.e_bond) <= 1e-12, std::string(label) + ": |E_bond,torn - E_bond,intact| (well, weight, share) (Eh)", std::abs(a.e_bond - b.e_bond), 1e-12);
    check(std::abs(a.e_over - b.e_over) <= 1e-12, std::string(label) + ": |E_over,torn - E_over,intact| (Eh)", std::abs(a.e_over - b.e_over), 1e-12);
    if (d_batm == 0.0) {
        check(dg <= 1e-9, std::string(label) + ": max |g_torn - g_intact| (Eh/Bohr)", dg, 1e-9);
        check(dx <= 1e-8, std::string(label) + ": max |Xi_torn - Xi_intact| (Eh)", dx, 1e-8);
    }
}

static void testVacuumCell(const char* label, const Mol& free_mol)
{
    std::printf("(e) large cell against no cell: %s\n", label);
    Mol c = free_mol;
    setCell(c, 110.0);  // > 3 x extent + 50 Bohr cutoffs
    c.m_geometry.array() += 30.0;
    json cfg = config(false, 0.0);
    cfg["coulomb_ewald"] = false;   // plain Coulomb/EEQ, identical to no cell in a large box
    cfg["dispersion_tail"] = false; // the homogeneous tail ~ N^2/V has no vacuum counterpart
    const Eval ef = evaluate(free_mol, cfg, true);
    const Eval ec = evaluate(c, cfg, true, false);  // no virial: the Coulomb term is not periodic here
    if (!ef.ok || !ec.ok) {
        check(false, "vacuum instances", 0, 0);
        return;
    }
    const double dg = (ef.gradient - ec.gradient).cwiseAbs().maxCoeff();
    std::printf("  E free %.12f cell %.12f Eh, E_over %.6e / %.6e, max |dg| %.3e Eh/Bohr\n", ef.e, ec.e, ef.e_over, ec.e_over, dg);
    check(std::abs(ef.e - ec.e) <= 1e-8, std::string(label) + ": |E_cell - E_free| (Eh)", std::abs(ef.e - ec.e), 1e-8);
    check(dg <= 1e-8, std::string(label) + ": max |g_cell - g_free| (Eh/Bohr)", dg, 1e-8);
}

int main()
{
    CurcumaLogger::set_verbosity(0);
    const Mol box = waterBox64();
    const Mol box_torn = tornCopy(box, 0.5 * box.m_unit_cell(2, 2) / 4.0);  // grid centres on the z faces
    const Mol zbox = zundelBox();
    const Mol zbox_torn = tornCopy(zbox, -0.5 * zbox.m_unit_cell(2, 2) + 0.05);  // the Zundel ion across the z face
    const Mol hbox = hydroniumBox();

    // 64 waters, default revgfnff settings
    g_extra = json::object();
    testActive("64 H2O box", box, false);
    testGradientFD("64 H2O box", box, { 0, 1, 2, 30, 31, 32 });
    testVirialFD("64 H2O box", box);
    testVirialFD("64 H2O box (torn across z)", box_torn);
    testLatticeShift("64 H2O box", box, 3, 3);
    testTornEnergy("64 H2O box", box, box_torn);

    // Zundel + Cl- + waters: softer term-weight switch (rev_bo_center 1.5) so that dw/dr != 0 at the shared proton,
    // and the smooth 1,3 proxy on: the valence-share chain rule (sum, Val and three-body channels) is active
    g_extra = json{ { "rev_bo_center", 1.5 }, { "rev_share_onethree", true } };
    testActive("H5O2+ Cl- in H2O box", zbox, true);
    testGradientFD("H5O2+ Cl- in H2O box (torn across z)", zbox_torn, { 0, 1, 2, 3, 5, 7, 8, 9 });
    testVirialFD("H5O2+ Cl- in H2O box", zbox);
    testVirialFD("H5O2+ Cl- in H2O box (torn across z)", zbox_torn);
    testLatticeShift("H5O2+ Cl- in H2O box", zbox, 0, 7);
    testTornEnergy("H5O2+ Cl- in H2O box", zbox, zbox_torn);
    testVacuumCell("H5O2+ Cl- (no waters)", [] {
        Mol z = zundelBox();
        Mol c = z;
        c.m_number_atoms = 8;
        c.m_atoms.resize(8);
        c.m_geometry = z.m_geometry.topRows(8);
        c.m_has_pbc = false;
        return c;
    }());

    // H3O+(H2O)2 in waters, net charge +1: the total-virial FD gate fails for plain gfnff as well (pre-existing,
    // a charged cell; see docs/REV_GFNFF_STAGE3A.md). Checked here: the rev terms add no virial error, i.e.
    // (Xi_an - Xi_FD) of revgfnff equals that of gfnff to 1e-6 relative to |Xi_FD|.
    g_extra = json::object();
    testActive("H3O+(H2O)2 in H2O box (charge +1)", hbox, false);
    testGradientFD("H3O+(H2O)2 in H2O box (charge +1)", hbox, { 0, 1, 3, 6, 7, 8, 9 });
    const std::vector<double> d_rev = testVirialFD("H3O+(H2O)2 charged, revgfnff", hbox, false);
    g_extra = json{ { "rev_enabled", false } };
    const std::vector<double> d_plain = testVirialFD("H3O+(H2O)2 charged, gfnff", hbox, false);
    for (size_t k = 0; k < std::min(d_rev.size(), d_plain.size()); ++k) {
        const double r = std::abs(d_rev[k] - d_plain[k]) / 3.0;  // |Xi| ~ 3-10 Eh here
        std::printf("  mode %zu: (Xi_an - Xi_FD) revgfnff %.6e gfnff %.6e Eh\n", k, d_rev[k], d_plain[k]);
        check(r <= 1e-6, "charged box mode " + std::to_string(k) + ": |dXi_rev - dXi_gfnff| / 3 Eh", r, 1e-6);
    }
    g_extra = json::object();
    testLatticeShift("H3O+(H2O)2 in H2O box (charge +1)", hbox, 0, 10);
    testVacuumCell("H3O+(H2O)2 (charge +1)", hydroniumWater2());
    std::printf("%s: %d of %d checks failed\n", g_failures == 0 ? "PASS" : "FAIL", g_failures, g_checks);
    return g_failures == 0 ? 0 : 1;
}
