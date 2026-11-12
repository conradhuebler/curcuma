/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * hb_qassist (charge-assisted H-bond term, default auto = on for revgfnff) in an orthorhombic periodic cell with an
 * ion - Claude Generated (Nov 12, 2026). docs/REV_GFNFF_ANION_HB.md sections 2, 4 and 9 (virial never FD-checked).
 * Pattern of test_gfnff_ion_q2 and test_gfnff_hb_cooperativity.
 *
 * Systems: WATER27 (GMTKN55) OHmH2O4c4 (OH-(H2O)4, charge -1) and H3OpH2O3 (H3O+(H2O)3, charge +1), coordinates copied
 * from the GMTKN55 geometry files (not minima of GFN-FF); each in a 24 x 25 x 26 A cell (14 A is refused: cutoffs above L/2), shifted along x and wrapped
 * atom by atom so that one ion-water donor/acceptor pair H...B straddles the x face (minimum image in the term).
 * Method revgfnff as createNativeGfnff presets it; hb_update_force_every 1 as test_revgfnff_pbc; fixed Ewald parameters
 * and an absolute D4 cutoff under the strain (as pbc_virial). Two charge placements: frag_charge_model default
 * (ensemble) in the file atom order, and frag_charge_model reference with the ion moved to the front. reference puts
 * the net charge on the fragment of atom 1; in the GMTKN55 order atom 1 is a water atom, the ion then carries no
 * excess charge and hb_qassist lists no triple (found here, Nov 12, 2026).
 * (0) probe: the plain revgfnff preset (no test-specific keys) with the charged cell: runs or is refused (printed).
 * (a) the term is active (E_hbq != 0) with auto, auto == on bitwise, E_tot(on) - E_tot(off) = E_hbq (relative 1e-12).
 * (b) FD of the gradient (h = 1e-4, 2e-4 A, Richardson, every displaced geometry a fresh instance):
 *     total with the term on <= 1e-6 max|g|; the term isolated (g_on - g_off against FD of E_on - E_off) <= 1e-6 max|g_term|.
 * (c) virial FD, strain modes isotropic, xx, yy, zz (eps 1e-5, 2e-5, Richardson): the term component Xi_hbq against FD
 *     of E_hbq, and Xi_tot(on) - Xi_tot(off) against FD of E_on - E_off; relative 1e-8. The total virial of the charged
 *     cell is printed only (pre-existing charged-cell gap, vault note 'Virial in geladener periodischer Zelle (GFN-FF)').
 * (d) the term virial with 4 threads equals 1 thread to 1e-12 relative.
 * Not tested: triclinic cells, GPU (term is CPU only), MD/NPT, ion in a water box (only the cluster in vacuum space).
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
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
    std::printf("  [%s] %-92s %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", what.c_str(), value, limit);
    if (!ok)
        ++g_failures;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;
static const Eigen::Vector3d kCell(24.0, 25.0, 26.0);  // Angstrom; L_min/2 must exceed the 21.2 Bohr HB search radius (a 14 A cell is refused)

/// GMTKN55 WATER27 OHmH2O4c4.xyz (charge -1)
static Mol hydroxideWater4()
{
    Mol m;
    m.m_atoms = { 1, 1, 1, 1, 8, 1, 8, 8, 8, 8, 1, 1, 1, 1 };
    const double x[14][3] = { { -0.02679180, 1.58182510, 0.28342490 }, { 1.58182510, 0.02679180, 0.28342490 },
        { 0.02679180, -1.58182510, 0.28342490 }, { -1.58182510, -0.02679180, 0.28342490 }, { 0.0, 0.0, 0.95789990 },
        { 0.0, 0.0, 1.91770350 }, { 0.03141990, 2.41856640, -0.25299050 }, { 2.41856640, -0.03141990, -0.25299050 },
        { -0.03141990, -2.41856640, -0.25299050 }, { -2.41856640, 0.03141990, -0.25299050 },
        { 0.84304800, 2.27852250, -0.74933530 }, { 2.27852250, -0.84304800, -0.74933530 },
        { -0.84304800, -2.27852250, -0.74933530 }, { -2.27852250, 0.84304800, -0.74933530 } };
    m.m_geometry = Geometry(14, 3);
    for (int i = 0; i < 14; ++i)
        for (int k = 0; k < 3; ++k)
            m.m_geometry(i, k) = x[i][k];
    m.m_charge = -1;
    return m;
}

/// GMTKN55 WATER27 H3OpH2O3.xyz (charge +1)
static Mol hydroniumWater3()
{
    Mol m;
    m.m_atoms = { 8, 1, 1, 8, 1, 1, 8, 1, 1, 8, 1, 1, 1 };
    const double x[13][3] = { { 0.44885520, 2.45066090, -0.11283800 }, { 0.53656450, 3.10823640, 0.58583670 },
        { 0.95873670, 2.76786080, -0.86572500 }, { -2.34676220, -0.83661050, -0.11283800 },
        { -2.87640610, -0.55364000, -0.86572500 }, { -2.96009390, -1.08943970, 0.58583670 },
        { 1.89790700, -1.61405050, -0.11283800 }, { 2.42352940, -2.01879660, 0.58583670 },
        { 1.91766940, -2.21422070, -0.86572500 }, { 0.0, 0.0, 0.49803720 }, { 0.72067380, -0.65864520, 0.22671390 },
        { 0.21006660, 0.95344440, 0.22671390 }, { -0.93074030, -0.29479920, 0.22671390 } };
    m.m_geometry = Geometry(13, 3);
    for (int i = 0; i < 13; ++i)
        for (int k = 0; k < 3; ++k)
            m.m_geometry(i, k) = x[i][k];
    m.m_charge = 1;
    return m;
}

/// put the cluster in the cell: shift (sx, centre y, centre z) and wrap every atom into [0, L)
static Mol inCell(Mol m, double sx)
{
    m.m_number_atoms = static_cast<int>(m.m_atoms.size());
    m.m_spin = 0;
    m.m_has_pbc = true;
    m.m_unit_cell = kCell.asDiagonal();
    const Eigen::Vector3d shift(sx, 0.5 * kCell(1), 0.5 * kCell(2));
    for (int i = 0; i < m.m_number_atoms; ++i)
        for (int k = 0; k < 3; ++k) {
            const double v = m.m_geometry(i, k) + shift(k);
            m.m_geometry(i, k) = v - kCell(k) * std::floor(v / kCell(k));
        }
    return m;
}

/// revgfnff preset of createNativeGfnff (method_factory.cpp)
static json revPreset()
{
    json c = json::object();
    c["verbosity"] = 0;
    c["threads"] = 1;
    c["rev_enabled"] = true;
    c["react_valence_cap"] = false;
    c["react_refractory_scans"] = 0;
    c["react_exchange_scans"] = 0;
    c["react_check_every"] = 1;
    c["inversion_role_rule"] = "orbit";
    c["cache_topology"] = false;
    return c;
}

/// mode: "" = no key (auto), "on", "off"
static std::string g_frag;  ///< "" = frag_charge_model default (ensemble)

static json config(const std::string& mode, int threads = 1)
{
    json c = revPreset();
    c["threads"] = threads;
    c["hb_update_force_every"] = 1;
    c["hb_min_pair_energy_eh"] = 0.0;
    if (!g_frag.empty())
        c["frag_charge_model"] = g_frag;
    const double Lmin = kCell.minCoeff() * A2B;
    const double rc = std::min(19.0, 0.5 * Lmin - 0.3);
    c["eeq_ewald_tol"] = 1e-14;
    c["ewald_tolerance"] = 1e-14;
    c["ewald_alpha"] = rc < 12.0 ? 0.45 : 0.32;
    c["ewald_r_cut"] = rc;
    c["dispersion_cutoff_bohr"] = rc;
    if (!mode.empty())
        c["hb_qassist"] = mode;
    return c;
}

struct Res {
    bool ok = false;
    double e = 0, ehbq = 0;
    Matrix g;  // Eh/Bohr
    Eigen::Matrix3d xi_hbq = Eigen::Matrix3d::Zero(), xi_tot = Eigen::Matrix3d::Zero();
    std::string err;
};

static Res eval(const Mol& m, const json& cfg, bool gradient, bool virial = false)
{
    Res r;
    try {
        GFNFF ff(cfg);
        if (virial)
            ff.setWantVirial(true);
        if (!ff.InitialiseMolecule(m)) {
            r.err = "InitialiseMolecule returned false";
            return r;
        }
        r.e = ff.Calculation(gradient || virial);
        r.ehbq = ff.HBQAssistEnergy();
        if (gradient || virial)
            r.g = ff.Gradient();  // Eh/Bohr; the ensemble blend (frag_charge_model default) lives here, not in getWorkspace()
        if (virial && ff.virialComponents()) {
            r.xi_hbq = ff.virialComponents()->hbq;
            r.xi_tot = ff.virialComponents()->total();
        }
        r.ok = std::isfinite(r.e);
        if (!r.ok)
            r.err = "non-finite energy";
    } catch (const std::exception& e) {
        r.err = e.what();
    }
    return r;
}

/// mode 0 isotropic, 1..3 uniaxial along x, y, z (orthorhombic cell stays orthorhombic)
static Mol strained(const Mol& m, int mode, double eps)
{
    Mol s = m;
    for (int k = 0; k < 3; ++k)
        if (mode == 0 || mode == k + 1) {
            s.m_geometry.col(k) *= (1.0 + eps);
            s.m_unit_cell(k, k) *= (1.0 + eps);
        }
    return s;
}

static double modeValue(const Eigen::Matrix3d& xi, int mode) { return mode == 0 ? xi.trace() : xi(mode - 1, mode - 1); }

static void testSystem(const char* label, const Mol& m)
{
    std::printf("%s (%d atoms, charge %+d, cell %.0f x %.0f x %.0f A, frag_charge_model %s)\n", label, m.m_number_atoms,
        m.m_charge, kCell(0), kCell(1), kCell(2), g_frag.empty() ? "default" : g_frag.c_str());
    // the geometry tears an ion-water contact across the x face: count atom pairs with |dx| > L/2 but a minimum-image
    // distance below 2.0 A (an H...B contact or an O-H bond)
    int crossing = 0;
    for (int i = 0; i < m.m_number_atoms; ++i)
        for (int j = i + 1; j < m.m_number_atoms; ++j) {
            Eigen::Vector3d d = (m.m_geometry.row(i) - m.m_geometry.row(j)).transpose();
            const bool torn = std::abs(d(0)) > 0.5 * kCell(0);
            for (int k = 0; k < 3; ++k)
                d(k) -= kCell(k) * std::rint(d(k) / kCell(k));
            if (torn && d.norm() < 2.0)
                ++crossing;
        }
    check(crossing > 0, std::string(label) + ": contacts across the x face (count)", crossing, 1);
    // (0) probe: the plain preset
    {
        const Res p = eval(m, revPreset(), true);
        if (p.ok)
            std::printf("  (0) plain revgfnff preset (frag_charge_model default, Ewald defaults) in the charged cell: runs, E %.10f Eh, E_hbq %.6e Eh\n", p.e, p.ehbq);
        else
            std::printf("  (0) plain revgfnff preset in the charged cell: REFUSED / failed: %s\n", p.err.c_str());
    }
    const Res a = eval(m, config(""), true);
    const Res on = eval(m, config("on"), true);
    const Res off = eval(m, config("off"), true);
    if (!a.ok || !on.ok || !off.ok) {
        std::printf("  instance failed: auto '%s' on '%s' off '%s'\n", a.err.c_str(), on.err.c_str(), off.err.c_str());
        check(false, std::string(label) + ": instances", 0, 0);
        return;
    }
    // ensemble (frag_charge_model default): the blend is formed from variant instances; HBQAssistEnergy() reads the
    // master workspace only (here the reference placement), so the term is identified by E_on - E_off alone
    const bool ensemble = g_frag.empty();
    std::printf("  E_tot on %.12f off %.12f Eh, E_on - E_off %.9e Eh (%.4f kcal/mol), E_hbq(master workspace) %.9e Eh\n", on.e,
        off.e, on.e - off.e, (on.e - off.e) * CurcumaUnit::Energy::HARTREE_TO_KCALMOL, on.ehbq);
    check(on.e - off.e < -1e-4, std::string(label) + ": (a) term active: E_on - E_off < -1e-4 Eh", on.e - off.e, -1e-4);
    check(a.e == on.e && (a.g - on.g).cwiseAbs().maxCoeff() == 0.0, std::string(label) + ": (a) auto == on, energy and gradient bitwise", std::abs(a.e - on.e), 0.0);
    if (!ensemble) {
        const double didE = std::abs((on.e - off.e) - on.ehbq) / std::abs(on.ehbq);
        check(on.ehbq != 0.0 && off.ehbq == 0.0 && didE <= 1e-12, std::string(label) + ": (a) E_on - E_off = E_hbq (relative to E_hbq)", didE, 1e-12);
    }

    // (b) gradient FD
    const json cfg_on = config("on"), cfg_off = config("off");
    const double h = 1e-4;
    const double st[4] = { -2 * h, -h, h, 2 * h };
    double gmax = 0, err = 0, tmax = 0, terr = 0;
    const Matrix gterm = on.g - off.g;
    for (int i = 0; i < m.m_number_atoms; ++i)
        for (int c = 0; c < 3; ++c) {
            double eo[4], ef[4];
            for (int s = 0; s < 4; ++s) {
                Mol d = m;
                d.m_geometry(i, c) += st[s];
                eo[s] = eval(d, cfg_on, false).e;
                ef[s] = eval(d, cfg_off, false).e;
            }
            auto rich = [&](const double* e) {
                const double f1 = (e[2] - e[1]) / (2 * h), f2 = (e[3] - e[0]) / (4 * h);
                return (4 * f1 - f2) / 3;
            };
            const double r_on = rich(eo);
            double ed[4];
            for (int s = 0; s < 4; ++s)
                ed[s] = eo[s] - ef[s];
            const double r_t = rich(ed);
            gmax = std::max(gmax, std::abs(r_on));
            err = std::max(err, std::abs(on.g(i, c) * A2B - r_on));
            tmax = std::max(tmax, std::abs(r_t));
            terr = std::max(terr, std::abs(gterm(i, c) * A2B - r_t));
        }
    std::printf("  (b) FD total: max|g| %.4e Eh/A, max dev %.3e Eh/A; term: max|g| %.4e Eh/A, max dev %.3e Eh/A (n = %d components)\n",
        gmax, err, tmax, terr, 3 * m.m_number_atoms);
    check(err <= 1e-6 * gmax, std::string(label) + ": (b) FD gate of the total gradient, term on (rel. to max|g|)", err / gmax, 1e-6);
    check(tmax > 0 && terr <= 1e-6 * tmax, std::string(label) + ": (b) FD gate of the term gradient g_on - g_off (rel. to max|g_term|)", terr / std::max(tmax, 1e-300), 1e-6);

    // (c) virial FD; with the ensemble the virial is refused (GFNFF::virialUnavailableReason)
    if (ensemble) {
        const Res vr = eval(m, config("on"), true, true);
        const bool refused = !vr.ok && vr.err.find("ensemble") != std::string::npos;
        std::printf("  (c) virial with frag_charge_model default: %s%s\n", refused ? "refused: " : "NOT refused ", vr.err.c_str());
        check(refused, std::string(label) + ": (c) virial refused with a clear message (ensemble, charged cell)", refused ? 0.0 : 1.0, 0.0);
        return;
    }
    const Res von = eval(m, config("on"), true, true);
    const Res voff = eval(m, config("off"), true, true);
    if (!von.ok || !voff.ok) {
        check(false, std::string(label) + ": virial instances", 0, 0);
        return;
    }
    const double eps[4] = { -2e-5, -1e-5, 1e-5, 2e-5 };
    const char* names[4] = { "iso (trace)", "xx", "yy", "zz" };
    for (int mode = 0; mode < 4; ++mode) {
        double eq[4], et[4], eto[4];
        bool ok = true;
        for (int s = 0; s < 4; ++s) {
            const Mol ms = strained(m, mode, eps[s]);
            const Res ro = eval(ms, cfg_on, false), rf = eval(ms, cfg_off, false);
            ok = ok && ro.ok && rf.ok;
            eq[s] = ro.ehbq;
            et[s] = ro.e - rf.e;
            eto[s] = ro.e;
        }
        if (!ok) {
            check(false, std::string(label) + ": strained instances", 0, 0);
            continue;
        }
        auto rich = [&](const double* e) {
            const double f1 = -(e[2] - e[1]) / 2e-5, f2 = -(e[3] - e[0]) / 4e-5;
            return (4 * f1 - f2) / 3;
        };
        const double fq = rich(eq), ft = rich(et), fto = rich(eto);
        const double xq = modeValue(von.xi_hbq, mode), xt = modeValue(von.xi_tot - voff.xi_tot, mode), xto = modeValue(von.xi_tot, mode);
        std::printf("  (c) %-11s Xi_hbq %.12e FD %.12e | dXi_tot(on-off) %.12e FD %.12e | Xi_tot(on) %.9e FD %.9e (print only) Eh\n",
            names[mode], xq, fq, xt, ft, xto, fto);
        const double rq = std::abs(xq - fq) / std::max(std::abs(fq), 1e-10);
        const double rt = std::abs(xt - ft) / std::max(std::abs(ft), 1e-10);
        check(rq <= 1e-8, std::string(label) + ": (c) " + names[mode] + ": Xi_hbq vs FD of E_hbq (relative)", rq, 1e-8);
        check(rt <= 1e-8, std::string(label) + ": (c) " + names[mode] + ": Xi_tot(on) - Xi_tot(off) vs FD of E_on - E_off (relative)", rt, 1e-8);
    }
    // (d) threads
    const Res v4 = eval(m, config("on", 4), true, true);
    const double dth = v4.ok ? (v4.xi_hbq - von.xi_hbq).cwiseAbs().maxCoeff() / von.xi_hbq.cwiseAbs().maxCoeff() : 1.0;
    check(v4.ok && dth <= 1e-12, std::string(label) + ": (d) Xi_hbq 4 threads == 1 thread (relative)", dth, 1e-12);
}

/// move the listed atoms (the ion) to the front, keep the order of the rest
static Mol ionFirst(const Mol& m, const std::vector<int>& ion)
{
    std::vector<int> order = ion;
    for (int i = 0; i < static_cast<int>(m.m_atoms.size()); ++i)
        if (std::find(ion.begin(), ion.end(), i) == ion.end())
            order.push_back(i);
    Mol r = m;
    for (size_t k = 0; k < order.size(); ++k) {
        r.m_atoms[k] = m.m_atoms[order[k]];
        r.m_geometry.row(k) = m.m_geometry.row(order[k]);
    }
    return r;
}

int main()
{
    CurcumaLogger::set_verbosity(0);
    // OH-: shift +1 A in x, so the water at x = -2.42 and its donor H wrap to the far face; acceptor O(ion) at x = 1.0
    testSystem("OH-(H2O)4 (WATER27 OHmH2O4c4)", inCell(hydroxideWater4(), 1.0));
    // H3O+: shift +1 A in x, so the donor H at x = -0.93 + 1 stays and its acceptor water O at x = -2.35 + 1 wraps
    testSystem("H3O+(H2O)3 (WATER27 H3OpH2O3)", inCell(hydroniumWater3(), 1.0));
    g_frag = "reference";  // ion first: the reference placement puts the charge on the ion
    testSystem("OH-(H2O)4, ion first", inCell(ionFirst(hydroxideWater4(), { 4, 5 }), 1.0));
    testSystem("H3O+(H2O)3, ion first", inCell(ionFirst(hydroniumWater3(), { 9, 10, 11, 12 }), 1.0));
    std::printf("%s: %d failure(s)\n", g_failures ? "FAILED" : "PASSED", g_failures);
    return g_failures ? 1 : 0;
}
