/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * GFN-FF with skewed (non-orthorhombic) periodic cells, CPU short-range terms - Claude Generated (Dec 2026,
 * stage 1 of docs/GFNFF_TRICLINIC_PLAN_2026-12.md).
 *
 * Coulomb and EEQ of a skewed cell are not periodic yet (coulomb_ewald false is required, stage 2), so the
 * supercell test T2 runs with coulomb false; every other check uses the full method with coulomb_ewald false.
 *
 * The default D4 evaluation radius is capped just below w_min/2 of the engine cell, so cells with other widths are
 * compared with dispersion_cutoff_bohr 22 (D4 pair term and homogeneous tail beyond 22 Bohr).
 * T1 the orthorhombic box written skewed, (a, b + a, c): the reduction returns the box, energy and gradient
 *    bitwise equal to the box; the forced general path (dev_cell_general) on the box within 1e-10 Eh and
 *    1e-9 Eh/Bohr; a genuinely skewed cell given in the non-reduced basis (a, b, c + a) with dev_cell_reduce
 *    false against the reduced default within the same limits; the non-reduced basis of the box, whose
 *    width is below twice the cutoffs, is refused with dev_cell_reduce false.
 * T2 real skew against its rectangular supercell: the skewed cell (Lx,0,0), (Lx/2,Ly,0), (0,0,Lz) with N atoms
 *    holds the lattice of the box (Lx, 2Ly, Lz) with index 2 (2b - a = (0, 2Ly, 0)), so the box filled with the
 *    atoms x_i and x_i + b gives E_box = 2 E_skew per term and the same gradient for each copy (1e-10 Eh,
 *    1e-9 Eh/Bohr; the box runs the orthorhombic code, the skewed cell the general one). All pairs and the
 *    cell list, 1 and 4 threads.
 * T3 dev_cell_general on orthorhombic boxes (water box, caffeine on a corner), every term, relative 1e-11.
 * T4 central finite difference (h = 2e-4 and 1e-4 A) of the fully assembled gradient (coulomb_ewald false: plain
 *    Coulomb) on a triclinic water cell (300 atoms, a = 52, b = 54, c = 56 Bohr, 78/82/68 deg), the 10 atoms nearest
 *    a face, 30 coordinates; the Richardson value (4 FD(h/2) - FD(h))/3 within 1e-8 Eh/A and the plain error falling
 *    quadratically (the plain FD at h = 1e-4 A is 2e-8 Eh/A off from its h^2 term alone).
 * T5 (coulomb false) lattice translations of single molecules by integer combinations of the user cell, and an
 *    atom-wise wrap into the cell (torn molecules): energy and gradient unchanged (1e-10 Eh, 1e-9 Eh/Bohr; for the torn
 *    input without BATM, which uses plain distances in every cell shape, printed separately); cell list and all
 *    pairs give the same hydrogen-bond triples, energy and gradient.
 *
 * Geometries: registry "H2O_dimer" (one water of it) and "caffeine", rotated and placed by a fixed seed.
 * Exit 0 when every check passes; each failure prints one line starting with FAIL.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "src/tools/cell_geometry.h"
#include "src/tools/pbc_utils.h"
#include "test_molecule_registry.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>

using json = nlohmann::json;

static int g_failures = 0;
static void check(bool ok, const std::string& what)
{
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok)
        ++g_failures;
}
static std::string sci(double v)
{
    char b[32];
    std::snprintf(b, sizeof(b), "%.3e", v);
    return b;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;

static Mol registryMol(const char* name)
{
    return TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo();
}

/// Cell matrix (columns = lattice vectors, Angstrom) from lengths and angles given in Bohr and degrees.
static Eigen::Matrix3d cellFromParamsBohr(double a, double b, double c, double al, double be, double ga)
{
    return PBCUtils::buildLatticeVectors(a / A2B, b / A2B, c / A2B, al, be, ga);
}

/// Shortest image of d in the cell A (Angstrom) by a search over 5^3 images after fractional rounding
/// (independent of CellGeometry; A is a nice cell with angles within 60-120 deg).
static Eigen::Vector3d bruteImage(const Eigen::Matrix3d& A, Eigen::Vector3d d)
{
    Eigen::Vector3d s = A.inverse() * d;
    for (int k = 0; k < 3; ++k)
        s[k] -= std::rint(s[k]);
    const Eigen::Vector3d d0 = A * s;
    Eigen::Vector3d best = d0;
    for (int i = -2; i <= 2; ++i)
        for (int j = -2; j <= 2; ++j)
            for (int k = -2; k <= 2; ++k) {
                const Eigen::Vector3d c = d0 + A * Eigen::Vector3d(i, j, k);
                if (c.squaredNorm() < best.squaredNorm())
                    best = c;
            }
    return best;
}

/// Random molecules (rigid, random orientation) in the cell A (Angstrom): `ncaff` caffeines (rotated and displaced by
/// up to 0.05 A per atom, so inversions are not flat) and `nwat` waters, every heavy-atom pair at least `dmin` A apart
/// at its minimum image. Molecules are placed intact around a random point of the cell, so atoms may stick out.
static Mol packCell(const Eigen::Matrix3d& A, int nwat, int ncaff, unsigned seed, double dmin = 2.9)
{
    const Mol d = registryMol("H2O_dimer");
    const Mol caf = registryMol("caffeine");
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_real_distribution<double> du(-0.05, 0.05);
    Mol m = d;
    m.m_atoms.clear();
    std::vector<Eigen::Vector3d> pos;
    std::vector<int> Z;
    std::vector<Eigen::Vector3d> heavy;
    auto place = [&](const Mol& unit, int nat, bool distort) -> bool {
        Eigen::Matrix<double, Eigen::Dynamic, 3> w(nat, 3);
        const Eigen::RowVector3d c = unit.m_geometry.topRows(nat).colwise().mean();
        for (int i = 0; i < nat; ++i)
            w.row(i) = unit.m_geometry.row(i) - c;
        for (int tries = 0; tries < 20000; ++tries) {
            const Eigen::Vector3d p = A * Eigen::Vector3d(u(rng), u(rng), u(rng));
            Eigen::Quaterniond q(u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5);
            q.normalize();
            const Eigen::Matrix3d R = q.toRotationMatrix();
            std::vector<Eigen::Vector3d> x(nat);
            bool ok = true;
            for (int i = 0; i < nat && ok; ++i) {
                x[i] = p + R * w.row(i).transpose();
                if (distort)
                    for (int k = 0; k < 3; ++k)
                        x[i][k] += du(rng);
                if (unit.m_atoms[i] == 1)
                    continue;
                for (const auto& h : heavy)
                    if (bruteImage(A, x[i] - h).norm() < dmin) {
                        ok = false;
                        break;
                    }
            }
            if (!ok)
                continue;
            for (int i = 0; i < nat; ++i) {
                pos.push_back(x[i]);
                Z.push_back(unit.m_atoms[i]);
                if (unit.m_atoms[i] != 1)
                    heavy.push_back(x[i]);
            }
            return true;
        }
        return false;
    };
    int placed = 0;
    for (int k = 0; k < ncaff; ++k)
        placed += place(caf, caf.m_number_atoms, true);
    for (int k = 0; k < nwat; ++k)
        placed += place(d, 3, false);
    check(placed == nwat + ncaff, "packCell placed all " + std::to_string(nwat + ncaff) + " molecules");
    m.m_number_atoms = static_cast<int>(pos.size());
    m.m_geometry = Geometry(m.m_number_atoms, 3);
    for (int i = 0; i < m.m_number_atoms; ++i) {
        m.m_geometry.row(i) = pos[i].transpose();
        m.m_atoms.push_back(Z[i]);
    }
    m.m_charge = 0;
    m.m_has_pbc = true;
    m.m_unit_cell = A;
    return m;
}

static json config(int threads, const json& extra)
{
    json c = json::object();
    c["verbosity"] = 0;
    c["threads"] = threads;
    c["cache_topology"] = false;
    c["coulomb_ewald"] = false;  // stage 1: a skewed cell has no periodic Coulomb/EEQ yet
    for (auto it = extra.begin(); it != extra.end(); ++it)
        c[it.key()] = it.value();
    return c;
}

struct Terms {
    static constexpr int K = 15;
    double v[K] = {};
};
static const char* kNames[Terms::K] = { "total", "bond", "angle", "torsion", "inversion", "sTors", "bonded rep", "non-bonded rep",
    "dispersion", "D4 tail", "HB", "XB", "Coulomb", "BATM", "ATM" };

using Triple = std::tuple<int, int, int>;

struct Result {
    bool ok = false;
    Terms t;
    Matrix grad;       // Eh/Bohr
    Matrix grad_batm;  // Eh/Bohr, BATM component (workspace)
    std::set<Triple> hbs;
};

struct Instance {
    std::unique_ptr<GFNFF> ff;
    bool ok = false;
    std::string error;
    Instance(const Mol& mol, const json& c)
    {
        try {
            ff = std::make_unique<GFNFF>(c);
            ok = ff->InitialiseMolecule(mol);
            if (ok && ff->getWorkspace())
                ff->getWorkspace()->setStoreGradientComponents(true);
        } catch (const std::exception& e) {
            error = e.what();
            ok = false;
        }
    }
    Result evaluate(const Geometry& g_ang, bool gradient)
    {
        Result r;
        ff->UpdateMolecule(g_ang);
        r.t.v[0] = ff->Calculation(gradient);
        r.t.v[1] = ff->BondEnergy();
        r.t.v[2] = ff->AngleEnergy();
        r.t.v[3] = ff->DihedralEnergy();
        r.t.v[4] = ff->InversionEnergy();
        r.t.v[5] = ff->STorsEnergy();
        r.t.v[6] = ff->BondedRepulsionEnergy();
        r.t.v[7] = ff->NonbondedRepulsionEnergy();
        r.t.v[8] = ff->DispersionEnergy();
        r.t.v[9] = ff->DispersionTailEnergy();
        r.t.v[10] = ff->HydrogenBondEnergy();
        r.t.v[11] = ff->HalogenBondEnergy();
        r.t.v[12] = ff->CoulombEnergy();
        r.t.v[13] = ff->BatmEnergy();
        r.t.v[14] = ff->ATMEnergy();
        if (gradient) {
            r.grad = ff->Gradient();
            if (ff->getWorkspace())
                r.grad_batm = ff->getWorkspace()->gradientBATM();
        }
        for (const auto& h : ff->getLastHBonds())
            r.hbs.insert({ std::min(h.i, h.k), h.j, std::max(h.i, h.k) });  // A and B unordered
        r.ok = std::isfinite(r.t.v[0]);
        return r;
    }
};

static Result runOnce(const Mol& mol, const json& c, bool gradient = true, std::string* error = nullptr)
{
    Instance inst(mol, c);
    if (!inst.ok) {
        if (error)
            *error = inst.error;
        return Result();
    }
    return inst.evaluate(mol.m_geometry, gradient);
}

static double maxAbs(const Matrix& a, const Matrix& b)
{
    if (a.rows() != b.rows() || a.cols() != b.cols())
        return 1e300;
    return a.rows() ? (a - b).cwiseAbs().maxCoeff() : 0.0;
}
static double maxTermDiff(const Terms& a, const Terms& b, double scale_b = 1.0, int* which = nullptr)
{
    double d = 0.0;
    for (int k = 0; k < Terms::K; ++k) {
        const double x = std::abs(a.v[k] - scale_b * b.v[k]);
        if (x > d) {
            d = x;
            if (which)
                *which = k;
        }
    }
    return d;
}
static void printTermDiffs(const char* label, const Terms& a, const Terms& b)
{
    std::printf("     %s per term:", label);
    for (int k = 0; k < Terms::K; ++k)
        std::printf(" %s %.2e;", kNames[k], std::abs(a.v[k] - b.v[k]));
    std::printf("\n");
}
static bool bitwiseEqual(const Result& a, const Result& b)
{
    for (int k = 0; k < Terms::K; ++k)
        if (!(a.t.v[k] == b.t.v[k]))
            return false;
    return a.grad.rows() == b.grad.rows() && (a.grad.rows() == 0 || (a.grad.array() == b.grad.array()).all());
}

// ---------------------------------------------------------------------------------------------
// T1: box written skewed, forced general path, non-reduced input
static void testT1()
{
    std::printf("\n== T1: box written skewed, dev_cell_general, dev_cell_reduce false ==\n");
    const double Lx = 46.5 / A2B, Ly = 48.0 / A2B, Lz = 47.0 / A2B;
    Eigen::Matrix3d box = Eigen::Vector3d(Lx, Ly, Lz).asDiagonal();
    Mol m = packCell(box, 40, 1, 11);
    const Result r_box = runOnce(m, config(1, json::object()));
    check(r_box.ok, "T1 box runs");

    Mol sk = m;
    sk.m_unit_cell.col(1) = box.col(1) + box.col(0);  // (a, b + a, c): same lattice
    const Result r_sk = runOnce(sk, config(1, json::object()));
    check(r_sk.ok && bitwiseEqual(r_box, r_sk),
        "T1 (a, b + a, c) reduces to the box: every term and the gradient bitwise equal (|dE| " + sci(std::abs(r_box.t.v[0] - r_sk.t.v[0]))
            + ", max|dG| " + sci(maxAbs(r_box.grad, r_sk.grad)) + ")");

    json gen = json::object();
    gen["dev_cell_general"] = true;
    const Result r_gen = runOnce(m, config(1, gen));
    int w = 0;
    const double de = maxTermDiff(r_box.t, r_gen.t, 1.0, &w), dg = maxAbs(r_box.grad, r_gen.grad);
    check(r_gen.ok && de < 1e-10 && dg < 1e-9,
        "T1 box with dev_cell_general: max |dE| per term " + sci(de) + " Eh (" + kNames[w] + ", limit 1e-10), max |dG| " + sci(dg)
            + " Eh/Bohr (limit 1e-9)");
    const bool same_bits = bitwiseEqual(r_box, r_gen);
    std::printf("     (general path on the box bitwise equal to the orthorhombic path: %s)\n", same_bits ? "yes" : "no");

    json nored = json::object();
    nored["dev_cell_reduce"] = false;
    // the default D4 evaluation radius is capped just below w_min/2 of the ENGINE cell, which differs between the
    // reduced and the given basis (52.3 vs 47.8 Bohr here: 2.2e-5 Eh in the pair term); a fixed radius compares the code
    json fixd = json::object();
    fixd["dispersion_cutoff_bohr"] = 22.0;
    json nored_fixd = nored;
    nored_fixd["dispersion_cutoff_bohr"] = 22.0;
    std::string err;
    const Result r_nr = runOnce(sk, config(1, nored), false, &err);
    check(!r_nr.ok && err.find("w_min/2") != std::string::npos,
        "T1 non-reduced (a, b + a, c) of the box with dev_cell_reduce false is refused by the cutoff check (w_min/2 in the message)");

    // genuinely skewed cell, input basis (a, b, c + a), reduced by default; with dev_cell_reduce false kept as given
    const Eigen::Matrix3d G = cellFromParamsBohr(54, 54, 130, 84, 86, 76);
    Mol g = packCell(G, 60, 1, 12);
    Mol g_in = g;
    g_in.m_unit_cell.col(2) = G.col(2) + G.col(0);
    std::string e1, e2;
    const Result r_red = runOnce(g_in, config(1, fixd), true, &e1);
    const Result r_keep = runOnce(g_in, config(1, nored_fixd), true, &e2);
    const Result r_g = runOnce(g, config(1, fixd));
    if (!r_red.ok)
        std::printf("     reduced run: %s\n", e1.c_str());
    if (!r_keep.ok)
        std::printf("     non-reduced run: %s\n", e2.c_str());
    const double de2 = maxTermDiff(r_red.t, r_keep.t, 1.0, &w), dg2 = maxAbs(r_red.grad, r_keep.grad);
    check(r_red.ok && r_keep.ok && de2 < 1e-10 && dg2 < 1e-9,
        "T1 triclinic (a, b, c + a), dispersion_cutoff_bohr 22: reduced vs dev_cell_reduce false: max |dE| per term " + sci(de2) + " Eh (" + kNames[w] + "), max |dG| "
            + sci(dg2) + " Eh/Bohr");
    const double de3 = maxTermDiff(r_red.t, r_g.t), dg3 = maxAbs(r_red.grad, r_g.grad);
    check(r_g.ok && de3 < 1e-10 && dg3 < 1e-9,
        "T1 triclinic (a, b, c + a) vs (a, b, c) input: max |dE| per term " + sci(de3) + " Eh, max |dG| " + sci(dg3) + " Eh/Bohr");
    double gmax = r_g.grad.rows() ? r_g.grad.cwiseAbs().maxCoeff() : 0.0;
    std::printf("     triclinic cell: %d atoms, E = %.10f Eh, max |G| %.3e Eh/Bohr\n", g.m_number_atoms, r_g.t.v[0], gmax);
}

// ---------------------------------------------------------------------------------------------
// T2: skewed cell against its rectangular index-2 supercell
static void testT2()
{
    std::printf("\n== T2: skewed cell (Lx,0,0), (Lx/2,Ly,0), (0,0,Lz) vs box (Lx, 2 Ly, Lz) with two copies ==\n");
    const double Lx = 52.0 / A2B, Ly = 50.0 / A2B, Lz = 48.0 / A2B;
    Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
    S(0, 0) = Lx;
    S(0, 1) = 0.5 * Lx;
    S(1, 1) = Ly;
    S(2, 2) = Lz;
    const Mol cell = packCell(S, 50, 1, 21);
    const int N = cell.m_number_atoms;
    Mol sup = cell;
    sup.m_geometry = Geometry(2 * N, 3);
    sup.m_atoms.clear();
    for (int c = 0; c < 2; ++c)
        for (int i = 0; i < N; ++i) {
            sup.m_geometry.row(c * N + i) = cell.m_geometry.row(i) + c * S.col(1).transpose();
            sup.m_atoms.push_back(cell.m_atoms[i]);
        }
    sup.m_number_atoms = 2 * N;
    sup.m_unit_cell = Eigen::Vector3d(Lx, 2.0 * Ly, Lz).asDiagonal();
    std::printf("     %d atoms in the skewed cell, %d in the box\n", N, 2 * N);

    for (int variant = 0; variant < 3; ++variant) {
        json e = json::object();
        e["coulomb"] = false;  // Coulomb/EEQ of a skewed cell are not periodic before stage 2
        // one D4 radius for both cells: the default is capped below w_min/2 (46.1 Bohr skewed, 48 Bohr box)
        e["dispersion_cutoff_bohr"] = 22.0;
        int threads = 1;
        const char* label = "all pairs, 1 thread";
        if (variant == 1) {
            e["nb_cell_list_min_atoms"] = 0;
            label = "cell list, 1 thread";
        } else if (variant == 2) {
            e["nb_cell_list_min_atoms"] = 0;
            threads = 4;
            label = "cell list, 4 threads";
        }
        const Result rs = runOnce(cell, config(threads, e));
        const Result rb = runOnce(sup, config(threads, e));
        if (!rs.ok || !rb.ok) {
            check(false, std::string("T2 runs (") + label + ")");
            continue;
        }
        int w = 0;
        const double de = maxTermDiff(rb.t, rs.t, 2.0, &w);
        const double dg = std::max(maxAbs(rs.grad, rb.grad.topRows(N)), maxAbs(rs.grad, rb.grad.bottomRows(N)));
        check(de < 1e-10 && dg < 1e-9,
            std::string("T2 (") + label + "): max |E_box - 2 E_skew| per term " + sci(de) + " Eh (" + kNames[w] + ", limit 1e-10), max |dG| per copy "
                + sci(dg) + " Eh/Bohr (limit 1e-9)");
        if (variant == 0) {
            std::printf("     terms (skew cell, Eh):");
            for (int k = 0; k < Terms::K; ++k)
                std::printf(" %s %.8f;", kNames[k], rs.t.v[k]);
            std::printf("\n");
            check(std::abs(rs.t.v[10]) > 1e-4 && std::abs(rs.t.v[7]) > 1e-4 && std::abs(rs.t.v[8]) > 1e-4 && std::abs(rs.t.v[9]) > 1e-6,
                "T2 not vacuous: HB, non-bonded repulsion, dispersion and D4 tail are non-zero");
            // pairs across the skewed face: at least one HB triple whose atoms are not in one image of the cell
            int crossing = 0;
            for (const auto& t : rs.hbs) {
                const Eigen::Vector3d a = cell.m_geometry.row(std::get<0>(t)).transpose(), b = cell.m_geometry.row(std::get<2>(t)).transpose();
                if ((a - b).norm() > bruteImage(S, a - b).norm() + 1e-6)
                    ++crossing;
            }
            check(crossing > 0, "T2 not vacuous: " + std::to_string(crossing) + " of " + std::to_string(rs.hbs.size())
                    + " hydrogen bonds use a lattice image");
        }
    }
}

// ---------------------------------------------------------------------------------------------
// T3: dev_cell_general on orthorhombic boxes
static void testT3()
{
    std::printf("\n== T3: dev_cell_general on orthorhombic boxes ==\n");
    json gen = json::object();
    gen["dev_cell_general"] = true;
    struct Case {
        const char* label;
        Mol mol;
    };
    std::vector<Case> cases;
    cases.push_back({ "water box 46 x 47 x 49 Bohr, cell list", packCell(Eigen::Vector3d(46.0 / A2B, 47.0 / A2B, 49.0 / A2B).asDiagonal(), 80, 0, 31) });
    {
        const double L = 44.0 / A2B;
        Mol caf = packCell(Eigen::Vector3d(L, L, L).asDiagonal(), 0, 1, 32);
        const Eigen::RowVector3d c = caf.m_geometry.colwise().mean();
        for (int i = 0; i < caf.m_number_atoms; ++i)
            caf.m_geometry.row(i) -= c;  // centred on the cell corner: straddles three faces
        cases.push_back({ "caffeine on the corner of a 44 Bohr cube", caf });
    }
    for (int k = 0; k < static_cast<int>(cases.size()); ++k) {
        json e = json::object();
        if (k == 0)
            e["nb_cell_list_min_atoms"] = 0;
        json eg = gen;
        for (auto it = e.begin(); it != e.end(); ++it)
            eg[it.key()] = it.value();
        const Result a = runOnce(cases[k].mol, config(1, e));
        const Result b = runOnce(cases[k].mol, config(1, eg));
        double rel = 0.0;
        int w = 0;
        for (int t = 0; t < Terms::K; ++t) {
            const double d = std::abs(a.t.v[t] - b.t.v[t]) / std::max(1e-300, std::abs(a.t.v[t]));
            if (a.t.v[t] != 0.0 && d > rel) {
                rel = d;
                w = t;
            }
        }
        const double g = a.grad.rows() ? a.grad.cwiseAbs().maxCoeff() : 1.0;
        const double relg = maxAbs(a.grad, b.grad) / g;
        check(a.ok && b.ok && rel < 1e-11 && relg < 1e-11,
            std::string("T3 ") + cases[k].label + ": max relative term difference " + sci(rel) + " (" + kNames[w] + "), gradient "
                + sci(relg) + " of max |G| (limit 1e-11)");
    }
}

// ---------------------------------------------------------------------------------------------
// T4: finite difference of the assembled gradient on a triclinic cell
static Eigen::Matrix3d triclinicG() { return cellFromParamsBohr(52, 54, 56, 78, 82, 68); }

static void testT4()
{
    std::printf("\n== T4: central finite difference of the assembled gradient, triclinic water cell ==\n");
    const Eigen::Matrix3d G = triclinicG();
    Mol m = packCell(G, 100, 0, 41);
    // wrap atom-wise into the cell (torn molecules) so the boundary atoms are the ones next to a face
    const Eigen::Matrix3d Gi = G.inverse();
    for (int i = 0; i < m.m_number_atoms; ++i) {
        Eigen::Vector3d s = Gi * m.m_geometry.row(i).transpose();
        for (int k = 0; k < 3; ++k)
            s[k] -= std::floor(s[k]);
        m.m_geometry.row(i) = (G * s).transpose();
    }
    json fixed = json::object();
    fixed["hb_update_force_every"] = 0;  // fixed HB/XB lists between the displaced points
    Instance inst(m, config(1, fixed));
    check(inst.ok, "T4 init (" + inst.error + ")");
    if (!inst.ok)
        return;
    const Result r = inst.evaluate(m.m_geometry, true);
    // distance of each atom to the nearest face, in Angstrom (fraction times the perpendicular width)
    std::vector<std::pair<double, int>> dist;
    for (int i = 0; i < m.m_number_atoms; ++i) {
        const Eigen::Vector3d s = Gi * m.m_geometry.row(i).transpose();
        double dmin = 1e300;
        for (int k = 0; k < 3; ++k) {
            const double w = 1.0 / Gi.row(k).norm();
            dmin = std::min({ dmin, s[k] * w, (1.0 - s[k]) * w });
        }
        dist.push_back({ dmin, i });
    }
    std::sort(dist.begin(), dist.end());
    const int nfd = 10;
    const double hs[2] = { 2e-4, 1e-4 };
    double err[2] = { 0, 0 }, err_rich = 0.0, gmax = 0.0;
    std::vector<double> fd_h(3 * nfd, 0.0);
    for (int hi = 0; hi < 2; ++hi)
        for (int s = 0; s < nfd; ++s) {
            const int a = dist[s].second;
            for (int k = 0; k < 3; ++k) {
                Geometry gp = m.m_geometry, gm = m.m_geometry;
                gp(a, k) += hs[hi];
                gm(a, k) -= hs[hi];
                const double ep = inst.evaluate(gp, false).t.v[0], em = inst.evaluate(gm, false).t.v[0];
                const double fd = (ep - em) / (2.0 * hs[hi]);
                const double an = r.grad(a, k) * A2B;  // Eh/Bohr -> Eh/A
                err[hi] = std::max(err[hi], std::abs(fd - an));
                gmax = std::max(gmax, std::abs(an));
                if (hi == 0)
                    fd_h[3 * s + k] = fd;
                else  // Richardson: (4 FD(h/2) - FD(h)) / 3 removes the h^2 truncation term
                    err_rich = std::max(err_rich, std::abs((4.0 * fd - fd_h[3 * s + k]) / 3.0 - an));
            }
        }
    std::printf("     %d atoms, %d coordinates of the atoms %.3f..%.3f A from a face; max |g| %.3e Eh/A, |an - FD| %.2e (h 2e-4 A), "
                "%.2e (h 1e-4 A), %.2e (Richardson)\n",
        m.m_number_atoms, 3 * nfd, dist[0].first, dist[nfd - 1].first, gmax, err[0], err[1], err_rich);
    check(err_rich < 1e-8, "T4 FD (Richardson of h = 2e-4 and 1e-4 A) of the assembled gradient: max error " + sci(err_rich)
            + " Eh/A (limit 1e-8)");
    check(err[1] < err[0] / 3.0 || err[1] < 1e-11, "T4 FD error falls quadratically (" + sci(err[0]) + " -> " + sci(err[1]) + ")");
    check(gmax > 1e-4, "T4 gradient non-zero on the boundary atoms (" + sci(gmax) + " Eh/A)");
}

// ---------------------------------------------------------------------------------------------
// T5: lattice translations, atom-wise wrap, cell list vs all pairs
static void testT5()
{
    std::printf("\n== T5: lattice translations of single molecules, atom-wise wrap, cell list vs all pairs ==\n");
    const Eigen::Matrix3d G = triclinicG();
    const Mol m = packCell(G, 80, 1, 51);
    const int N = m.m_number_atoms;
    const int ncaf = 24;  // caffeine first (packCell order), then waters of 3 atoms
    // coulomb_ewald false leaves the Coulomb term and the Phase-2 EEQ non-periodic (plain distances, stage 2 makes them
    // periodic), so a moved or torn molecule changes them by design; T5 checks every other term with coulomb false
    json nc = json::object();
    nc["coulomb"] = false;
    const Result base = runOnce(m, config(1, nc));
    check(base.ok, "T5 base runs");

    // whole molecules moved by random lattice vectors n (|n_k| <= 2)
    Mol moved = m;
    std::mt19937 rng(77);
    std::uniform_int_distribution<int> un(-2, 2);
    int start = 0;
    while (start < N) {
        const int len = start == 0 ? ncaf : 3;
        const Eigen::Vector3d t = G * Eigen::Vector3d(un(rng), un(rng), un(rng));
        for (int i = start; i < start + len; ++i)
            moved.m_geometry.row(i) += t.transpose();
        start += len;
    }
    const Result r_mv = runOnce(moved, config(1, nc));
    int w = 0;
    double de = maxTermDiff(base.t, r_mv.t, 1.0, &w), dg = maxAbs(base.grad, r_mv.grad);
    check(r_mv.ok && de < 1e-10 && dg < 1e-9,
        "T5 molecules moved by lattice vectors: max |dE| per term " + sci(de) + " Eh (" + kNames[w] + "), max |dG| " + sci(dg) + " Eh/Bohr");

    // every atom wrapped into the cell on its own (torn molecules)
    Mol torn = m;
    const Eigen::Matrix3d Gi = G.inverse();
    int moved_atoms = 0;
    for (int i = 0; i < N; ++i) {
        Eigen::Vector3d s = Gi * torn.m_geometry.row(i).transpose();
        for (int k = 0; k < 3; ++k) {
            const double f = std::floor(s[k]);
            if (f != 0.0)
                ++moved_atoms;
            s[k] -= f;
        }
        torn.m_geometry.row(i) = (G * s).transpose();
    }
    const Result r_t = runOnce(torn, config(1, nc));
    // BATM (bonded three-body dispersion) uses plain distances in every periodic cell, orthorhombic too (out of scope of
    // the plan; whole-fragment wraps in MD keep it right): a torn molecule changes it, so it is compared separately.
    Terms a = base.t, b = r_t.t;
    a.v[0] -= a.v[13];
    b.v[0] -= b.v[13];
    a.v[13] = b.v[13] = 0.0;
    de = maxTermDiff(a, b, 1.0, &w);
    if (de >= 1e-10)
        printTermDiffs("atom-wise wrap |dE|", a, b);
    dg = (base.grad_batm.rows() == base.grad.rows() && r_t.grad_batm.rows() == r_t.grad.rows())
        ? maxAbs(base.grad - base.grad_batm, r_t.grad - r_t.grad_batm)
        : 1e300;
    check(r_t.ok && moved_atoms > 0 && de < 1e-10 && dg < 1e-9,
        "T5 atom-wise wrap (" + std::to_string(moved_atoms) + " coordinates wrapped), all terms but BATM: max |dE| per term " + sci(de)
            + " Eh (" + kNames[w] + "), max |dG - dG_BATM| " + sci(dg) + " Eh/Bohr");
    std::printf("     BATM of the torn input differs by %.3e Eh (plain distances, also in orthorhombic cells; not periodic)\n",
        std::abs(base.t.v[13] - r_t.t.v[13]));

    // cell list (nb_cell_list_min_atoms 0) against all pairs, torn input
    json cl = nc;
    cl["nb_cell_list_min_atoms"] = 0;
    const Result r_cl = runOnce(torn, config(1, cl));
    de = maxTermDiff(r_t.t, r_cl.t, 1.0, &w);
    dg = maxAbs(r_t.grad, r_cl.grad);
    check(r_cl.ok && r_cl.hbs == r_t.hbs && de < 1e-10 && dg < 1e-9,
        "T5 cell list vs all pairs: HB triples " + std::to_string(r_t.hbs.size()) + " / " + std::to_string(r_cl.hbs.size()) + " (equal sets: "
            + (r_cl.hbs == r_t.hbs ? "yes" : "no") + "), max |dE| per term " + sci(de) + " Eh (" + kNames[w]
            + "), max |dG| " + sci(dg) + " Eh/Bohr");
}

int main(int argc, char** argv)
{
    CurcumaLogger::set_verbosity(0);
    const std::string only = argc > 1 ? argv[1] : "";
    if (only.empty() || only == "T1")
        testT1();
    if (only.empty() || only == "T2")
        testT2();
    if (only.empty() || only == "T3")
        testT3();
    if (only.empty() || only == "T4")
        testT4();
    if (only.empty() || only == "T5")
        testT5();
    if (g_failures == 0)
        std::printf("\nALL PBC TRICLINIC CHECKS PASSED\n");
    else
        std::printf("\n%d PBC TRICLINIC CHECK(S) FAILED\n", g_failures);
    return g_failures == 0 ? 0 : 1;
}
