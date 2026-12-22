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
 *
 * Stage 2 (Dec 2026): Ewald sum, periodic EEQ and virial of skewed cells.
 * E1 EwaldSum alone (point and Gaussian charges, Bohr): (a) NaCl as the 2-ion fcc primitive cell (skewed code)
 *    against the 8-ion cube (orthorhombic code), E_cube = 4 E_prim to 1e-12 relative, and the Madelung constant
 *    against 1.747564594633 (the value test_ewald.cpp uses; literature source not re-checked here) to 1e-9 relative;
 *    (b) random neutral charges in the skewed cell S = (80,0,0), (40,76,0), (0,0,72) Bohr against the box (80, 152, 72)
 *    with two copies (linked-cell pair search on both sides): energy terms, gradient, potentials per copy, with and
 *    without Gaussian widths, 1e-11 relative; (c) alpha independence (three alpha, tolerance 1e-15) 1e-10 relative;
 *    (d) an independent long-double sum over images and the full k sphere in the user (non-reduced) basis 1e-11;
 *    (e) matrix() q = potentials() 1e-12, diagonal() = diag(matrix()) 1e-10 (the box gives the rounding level),
 *    Richardson FD of the energy = gradient 1e-9 Eh/Bohr (energy rounding of 7e5 k terms; the box is printed). (c) is limited to 1e-10: the box with the orthorhombic
 *    code shows the same rounding spread (printed).
 * T6 full GFN-FF with coulomb_ewald true (fixed alpha 0.30, r_cut 18 Bohr, tolerance 1e-14, eeq_ewald_tol 1e-14):
 *    (a) T2 supercell equivalence with Coulomb and EEQ, per term and per copy, charges per copy (dgam_pi_membership
 *    true: the default nitrogen hardness correction depends on the atom numbering, Known Issue #34; argument T6RECT
 *    runs T6 with a rectangular cell as a control);
 *    (b) T1 non-reduced input against the reduced one; (c) T4 FD of the assembled gradient; (d) T3 dev_cell_general.
 * T7 virial: Xi_ab = -dE/d(eps_ab) by central differences under six strains (xx, yy, zz and the symmetric shears
 *    xy, xz, yz: r -> (1 + eps) r, cell -> (1 + eps) cell) on a skewed water cell and the three shears on an
 *    orthorhombic box; fresh instance per strained geometry, h = 1e-5 and 2e-5, Richardson value against the
 *    analytic tensor, relative 1e-6 per component (the isotropic criterion of test_pbc_virial); pair or triple list
 *    events inside the stencil are reported.
 *
 * Stage 3 (Dec 2026): CPU smooth PME in skewed cells (T8).
 * T8 (a) PmeHostOps against the direct Ewald sum of the same EwaldSum (pair + reciprocal energy, gradient, virial) on
 *    300 Gaussian charges in the skewed cell (60,0,0), (30,56,0), (0,0,54) Bohr and, as the reference accuracy, on
 *    the box (60,112,54) with two copies; the skewed error must not exceed 3 times the box error plus 1e-12 and must
 *    fall when the mesh is refined (spacing 1.0 -> 0.5 Bohr, order 8);
 *    (b) the PME energy's own gradient against its Richardson FD (h 1e-3, 5e-4 Bohr), 1e-9 Eh/Bohr: checks the chain
 *    rule through Ainv independently of the mesh error; (c) the PME virial against strain derivatives of the PME
 *    energy (six strains, spacing 0.97 Bohr and the reduction matrix kept, so that the mesh stays fixed; Richardson of
 *    1e-5 and 2e-5), relative 1e-7;
 *    (d) full GFN-FF with pme true on the skewed water cell: Richardson FD of the assembled gradient 1e-8 Eh/A and the
 *    energy against pme false (mesh error, printed, limit 1e-5 Eh); 1 and 4 threads equal to 1e-12 Eh.
 *
 * Geometries: registry "H2O_dimer" (one water of it) and "caffeine", rotated and placed by a fixed seed.
 * Exit 0 when every check passes; each failure prints one line starting with FAIL.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/ewald.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/energy_calculators/ff_methods/pme.h"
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
    c["coulomb_ewald"] = false;  // T1-T5 test the short-range terms (stage 1); T6/T7 switch the Ewald sum on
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


// =============================================================================================
// Stage 2: Ewald sum, periodic EEQ and virial of skewed cells (Claude Generated, Dec 2026)

static PBCUtils::CellGeometry geomOf(const Eigen::Matrix3d& A_bohr, bool reduce = true)
{
    std::string err;
    PBCUtils::CellGeometryOptions opt;
    opt.reduce = reduce;
    const PBCUtils::CellGeometry g = PBCUtils::makeCellGeometry(A_bohr, err, opt);
    if (!g.active)
        std::printf("     makeCellGeometry: %s\n", err.c_str());
    return g;
}

static double relDiff(double a, double b) { return std::abs(a - b) / std::max(1e-300, std::max(std::abs(a), std::abs(b))); }

/// Long-double Ewald sum written out over all images n with |d + A n| < R and all k = 2 pi A^-T m, |k| < K (full
/// sphere, no half space), in the basis A as given (no reduction). Independent of EwaldSum's pair search, k list and
/// phase tables. Neutral point charges.
static long double naiveEwald(const Eigen::Matrix3d& A, const Eigen::MatrixXd& pos, const Eigen::VectorXd& q, double alpha, double R, double K)
{
    const int N = static_cast<int>(q.size());
    const Eigen::Matrix3d Ai = A.inverse();
    const long double a = alpha;
    // image range: |n_k| <= R / w_k + 1 with w_k = 1 / |row_k(A^-1)|
    int nm[3], mm[3];
    for (int k = 0; k < 3; ++k) {
        nm[k] = static_cast<int>(std::ceil(R * Ai.row(k).norm())) + 1;
        mm[k] = static_cast<int>(std::ceil(K * A.col(k).norm() / (2.0 * M_PI))) + 1;
    }
    long double e_real = 0.0L;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int x = -nm[0]; x <= nm[0]; ++x)
                for (int y = -nm[1]; y <= nm[1]; ++y)
                    for (int z = -nm[2]; z <= nm[2]; ++z) {
                        if (i == j && x == 0 && y == 0 && z == 0)
                            continue;
                        const Eigen::Vector3d d = (pos.row(j) - pos.row(i)).transpose() + A * Eigen::Vector3d(x, y, z);
                        const long double r = d.norm();
                        if (r < R)
                            e_real += 0.5L * q(i) * q(j) * std::erfc(a * r) / r;
                    }
    long double e_rec = 0.0L;
    const long double V = std::abs(A.determinant());
    for (int x = -mm[0]; x <= mm[0]; ++x)
        for (int y = -mm[1]; y <= mm[1]; ++y)
            for (int z = -mm[2]; z <= mm[2]; ++z) {
                if (x == 0 && y == 0 && z == 0)
                    continue;
                const Eigen::Vector3d k = 2.0 * M_PI * Ai.transpose() * Eigen::Vector3d(x, y, z);
                const long double k2 = k.squaredNorm();
                if (k2 > static_cast<long double>(K) * K)
                    continue;
                long double sr = 0.0L, si = 0.0L;
                for (int i = 0; i < N; ++i) {
                    const long double ph = k.dot(pos.row(i).transpose());
                    sr += q(i) * std::cos(ph);
                    si += q(i) * std::sin(ph);
                }
                e_rec += (2.0L * static_cast<long double>(M_PI) / V) * std::exp(-k2 / (4.0L * a * a)) / k2 * (sr * sr + si * si);
            }
    const long double e_self = -a / std::sqrt(static_cast<long double>(M_PI)) * static_cast<long double>(q.squaredNorm());
    return e_real + e_rec + e_self;
}

static void randomCharges(int N, const Eigen::Matrix3d& A, unsigned seed, Eigen::MatrixXd& pos, Eigen::VectorXd& q, Eigen::VectorXd& alp)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    pos.resize(N, 3);
    q.resize(N);
    alp.resize(N);
    for (int i = 0; i < N; ++i) {
        // fractions in [-0.3, 1.3): atoms outside the cell too
        pos.row(i) = (A * Eigen::Vector3d(1.6 * u(rng) - 0.3, 1.6 * u(rng) - 0.3, 1.6 * u(rng) - 0.3)).transpose();
        q(i) = u(rng) - 0.5;
        alp(i) = 0.5 + 2.0 * u(rng);
    }
    q.array() -= q.mean();
}

static void testE1()
{
    using curcuma::ewald::EwaldSum;
    using curcuma::ewald::EwaldResult;
    std::printf("\n== E1: EwaldSum in skewed cells ==\n");
    const double tol = 1e-15;
    const double s = std::sqrt(-std::log(tol));
    // (a) NaCl: fcc primitive (2 ions) vs conventional cube (8 ions), cube edge a, nearest-neighbour distance a/2
    {
        const double a = 10.0;
        Eigen::Matrix3d P;
        P.col(0) = Eigen::Vector3d(0, a / 2, a / 2);
        P.col(1) = Eigen::Vector3d(a / 2, 0, a / 2);
        P.col(2) = Eigen::Vector3d(a / 2, a / 2, 0);
        const PBCUtils::CellGeometry gp = geomOf(P);
        Eigen::MatrixXd xp(2, 3);
        xp.row(0) = Eigen::RowVector3d(0, 0, 0);
        xp.row(1) = Eigen::RowVector3d(a / 2, 0, 0);
        Eigen::VectorXd qp(2);
        qp << 1.0, -1.0;
        const double rcp = 0.49 * gp.minWidth();
        const EwaldSum ep(gp, s / rcp, rcp, 2.0 * (s / rcp) * s);
        const double Ep = ep.energy(xp, qp);
        const PBCUtils::CellGeometry gc = geomOf(Eigen::Vector3d(a, a, a).asDiagonal());
        Eigen::MatrixXd xc(8, 3);
        Eigen::VectorXd qc(8);
        const double fcc[4][3] = { { 0, 0, 0 }, { 0, 0.5, 0.5 }, { 0.5, 0, 0.5 }, { 0.5, 0.5, 0 } };
        for (int k = 0; k < 4; ++k) {
            xc.row(2 * k) = a * Eigen::RowVector3d(fcc[k][0], fcc[k][1], fcc[k][2]);
            xc.row(2 * k + 1) = xc.row(2 * k) + Eigen::RowVector3d(a / 2, 0, 0);
            qc(2 * k) = 1.0;
            qc(2 * k + 1) = -1.0;
        }
        const double rcc = 0.49 * a;
        const EwaldSum ec(gc, s / rcc, rcc, 2.0 * (s / rcc) * s);
        const double Ec = ec.energy(xc, qc);
        const double M = -Ep * (a / 2);
        std::printf("     fcc primitive: skewed %s, w_min %.4f Bohr, %d k vectors; E_prim %.15f, E_cube/4 %.15f, Madelung %.13f\n",
            ep.isSkewed() ? "yes" : "no", gp.minWidth(), ep.numberOfKVectors(), Ep, Ec / 4.0, M);
        check(ep.isSkewed() && !ec.isSkewed(), "E1a the primitive cell takes the general code, the cube the orthorhombic one");
        check(relDiff(Ep, Ec / 4.0) < 1e-12, "E1a NaCl fcc primitive vs cube: rel " + sci(relDiff(Ep, Ec / 4.0)) + " (limit 1e-12)");
        check(relDiff(M, 1.747564594633) < 1e-9, "E1a Madelung constant " + sci(relDiff(M, 1.747564594633)) + " from 1.747564594633 (limit 1e-9)");
    }
    // (b) skewed cell vs its index-2 rectangular supercell, linked-cell pair search on both sides
    const double Lx = 80.0, Ly = 76.0, Lz = 72.0;
    Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
    S(0, 0) = Lx;
    S(0, 1) = 0.5 * Lx;
    S(1, 1) = Ly;
    S(2, 2) = Lz;
    const PBCUtils::CellGeometry gs = geomOf(S);
    const PBCUtils::CellGeometry gb = geomOf(Eigen::Vector3d(Lx, 2.0 * Ly, Lz).asDiagonal());
    Eigen::MatrixXd pos;
    Eigen::VectorXd q, alp;
    const int N = 300;
    randomCharges(N, S, 5, pos, q, alp);
    Eigen::MatrixXd pos2(2 * N, 3);
    Eigen::VectorXd q2(2 * N), alp2(2 * N);
    for (int c = 0; c < 2; ++c) {
        pos2.middleRows(c * N, N) = pos.rowwise() + c * S.col(1).transpose();
        q2.segment(c * N, N) = q;
        alp2.segment(c * N, N) = alp;
    }
    const double rc = 12.0, al = s / rc, km = 2.0 * al * s;
    const EwaldSum es(gs, al, rc, km), eb(gb, al, rc, km);
    for (int gauss = 0; gauss < 2; ++gauss) {
        const EwaldResult rs = es.evaluate(pos, q, true, true, gauss ? &alp : nullptr);
        const EwaldResult rb = eb.evaluate(pos2, q2, true, true, gauss ? &alp2 : nullptr);
        const double de = relDiff(rb.terms.total(), 2.0 * rs.terms.total());
        const double gscale = rs.gradient.cwiseAbs().maxCoeff();
        const double dg = std::max((rb.gradient.topRows(N) - rs.gradient).cwiseAbs().maxCoeff(), (rb.gradient.bottomRows(N) - rs.gradient).cwiseAbs().maxCoeff()) / gscale;
        const double pscale = rs.potentials.cwiseAbs().maxCoeff();
        const double dp = std::max((rb.potentials.head(N) - rs.potentials).cwiseAbs().maxCoeff(), (rb.potentials.tail(N) - rs.potentials).cwiseAbs().maxCoeff()) / pscale;
        check(de < 1e-11 && dg < 1e-11 && dp < 1e-11,
            std::string("E1b skewed (80,0,0),(40,76,0),(0,0,72) vs box (80,152,72), ") + (gauss ? "Gaussian" : "point") + " charges: E rel " + sci(de)
                + ", gradient " + sci(dg) + ", potentials " + sci(dp) + " (limit 1e-11; " + std::to_string(es.numberOfKVectors()) + " / "
                + std::to_string(eb.numberOfKVectors()) + " k vectors)");
    }
    // (c) alpha independence (r_cut follows alpha so that erfc(alpha r_cut) stays at the tolerance)
    {
        // the same three settings on the box (orthorhombic code) give the rounding level of these sums
        double E[3], Eb[3];
        const double rcs[3] = { 12.0, 20.0, 33.0 };
        for (int k = 0; k < 3; ++k) {
            const double a = s / rcs[k];
            E[k] = EwaldSum(gs, a, rcs[k], 2.0 * a * s).energy(pos, q, &alp);
            Eb[k] = EwaldSum(gb, a, rcs[k], 2.0 * a * s).energy(pos2, q2, &alp2);
        }
        const double d = std::max(relDiff(E[0], E[1]), relDiff(E[0], E[2]));
        const double db = std::max(relDiff(Eb[0], Eb[1]), relDiff(Eb[0], Eb[2]));
        check(d < 1e-10, "E1c alpha = " + sci(s / rcs[0]) + ", " + sci(s / rcs[1]) + ", " + sci(s / rcs[2]) + " 1/Bohr: max rel spread " + sci(d)
                + " (limit 1e-10; the box with the orthorhombic code: " + sci(db) + ")");
    }
    // (d) independent long-double sum in a non-reduced triclinic basis (EwaldSum on the reduced engine cell)
    {
        const Eigen::Matrix3d G0 = PBCUtils::buildLatticeVectors(30, 32, 34, 78, 82, 68);
        Eigen::Matrix3d G = G0;
        G.col(2) = G0.col(2) + G0.col(0) - G0.col(1);
        const PBCUtils::CellGeometry gg = geomOf(G);
        Eigen::MatrixXd p;
        Eigen::VectorXd qq, aa;
        randomCharges(24, G, 9, p, qq, aa);
        const double rcg = 0.49 * gg.minWidth(), ag = s / rcg;
        const double Ee = EwaldSum(gg, ag, rcg, 2.0 * ag * s).energy(p, qq);
        const long double En = naiveEwald(G, p, qq, 0.25, 6.2 / 0.25, 2.0 * 0.25 * 6.2);
        const Eigen::Matrix3i M = gg.reductionMatrix();
        std::printf("     non-reduced basis reduced by M = [%d %d %d; %d %d %d; %d %d %d], w_min %.4f -> %.4f Bohr\n", M(0, 0), M(0, 1), M(0, 2), M(1, 0), M(1, 1), M(1, 2),
            M(2, 0), M(2, 1), M(2, 2), 1.0 / (G.inverse().rowwise().norm().maxCoeff()), gg.minWidth());
        check(gg.reduced && relDiff(Ee, static_cast<double>(En)) < 1e-11,
            "E1d EwaldSum (reduced cell, alpha " + sci(ag) + ") vs long-double naive sum (given basis, alpha 0.25): E " + sci(Ee) + ", rel " + sci(relDiff(Ee, static_cast<double>(En)))
                + " (limit 1e-11)");
    }
    // (e) internal consistency of the skewed sum
    {
        const Eigen::MatrixXd A = es.matrix(pos, &alp);
        const Eigen::VectorXd phi = es.potentials(pos, q, &alp);
        const double dmv = (A * q - phi).cwiseAbs().maxCoeff() / phi.cwiseAbs().maxCoeff();
        const double ddi = (A.diagonal() - es.diagonal(N, &alp)).cwiseAbs().maxCoeff() / A.diagonal().cwiseAbs().maxCoeff();
        // diag(matrix()) sums 7e5 rank-one k updates; diagonal() is one closed sum: rounding level ~1e-11 relative
        const Eigen::MatrixXd Ab = eb.matrix(pos2, &alp2);
        const double ddb = (Ab.diagonal() - eb.diagonal(2 * N, &alp2)).cwiseAbs().maxCoeff() / Ab.diagonal().cwiseAbs().maxCoeff();
        check(dmv < 1e-12 && ddi < 1e-10, "E1e matrix() q vs potentials() " + sci(dmv) + " (limit 1e-12), diagonal() vs diag(matrix()) " + sci(ddi)
                + " (limit 1e-10; box, orthorhombic code: " + sci(ddb) + ")");
        // FD on the skewed sum and, for the noise level, on the box (orthorhombic code, same atoms)
        auto fdErr = [&](const EwaldSum& ew, const Eigen::MatrixXd& P, const Eigen::VectorXd& Q, const Eigen::VectorXd& AL, double& gm) {
            const Eigen::MatrixXd g = ew.gradient(P, Q, &AL);
            double err = 0.0;
            const double hs[2] = { 1e-3, 5e-4 };
            for (int i = 0; i < 6; ++i)
                for (int k = 0; k < 3; ++k) {
                    double fd[2];
                    for (int hi = 0; hi < 2; ++hi) {
                        Eigen::MatrixXd pp = P, pm = P;
                        pp(i, k) += hs[hi];
                        pm(i, k) -= hs[hi];
                        fd[hi] = (ew.energy(pp, Q, &AL) - ew.energy(pm, Q, &AL)) / (2.0 * hs[hi]);
                    }
                    err = std::max(err, std::abs((4.0 * fd[1] - fd[0]) / 3.0 - g(i, k)));
                    gm = std::max(gm, std::abs(g(i, k)));
                }
            return err;
        };
        double gm = 0.0, gmb = 0.0;
        const double err = fdErr(es, pos, q, alp, gm), errb = fdErr(eb, pos2, q2, alp2, gmb);
        check(err < 1e-9 && gm > 1e-6, "E1e central FD (Richardson of h 1e-3 and 5e-4 Bohr) of the skewed Ewald energy vs gradient: " + sci(err)
                + " Eh/Bohr (limit 1e-9, max |g| " + sci(gm) + "; box with two copies, orthorhombic code: " + sci(errb) + ")");
    }
}

/// GFN-FF configuration with the Ewald sum on and every parameter that would follow the cell widths fixed
static json ewaldConfig(int threads, const json& extra)
{
    json e = json::object();
    e["coulomb_ewald"] = true;
    e["ewald_alpha"] = 0.30;
    e["ewald_r_cut"] = 18.0;
    e["ewald_tolerance"] = 1e-14;
    e["eeq_ewald_tol"] = 1e-14;
    e["dispersion_cutoff_bohr"] = 20.0;
    for (auto it = extra.begin(); it != extra.end(); ++it)
        e[it.key()] = it.value();
    return config(threads, e);
}

static bool g_t6_rect = false;
static void testT6()
{
    std::printf("\n== T6: full GFN-FF with Ewald Coulomb and periodic EEQ in skewed cells ==\n");
    // (a) supercell equivalence; T6RECT (developer switch) runs the same construction with a rectangular cell
    const double Lx = 52.0 / A2B, Ly = 50.0 / A2B, Lz = 48.0 / A2B;
    Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
    S(0, 0) = Lx;
    S(0, 1) = g_t6_rect ? 0.0 : 0.5 * Lx;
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
    for (int threads : { 1, 4 }) {
        // dgam_pi_membership true: by default the nitrogen hardness correction tests the compact pi list by atom index
        // (pprcht and xtb, Known Issue #34), so the caffeine of the second copy (indices + N) got other Phase-2 charges
        // (1.5e-3 e, 1.2e-4 Eh Coulomb) also in a rectangular cell (T6RECT); with true pi membership the order no longer enters
        json t6x = json::object();
        t6x["dgam_pi_membership"] = true;
        Instance is(cell, ewaldConfig(threads, t6x)), ib(sup, ewaldConfig(threads, t6x));
        if (!is.ok || !ib.ok) {
            check(false, "T6a init: " + is.error + " / " + ib.error);
            continue;
        }
        const Result rs = is.evaluate(cell.m_geometry, true), rb = ib.evaluate(sup.m_geometry, true);
        int w = 0;
        const double de = maxTermDiff(rb.t, rs.t, 2.0, &w);
        const double dg = std::max(maxAbs(rs.grad, rb.grad.topRows(N)), maxAbs(rs.grad, rb.grad.bottomRows(N)));
        const Vector qs = is.ff->Charges(), qb = ib.ff->Charges();
        const double dq = std::max((qb.head(N) - qs).cwiseAbs().maxCoeff(), (qb.tail(N) - qs).cwiseAbs().maxCoeff());
        {
            const Vector ts = is.ff->getTopologyCharges(), tb = ib.ff->getTopologyCharges();
            if (ts.size() == N && tb.size() == 2 * N)
                std::printf("     topology (Phase-1) charges per copy: max |dq| %.3e, %.3e e\n", (tb.head(N) - ts).cwiseAbs().maxCoeff(), (tb.tail(N) - ts).cwiseAbs().maxCoeff());
        }
        check(de < 1e-9 && dg < 1e-9 && dq < 1e-9,
            "T6a skewed cell vs box with two copies (" + std::to_string(threads) + " thread(s)): max |E_box - 2 E_skew| per term " + sci(de) + " Eh (" + kNames[w]
                + "), gradient per copy " + sci(dg) + " Eh/Bohr, charges " + sci(dq) + " e (limit 1e-9 each)");
        if (threads == 1)
            std::printf("     Coulomb %.10f Eh (skew), %.10f Eh (box / 2); max |q| %.3f\n", rs.t.v[12], rb.t.v[12] / 2.0, qs.cwiseAbs().maxCoeff());
    }
    // (b) non-reduced input basis against the reduced one
    {
        const Eigen::Matrix3d G = cellFromParamsBohr(54, 54, 130, 84, 86, 76);
        Mol g = packCell(G, 60, 1, 12);
        Mol g_in = g;
        g_in.m_unit_cell.col(2) = G.col(2) + G.col(0);
        json nored = json::object();
        nored["dev_cell_reduce"] = false;
        const Result r_red = runOnce(g_in, ewaldConfig(1, json::object()));
        const Result r_keep = runOnce(g_in, ewaldConfig(1, nored));
        const Result r_g = runOnce(g, ewaldConfig(1, json::object()));
        int w = 0;
        const double de = maxTermDiff(r_red.t, r_keep.t, 1.0, &w), dg = maxAbs(r_red.grad, r_keep.grad);
        const double de2 = maxTermDiff(r_red.t, r_g.t), dg2 = maxAbs(r_red.grad, r_g.grad);
        check(r_red.ok && r_keep.ok && r_g.ok && de < 1e-9 && dg < 1e-9 && de2 < 1e-9 && dg2 < 1e-9,
            "T6b (a, b, c + a) reduced vs dev_cell_reduce false: " + sci(de) + " Eh (" + kNames[w] + "), " + sci(dg) + " Eh/Bohr; vs (a, b, c) input: " + sci(de2)
                + " Eh, " + sci(dg2) + " Eh/Bohr (limit 1e-9)");
    }
    // (c) FD of the assembled gradient with Ewald and periodic EEQ
    {
        const Eigen::Matrix3d G = triclinicG();
        Mol m = packCell(G, 100, 0, 41);
        const Eigen::Matrix3d Gi = G.inverse();
        for (int i = 0; i < m.m_number_atoms; ++i) {
            Eigen::Vector3d sfr = Gi * m.m_geometry.row(i).transpose();
            for (int k = 0; k < 3; ++k)
                sfr[k] -= std::floor(sfr[k]);
            m.m_geometry.row(i) = (G * sfr).transpose();
        }
        json fixed = json::object();
        fixed["hb_update_force_every"] = 0;
        Instance inst(m, config(1, [&] { json e = fixed; e["coulomb_ewald"] = true; e["eeq_ewald_tol"] = 1e-14; return e; }()));
        check(inst.ok, "T6c init (" + inst.error + ")");
        if (inst.ok) {
            const Result r = inst.evaluate(m.m_geometry, true);
            std::vector<std::pair<double, int>> dist;
            for (int i = 0; i < m.m_number_atoms; ++i) {
                const Eigen::Vector3d sfr = Gi * m.m_geometry.row(i).transpose();
                double dmin = 1e300;
                for (int k = 0; k < 3; ++k) {
                    const double wk = 1.0 / Gi.row(k).norm();
                    dmin = std::min({ dmin, sfr[k] * wk, (1.0 - sfr[k]) * wk });
                }
                dist.push_back({ dmin, i });
            }
            std::sort(dist.begin(), dist.end());
            const int nfd = 10;
            const double hs[2] = { 2e-4, 1e-4 };
            double err[2] = { 0, 0 }, err_rich = 0.0, gmax = 0.0;
            std::vector<double> fd_h(3 * nfd, 0.0);
            for (int hi = 0; hi < 2; ++hi)
                for (int sidx = 0; sidx < nfd; ++sidx) {
                    const int a = dist[sidx].second;
                    for (int k = 0; k < 3; ++k) {
                        Geometry gp = m.m_geometry, gm = m.m_geometry;
                        gp(a, k) += hs[hi];
                        gm(a, k) -= hs[hi];
                        const double fd = (inst.evaluate(gp, false).t.v[0] - inst.evaluate(gm, false).t.v[0]) / (2.0 * hs[hi]);
                        const double an = r.grad(a, k) * A2B;
                        err[hi] = std::max(err[hi], std::abs(fd - an));
                        gmax = std::max(gmax, std::abs(an));
                        if (hi == 0)
                            fd_h[3 * sidx + k] = fd;
                        else
                            err_rich = std::max(err_rich, std::abs((4.0 * fd - fd_h[3 * sidx + k]) / 3.0 - an));
                    }
                }
            std::printf("     %d atoms, Coulomb (Ewald) %.8f Eh; |an - FD| %.2e (h 2e-4 A), %.2e (h 1e-4 A), %.2e (Richardson), max |g| %.3e Eh/A\n",
                m.m_number_atoms, r.t.v[12], err[0], err[1], err_rich, gmax);
            check(err_rich < 1e-8, "T6c FD (Richardson) of the assembled gradient with Ewald + periodic EEQ: " + sci(err_rich) + " Eh/A (limit 1e-8)");
        }
    }
    // (d) dev_cell_general on a box with Ewald
    {
        const Mol box = packCell(Eigen::Vector3d(46.0 / A2B, 47.0 / A2B, 49.0 / A2B).asDiagonal(), 80, 0, 31);
        json gen = json::object();
        gen["dev_cell_general"] = true;
        const Result a = runOnce(box, ewaldConfig(1, json::object())), b = runOnce(box, ewaldConfig(1, gen));
        double rel = 0.0;
        for (int t = 0; t < Terms::K; ++t)
            if (a.t.v[t] != 0.0)
                rel = std::max(rel, std::abs(a.t.v[t] - b.t.v[t]) / std::abs(a.t.v[t]));
        const double relg = maxAbs(a.grad, b.grad) / std::max(1e-300, a.grad.cwiseAbs().maxCoeff());
        check(a.ok && b.ok && rel < 1e-11 && relg < 1e-11, "T6d box with dev_cell_general and Ewald: max relative term difference " + sci(rel) + ", gradient " + sci(relg) + " (limit 1e-11)");
    }
}

/// Energy terms and the analytic virial (model derivative, FFVirialComponents::total()) of one fresh instance
struct VirialEval {
    bool ok = false;
    double e = 0.0;
    Eigen::Matrix3d xi = Eigen::Matrix3d::Zero();
    int nhb = 0, nxb = 0;
};
static VirialEval virialEval(const Mol& m, const json& c, bool virial)
{
    VirialEval r;
    try {
        GFNFF ff(c);
        if (virial)
            ff.setWantVirial(true);
        if (!ff.InitialiseMolecule(m))
            return r;
        r.e = ff.Calculation(virial);
        r.nhb = static_cast<int>(ff.getLastHBonds().size());
        r.nxb = static_cast<int>(ff.getLastXBonds().size());
        if (virial) {
            if (!ff.virialValid() || !ff.virialComponents())
                return r;
            r.xi = ff.virialComponents()->total();
        }
        r.ok = std::isfinite(r.e);
    } catch (const std::exception& e) {
        std::printf("     virialEval threw: %s\n", e.what());
    }
    return r;
}

static Mol strainedMol(const Mol& m, const Eigen::Matrix3d& E)
{
    Mol s = m;
    const Eigen::Matrix3d F = Eigen::Matrix3d::Identity() + E;
    for (int i = 0; i < m.m_number_atoms; ++i)
        s.m_geometry.row(i) = (F * m.m_geometry.row(i).transpose()).transpose();
    s.m_unit_cell = F * m.m_unit_cell;
    return s;
}

/// Xi_ab by central differences of E under the symmetric strain eps_ab = eps_ba = h/2 (a != b) or eps_aa = h,
/// Richardson of h = 1e-5 and 2e-5, against the analytic tensor
static void strainCheck(const char* label, const Mol& m, const json& c, const std::vector<std::pair<int, int>>& comps)
{
    const VirialEval an = virialEval(m, c, true);
    check(an.ok, std::string("T7 ") + label + ": analytic virial");
    if (!an.ok)
        return;
    const Eigen::Matrix3d& X = an.xi;
    std::printf("     %s: %d atoms, E %.10f Eh, Xi (Eh) = [%.6e %.6e %.6e; %.6e %.6e %.6e; %.6e %.6e %.6e]\n", label, m.m_number_atoms, an.e, X(0, 0), X(0, 1),
        X(0, 2), X(1, 0), X(1, 1), X(1, 2), X(2, 0), X(2, 1), X(2, 2));
    const double scale = std::max(X.cwiseAbs().maxCoeff(), 1e-6);
    const char* ax = "xyz";
    for (const auto& ab : comps) {
        const int a = ab.first, b = ab.second;
        Eigen::Matrix3d U = Eigen::Matrix3d::Zero();
        if (a == b)
            U(a, a) = 1.0;
        else
            U(a, b) = U(b, a) = 0.5;
        double fd[2];
        int nhb[4], nxb[4];
        bool ok = true;
        const double hs[2] = { 1e-5, 2e-5 };
        for (int hi = 0; hi < 2; ++hi) {
            const VirialEval p = virialEval(strainedMol(m, hs[hi] * U), c, false), q = virialEval(strainedMol(m, -hs[hi] * U), c, false);
            ok = ok && p.ok && q.ok;
            fd[hi] = -(p.e - q.e) / (2.0 * hs[hi]);
            nhb[2 * hi] = p.nhb;
            nhb[2 * hi + 1] = q.nhb;
            nxb[2 * hi] = p.nxb;
            nxb[2 * hi + 1] = q.nxb;
        }
        const double rich = (4.0 * fd[0] - fd[1]) / 3.0;
        const double xab = 0.5 * (X(a, b) + X(b, a));
        const double rel = std::abs(xab - rich) / std::max(std::abs(rich), 1e-6);
        const bool event = !(nhb[0] == an.nhb && nhb[1] == an.nhb && nhb[2] == an.nhb && nhb[3] == an.nhb && nxb[0] == an.nxb && nxb[3] == an.nxb);
        check(ok && rel < 1e-6, std::string("T7 ") + label + " Xi_" + ax[a] + ax[b] + ": analytic " + sci(xab) + ", FD Richardson " + sci(rich) + ", rel "
                + sci(rel) + " (limit 1e-6; |Xi| scale " + sci(scale) + (event ? "; HB/XB list event in the stencil" : "") + ")");
    }
}

static void testT7()
{
    std::printf("\n== T7: virial against strain derivatives, shear strains included ==\n");
    json fixed = json::object();
    fixed["hb_update_force_every"] = 1;
    fixed["hb_min_pair_energy_eh"] = 0.0;
    fixed["frag_charge_model"] = "reference";
    const std::vector<std::pair<int, int>> all6 = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
    const Mol tri = packCell(triclinicG(), 30, 0, 71);
    strainCheck("skewed water cell 52/54/56 Bohr, 78/82/68 deg", tri, ewaldConfig(1, fixed), all6);
    const Mol box = packCell(Eigen::Vector3d(44.0 / A2B, 44.0 / A2B, 44.0 / A2B).asDiagonal(), 20, 0, 72);
    strainCheck("orthorhombic box 44 Bohr", box, ewaldConfig(1, fixed), { { 0, 1 }, { 0, 2 }, { 1, 2 } });
}

// ---------------------------------------------------------------------------------------------
// T8: CPU PME in skewed cells (Claude Generated, Dec 2026, triclinic stage 3)
struct PmeCmp {
    double de = 0.0, dg = 0.0, dv = 0.0;  // relative deviations from the direct sum
};
static PmeCmp pmeVsEwald(const curcuma::ewald::EwaldSum& ew, const Eigen::MatrixXd& pos, const Eigen::VectorXd& q, const Eigen::VectorXd& alp,
    double spacing, int order, int threads = 1)
{
    using namespace curcuma::ewald;
    PmeHostOps pme(spacing, order);
    pme.setThreads(threads);
    pme.prepare(ew, pos, alp);
    EwaldEnergyTerms tp;
    Eigen::MatrixXd gp;
    Eigen::Matrix3d vp;
    pme.evaluate(q, tp, &gp, &vp);
    // direct sum, same pieces
    EwaldGeometryCache cache;
    ew.buildGeometryCache(pos, &alp, cache, size_t(1) << 32);
    EwaldResult rd;
    rd.gradient = Eigen::MatrixXd::Zero(pos.rows(), 3);
    ew.realSpaceRangeCached(cache, q, 0, static_cast<int>(cache.pairs.size()), true, false, rd);
    ew.reciprocalRange(cache.table, q, 0, ew.numberOfKVectors(), true, false, rd);
    Eigen::Matrix3d vd = Eigen::Matrix3d::Zero();
    ew.realSpaceVirialRange(cache, q, 0, static_cast<int>(cache.pairs.size()), vd);
    ew.reciprocalVirialRange(cache.table, q, 0, ew.numberOfKVectors(), vd);
    PmeCmp c;
    const double ed = rd.terms.real + rd.terms.reciprocal, ep = tp.real + tp.reciprocal;
    c.de = std::abs(ep - ed) / std::abs(ed);
    c.dg = (gp - rd.gradient).cwiseAbs().maxCoeff() / rd.gradient.cwiseAbs().maxCoeff();
    c.dv = (vp - vd).cwiseAbs().maxCoeff() / vd.cwiseAbs().maxCoeff();
    return c;
}

static double pmeEnergy(const curcuma::ewald::EwaldSum& ew, const Eigen::MatrixXd& pos, const Eigen::VectorXd& q, const Eigen::VectorXd& alp,
    double spacing, int order, Eigen::MatrixXd* grad = nullptr, Eigen::Matrix3d* vir = nullptr)
{
    curcuma::ewald::PmeHostOps pme(spacing, order);
    pme.prepare(ew, pos, alp);
    curcuma::ewald::EwaldEnergyTerms t;
    pme.evaluate(q, t, grad, vir);
    return t.real + t.reciprocal;
}

static void testT8()
{
    using curcuma::ewald::EwaldSum;
    std::printf("\n== T8: CPU PME in skewed cells ==\n");
    const double Lx = 60.0, Ly = 56.0, Lz = 54.0;
    Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
    S(0, 0) = Lx;
    S(0, 1) = 0.5 * Lx;
    S(1, 1) = Ly;
    S(2, 2) = Lz;
    const PBCUtils::CellGeometry gs = geomOf(S), gb = geomOf(Eigen::Vector3d(Lx, 2.0 * Ly, Lz).asDiagonal());
    Eigen::MatrixXd pos;
    Eigen::VectorXd q, alp;
    const int N = 300;
    randomCharges(N, S, 15, pos, q, alp);
    Eigen::MatrixXd pos2(2 * N, 3);
    Eigen::VectorXd q2(2 * N), alp2(2 * N);
    for (int c = 0; c < 2; ++c) {
        pos2.middleRows(c * N, N) = pos.rowwise() + c * S.col(1).transpose();
        q2.segment(c * N, N) = q;
        alp2.segment(c * N, N) = alp;
    }
    const double tol = 1e-12, s = std::sqrt(-std::log(tol)), rc = 14.0, al = s / rc;
    const EwaldSum es(gs, al, rc, 2.0 * al * s), eb(gb, al, rc, 2.0 * al * s);
    // (a)
    PmeCmp cs[2], cb[2];
    const double sp[2] = { 1.0, 0.5 };
    for (int k = 0; k < 2; ++k) {
        cs[k] = pmeVsEwald(es, pos, q, alp, sp[k], 8);
        cb[k] = pmeVsEwald(eb, pos2, q2, alp2, sp[k], 8);
        std::printf("     spacing %.2f Bohr, order 8: PME vs direct Ewald, skewed E %.2e G %.2e Xi %.2e | box E %.2e G %.2e Xi %.2e (relative)\n", sp[k],
            cs[k].de, cs[k].dg, cs[k].dv, cb[k].de, cb[k].dg, cb[k].dv);
    }
    const bool within = cs[1].de <= 3.0 * cb[1].de + 1e-12 && cs[1].dg <= 3.0 * cb[1].dg + 1e-12 && cs[1].dv <= 3.0 * cb[1].dv + 1e-12;
    const bool falls = cs[1].de < cs[0].de && cs[1].dg < cs[0].dg && cs[1].dv < cs[0].dv;
    check(es.isSkewed() && within && falls,
        "T8a skewed PME error at spacing 0.5 within 3x the box error + 1e-12 (E " + sci(cs[1].de) + " vs " + sci(cb[1].de) + ", G " + sci(cs[1].dg) + " vs " + sci(cb[1].dg)
            + ", Xi " + sci(cs[1].dv) + " vs " + sci(cb[1].dv) + ") and falling with the mesh");
    {
        const PmeCmp c4 = pmeVsEwald(es, pos, q, alp, 0.5, 8, 4);
        check(std::abs(c4.de - cs[1].de) < 1e-12 && std::abs(c4.dg - cs[1].dg) < 1e-12, "T8a 4 threads give the 1-thread PME result (|dE rel| " + sci(std::abs(c4.de - cs[1].de)) + ")");
    }
    // (b) the PME energy's own gradient
    {
        Eigen::MatrixXd g;
        pmeEnergy(es, pos, q, alp, 1.0, 6, &g);
        double err = 0.0, gm = 0.0;
        const double hs[2] = { 1e-3, 5e-4 };
        for (int i = 0; i < 8; ++i)
            for (int k = 0; k < 3; ++k) {
                double fd[2];
                for (int hi = 0; hi < 2; ++hi) {
                    Eigen::MatrixXd pp = pos, pm = pos;
                    pp(i, k) += hs[hi];
                    pm(i, k) -= hs[hi];
                    fd[hi] = (pmeEnergy(es, pp, q, alp, 1.0, 6) - pmeEnergy(es, pm, q, alp, 1.0, 6)) / (2.0 * hs[hi]);
                }
                err = std::max(err, std::abs((4.0 * fd[1] - fd[0]) / 3.0 - g(i, k)));
                gm = std::max(gm, std::abs(g(i, k)));
            }
        check(err < 1e-9 && gm > 1e-6, "T8b PME gradient vs Richardson FD of the PME energy (skewed, spacing 1, order 6): " + sci(err) + " Eh/Bohr (limit 1e-9, max |g| " + sci(gm) + ")");
    }
    // (c) PME virial vs strain derivatives of the PME energy. The mesh K_a = fftSize(ceil(|a_a| / spacing)) must not
    // change under the strain: with spacing 1 Bohr the lengths 60 and 54 Bohr sit exactly on a step of ceil() (first run:
    // xx, xy, zz off by 0.9), so the spacing is 0.97 Bohr (|a_a| / 0.97 = 61.9, 65.5, 55.7). The strained cells keep the
    // reduction matrix M (rescaleCellGeometry, the barostat path): S has a reduction tie (|a_1| = |a_1 - a_0|), so a fresh
    // reduction picks another basis for +h and -h of the xy shear and the mesh, hence the PME energy, changes (xy off by 0.43)
    {
        const double kSp = 0.97;
        Eigen::Matrix3d X;
        pmeEnergy(es, pos, q, alp, kSp, 6, nullptr, &X);
        double worst = 0.0;
        const char* ax = "xyz";
        std::string msg;
        for (int a = 0; a < 3; ++a)
            for (int b = a; b < 3; ++b) {
                Eigen::Matrix3d U = Eigen::Matrix3d::Zero();
                if (a == b)
                    U(a, a) = 1.0;
                else
                    U(a, b) = U(b, a) = 0.5;
                double fd[2];
                const double hs[2] = { 1e-5, 2e-5 };
                for (int hi = 0; hi < 2; ++hi) {
                    double e[2];
                    for (int sg = 0; sg < 2; ++sg) {
                        const Eigen::Matrix3d F = Eigen::Matrix3d::Identity() + (sg ? -1.0 : 1.0) * hs[hi] * U;
                        std::string err2;
                        const PBCUtils::CellGeometry g2 = PBCUtils::rescaleCellGeometry(gs, F * S, err2);
                        const EwaldSum e2(g2, al, rc, 2.0 * al * s);
                        const Eigen::MatrixXd p2 = (F * pos.transpose()).transpose();
                        e[sg] = pmeEnergy(e2, p2, q, alp, kSp, 6);
                    }
                    fd[hi] = -(e[0] - e[1]) / (2.0 * hs[hi]);
                }
                const double rich = (4.0 * fd[0] - fd[1]) / 3.0;
                const double rel = std::abs(rich - 0.5 * (X(a, b) + X(b, a))) / std::max(std::abs(rich), 1e-6 * X.cwiseAbs().maxCoeff());
                worst = std::max(worst, rel);
                msg += std::string(" ") + ax[a] + ax[b] + " " + sci(rel);
            }
        check(worst < 1e-7, "T8c PME virial vs strain FD of the PME energy (skewed, fixed mesh):" + msg + " (limit 1e-7)");
    }
    // (d) full GFN-FF with pme on the skewed water cell
    {
        const Eigen::Matrix3d G = triclinicG();
        Mol m = packCell(G, 100, 0, 81);
        json pm = json::object();
        pm["coulomb_ewald"] = true;
        pm["pme"] = true;
        pm["eeq_ewald_tol"] = 1e-13;
        pm["hb_update_force_every"] = 0;
        json direct = pm;
        direct["pme"] = false;
        Instance ip(m, config(1, pm)), id(m, config(1, direct)), ip4(m, config(4, pm));
        check(ip.ok && id.ok && ip4.ok, "T8d init (" + ip.error + id.error + ip4.error + ")");
        if (!ip.ok || !id.ok || !ip4.ok)
            return;
        const Result rp = ip.evaluate(m.m_geometry, true), rd = id.evaluate(m.m_geometry, true), rp4 = ip4.evaluate(m.m_geometry, true);
        const double dE = std::abs(rp.t.v[0] - rd.t.v[0]);
        check(dE < 1e-5, "T8d GFN-FF pme vs direct Ewald on the skewed cell: |dE| " + sci(dE) + " Eh (mesh error, limit 1e-5), max |dG| " + sci(maxAbs(rp.grad, rd.grad)) + " Eh/Bohr");
        check(std::abs(rp.t.v[0] - rp4.t.v[0]) < 1e-12 && maxAbs(rp.grad, rp4.grad) < 1e-12,
            "T8d pme 4 threads vs 1: " + sci(std::abs(rp.t.v[0] - rp4.t.v[0])) + " Eh, " + sci(maxAbs(rp.grad, rp4.grad)) + " Eh/Bohr (limit 1e-12)");
        const Eigen::Matrix3d Gi = G.inverse();
        std::vector<std::pair<double, int>> dist;
        for (int i = 0; i < m.m_number_atoms; ++i) {
            const Eigen::Vector3d sfr = Gi * m.m_geometry.row(i).transpose();
            double dmin = 1e300;
            for (int k = 0; k < 3; ++k) {
                const double f = sfr[k] - std::floor(sfr[k]);
                dmin = std::min({ dmin, f / Gi.row(k).norm(), (1.0 - f) / Gi.row(k).norm() });
            }
            dist.push_back({ dmin, i });
        }
        std::sort(dist.begin(), dist.end());
        double err_rich = 0.0, gmax = 0.0;
        const double hs[2] = { 2e-4, 1e-4 };
        for (int sidx = 0; sidx < 8; ++sidx) {
            const int a = dist[sidx].second;
            for (int k = 0; k < 3; ++k) {
                double fd[2];
                for (int hi = 0; hi < 2; ++hi) {
                    Geometry gp = m.m_geometry, gm = m.m_geometry;
                    gp(a, k) += hs[hi];
                    gm(a, k) -= hs[hi];
                    fd[hi] = (ip.evaluate(gp, false).t.v[0] - ip.evaluate(gm, false).t.v[0]) / (2.0 * hs[hi]);
                }
                const double an = rp.grad(a, k) * A2B;
                err_rich = std::max(err_rich, std::abs((4.0 * fd[1] - fd[0]) / 3.0 - an));
                gmax = std::max(gmax, std::abs(an));
            }
        }
        check(err_rich < 1e-8, "T8d FD (Richardson of h 2e-4, 1e-4 A) of the assembled gradient with pme on the skewed cell: " + sci(err_rich)
                + " Eh/A (limit 1e-8, max |g| " + sci(gmax) + ")");
    }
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
    if (only.empty() || only == "E1")
        testE1();
    if (only.empty() || only == "T6")
        testT6();
    if (only.empty() || only == "T8")
        testT8();
    if (only == "T6RECT") {
        g_t6_rect = true;
        testT6();
    }
    if (only.empty() || only == "T7")
        testT7();
    if (g_failures == 0)
        std::printf("\nALL PBC TRICLINIC CHECKS PASSED\n");
    else
        std::printf("\n%d PBC TRICLINIC CHECK(S) FAILED\n", g_failures);
    return g_failures == 0 ? 0 : 1;
}
