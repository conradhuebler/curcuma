/*
 * < MD, pressure and NPT of GFN-FF in skewed (triclinic) periodic cells (triclinic stage 5) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * Claude Generated (Dec 2026, docs/GFNFF_TRICLINIC_PLAN_2026-12.md stage 5). AI-generated, machine-tested only.
 *
 * Mode `cpu` (ctest pbc_md_triclinic):
 *  U  cell update in a skewed cell given in a non-reduced basis (a, b, c + a): GFNFF::updateCell(mu A) keeps the
 *     reduction matrix M and gives energy, gradient and virial of a fresh instance set up on the scaled cell (same Ewald
 *     parameters, same absolute D4 radius), 1e-11; Ewald and PME. A cell below the w_min/2 limit is refused, the
 *     instance stays unchanged.
 *  E  MD equivalence (NVE, 40 steps of 0.5 fs, same start velocities): (1) the cell written (a, b, c) vs (a, b, c + a);
 *     (2) the skewed cell (Lx,0,0), (Lx/2,Ly,0), (0,0,Lz) vs the box (Lx, 2Ly, Lz) with two copies; positions compared
 *     modulo the lattice, energies per step, also under Berendsen NPT (same scale factor at every coupling: the pressure is
 *     intensive); (3) two identical CPU runs (4 threads) bitwise.
 *  P  pressure and NPT: (1) tr Xi of the instance and of SimpleMD against -dE/d(eps) of an isotropic strain (FD,
 *     Richardson; the off-diagonal virial is non-zero in a skewed cell); (2) Berendsen and C-rescale: cell = s * cell_0
 *     at every coupling (angles, ratios), shape exact to rounding; (3) direction: a dense skewed water lattice
 *     compressed / expanded by 2 % in length with P0 = pressure of the unscaled start expands / contracts, both barostats;
 *     (4) the w_min limit: a run driven to collapse stops with StopReason::CellLimit at a cell above the limit.
 *  R  restart round trip (cell exact, continued run = uninterrupted run to the 6-decimal restart geometry) and the
 *     trajectory frame's `unitcell` line read back by FileIterator (same cell to the 6 printed decimals).
 *  X  refusals: rect wall with a skewed cell, an anisotropic barostat name.
 * Mode `cuda` (ctest gfnff_gpu_md_triclinic, 77 without CUDA or device): CPU vs CUDA NVE (Ewald and PME) and NPT
 *  (Berendsen, C-rescale), two CUDA runs bitwise, NPT direction on CUDA, no GPU fallback counted.
 * Mode `drift [cuda]` (ctest pbc_md_triclinic_drift / gfnff_gpu_md_triclinic_drift): 512 waters on a lattice in a skewed
 *  cell (80/85/75 deg) and in the cube of equal volume; 250 fs CSVR, then 1 ps NVE with hb_update_force_every 1;
 *  linear drift of Etot per atom per ps of the skewed cell no worse than the cube beyond noise.
 */
#include "src/capabilities/simplemd.h"
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#include "src/core/fileiterator.h"
#include "src/core/gpu_fallback.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "src/tools/cell_geometry.h"
#include "src/tools/pbc_utils.h"
#include "test_molecule_registry.h"
#include "json.hpp"

// Claude Generated (Dec 2026, triclinic stage 5 on ROCm): the same source builds the ROCm variant (target test_pbc_md_rocm_triclinic,
// GFNFF_MD_TRICLINIC_ROCM): `-gpu rocm`; the device probe is the HIP method class (no HIP header in this translation unit).
// The mode words `cuda` and `rocm` both select the GPU runs.
#ifdef GFNFF_MD_TRICLINIC_ROCM
#include "src/core/energy_calculators/qm_methods/gfnff_hip_method.h"
#define TRI_HAVE_GPU 1
static const char* kGpuId = "rocm";
static const char* kGpuLabel = "ROCm";
static bool gpuDeviceAvailable()
{
    Mol w = TestMolecules::TestMoleculeRegistry::createMolecule("H2O_dimer", false).getMolInfo();
    w.m_has_pbc = false;
    GFNFFHipComputationalMethod probe("gfnff", json{ { "verbosity", 0 } });
    return probe.setMolecule(w) && !probe.hasError();
}
#elif defined(USE_CUDA)
#include <cuda_runtime_api.h>
#define TRI_HAVE_GPU 1
static const char* kGpuId = "cuda";
static const char* kGpuLabel = "CUDA";
static bool gpuDeviceAvailable()
{
    int n = 0;
    return cudaGetDeviceCount(&n) == cudaSuccess && n >= 1;
}
#else
static const char* kGpuId = "none";
static const char* kGpuLabel = "no";
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <vector>

using json = nlohmann::json;

#include "generated/parameter_registry.h"
static struct RegistryInitializer {
    RegistryInitializer() { initialize_generated_registry(); }
} registry_initializer;

static int g_failures = 0;
static void check(bool ok, const std::string& what)
{
    std::printf("%s %s\n", ok ? "[PASS]" : "[FAIL]", what.c_str());
    if (!ok)
        ++g_failures;
}
static std::string sci(double v)
{
    char b[32];
    std::snprintf(b, sizeof b, "%.2e", v);
    return b;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;

static Mol registryMol(const char* name) { return TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo(); }

/// Cell matrix (columns = lattice vectors, Angstrom) from lengths in Bohr and angles in degrees.
static Eigen::Matrix3d cellFromParamsBohr(double a, double b, double c, double al, double be, double ga)
{
    return PBCUtils::buildLatticeVectors(a / A2B, b / A2B, c / A2B, al, be, ga);
}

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

/// Random rigid waters (and caffeines) in the cell A (Angstrom), heavy atoms >= dmin apart (as test_pbc_triclinic.cpp).
static Mol packCell(const Eigen::Matrix3d& A, int nwat, int ncaff, unsigned seed, double dmin = 2.9)
{
    const Mol d = registryMol("H2O_dimer");
    const Mol caf = registryMol("caffeine");
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_real_distribution<double> du(-0.05, 0.05);
    Mol m = d;
    m.m_atoms.clear();
    std::vector<Eigen::Vector3d> pos, heavy;
    std::vector<int> Z;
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
    if (placed != nwat + ncaff)
        check(false, "packCell placed all molecules");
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

/// n^3 registry waters on the lattice of the cell A (Angstrom), one orientation: a dense, strained start.
static Mol latticeWater(const Eigen::Matrix3d& A, int n)
{
    const Mol w = registryMol("H2O");
    const Eigen::RowVector3d c = w.m_geometry.colwise().mean();
    double mol[3][3];
    int Zs[3];
    for (int a = 0; a < 3; ++a) {
        Zs[a] = w.m_atoms[a];
        for (int k = 0; k < 3; ++k)
            mol[a][k] = w.m_geometry(a, k) - c(k);
    }
    Mol m = w;
    m.m_atoms.clear();
    m.m_number_atoms = 3 * n * n * n;
    m.m_geometry = Geometry(m.m_number_atoms, 3);
    int r = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const Eigen::Vector3d o = A * Eigen::Vector3d(double(i) / n, double(j) / n, double(k) / n);
                for (int a = 0; a < 3; ++a) {
                    m.m_geometry.row(r++) = (o + Eigen::Vector3d(mol[a][0], mol[a][1], mol[a][2])).transpose();
                    m.m_atoms.push_back(Zs[a]);
                }
            }
    m.m_charge = 0;
    m.m_has_pbc = true;
    m.m_unit_cell = A;
    return m;
}

/// Skewed cell 80/85/75 deg with the volume of the 24.8 A cube (Angstrom).
static Eigen::Matrix3d denseSkewCell()
{
    const double al = 80.0, be = 85.0, ga = 75.0;
    const double ca = std::cos(al * M_PI / 180), cb = std::cos(be * M_PI / 180), cg = std::cos(ga * M_PI / 180);
    const double f = std::sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg);
    const double s = 24.8 / std::cbrt(f);
    return PBCUtils::buildLatticeVectors(s, s, s, al, be, ga);
}

static Eigen::Matrix3d mildCell() { return cellFromParamsBohr(52, 54, 56, 78, 82, 68); }

/// The mild cell's 128 waters with the cell written in the non-reduced basis (a, b, c + a).
static Mol mildNonReduced()
{
    Mol m = packCell(mildCell(), 128, 0, 41);
    m.m_unit_cell.col(2) = mildCell().col(2) + mildCell().col(0);
    return m;
}

/// Largest |x_a - x_b| modulo the lattice of `cell` (Angstrom), rows = atoms.
static double latticeDiff(const Geometry& a, const Geometry& b, const Eigen::Matrix3d& cell)
{
    if (a.rows() != b.rows())
        return 1e30;
    std::string err;
    const PBCUtils::CellGeometry g = PBCUtils::makeCellGeometry(cell, err);
    double m = 0.0;
    for (int i = 0; i < a.rows(); ++i) {
        double dx = a(i, 0) - b(i, 0), dy = a(i, 1) - b(i, 1), dz = a(i, 2) - b(i, 2);
        PBCUtils::minimumImage(g, dx, dy, dz);
        m = std::max(m, std::sqrt(dx * dx + dy * dy + dz * dz));
    }
    return m;
}

static json gfnffBlock(bool pme = false)
{
    json g = json::object();
    g["cache_topology"] = false;
    g["dgam_pi_membership"] = true;   // Known Issue #34: copies with other indices must get the same charges (E2)
    g["ewald_alpha"] = 0.30;
    g["ewald_r_cut"] = 18.0;
    g["ewald_tolerance"] = 1e-14;
    g["eeq_ewald_tol"] = 1e-14;
    g["dispersion_cutoff_bohr"] = 20.0;
    g["hb_update_force_every"] = 1;
    g["gpu_periodic"] = true;
    if (pme) {
        g["pme"] = true;
        g["pme_spacing"] = 1.0;
    }
    return g;
}

struct MDOpt {
    int threads = 4;
    bool gpu = false;
    bool pme = false;
    std::string barostat = "none";
    double p0 = 1.01325, tau_p = 100.0;
    int pcoupl = 1;
    std::string thermostat = "none";
    double coupling = 100.0;
    double max_time = 1e6;
    int dump = 1000000;
    bool pressure_terms = true;   // pressure_lrc / pressure_hb_crossing (false: the virial is the pure model derivative)
};

static json mdController(const MDOpt& o)
{
    json c;
    json& md = c["simplemd"];
    md["method"] = "gfnff";
    md["no_restart"] = true;
    md["thermostat"] = o.thermostat;
    md["coupling"] = o.coupling;
    md["temperature"] = 300.0;
    md["seed"] = 7;
    md["dt"] = 0.5;
    md["max_time"] = o.max_time;
    md["no_center"] = true;
    md["print_frequency"] = 1000000.0;
    md["dump_frequency"] = o.dump;
    md["write_restart_frequency"] = 1000000;
    md["write_unique"] = false;
    md["verbosity"] = 0;
    md["threads"] = o.threads;
    md["barostat"] = o.barostat;
    md["pressure"] = o.p0;
    md["tau_p"] = o.tau_p;
    md["compressibility"] = 4.5e-5;
    md["pcoupl_interval"] = o.pcoupl;
    c["gfnff"] = gfnffBlock(o.pme);
    if (!o.pressure_terms) {
        c["gfnff"]["pressure_lrc"] = false;
        c["gfnff"]["pressure_hb_crossing"] = false;
    }
    c["threads"] = o.threads;
    if (o.gpu) {
        md["gpu"] = kGpuId;
        c["gpu"] = kGpuId;
    }
    return c;
}

static int fallbacks()
{
    int n = 0;
    for (const auto& c : curcuma::gpuFallbackCounts())
        n += c.second;
    return n;
}

/// One MD run as a record of every step (positions, Epot, cell).
struct Track {
    bool ok = false;
    std::vector<Geometry> x;
    std::vector<double> epot, etot, p;
    std::vector<Eigen::Matrix3d> cell;
    Geometry v0;
    double p_first = 0.0, trxi_first = 0.0;
    SimpleMD::StopReason stop = SimpleMD::StopReason::Running;
    long events = 0;
};

static Track runMD(const Mol& m, const MDOpt& o, int steps, const std::string& name, const Geometry* v0 = nullptr)
{
    Track t;
    SimpleMD sim(mdController(o), true);
    sim.overrideBasename(name);
    sim.setMolecule(curcuma::Molecule(m));
    if (!sim.Initialise())
        return t;
    sim.prepareRun();
    if (v0)
        sim.setVelocities(*v0);
    t.v0 = sim.velocities();
    t.trxi_first = sim.virialTraceEh();
    for (int s = 0; s < steps; ++s) {
        const bool go = sim.step();
        t.x.push_back(sim.positions());
        t.epot.push_back(sim.potentialEnergy());
        t.etot.push_back(sim.potentialEnergy() + sim.kineticEnergy());
        t.cell.push_back(sim.unitCell());
        t.p.push_back(sim.pressureBar());
        if (s == 0)
            t.p_first = sim.pressureBar();
        if (!go)
            break;
    }
    t.stop = sim.stopReason();
    t.events = sim.barostatEvents();
    t.ok = static_cast<int>(t.x.size()) == steps;
    sim.finalizeRun();
    return t;
}

// ---------------------------------------------------------------------------------------------------------------------
// U: cell update of a skewed cell

static json instanceConfig(bool pme, int threads = 1)
{
    json c = gfnffBlock(pme);
    c.erase("gpu_periodic");
    c["verbosity"] = 0;
    c["threads"] = threads;
    c["pressure_lrc"] = false;
    c["pressure_hb_crossing"] = false;
    return c;
}

static Mol scaled(const Mol& m, double mu)
{
    Mol s = m;
    s.m_geometry *= mu;
    s.m_unit_cell *= mu;
    return s;
}

static void testU(bool pme)
{
    const char* tag = pme ? "PME" : "Ewald";
    const Mol m0 = mildNonReduced();
    GFNFF a(instanceConfig(pme));
    a.setWantVirial(true);
    if (!a.InitialiseMolecule(m0)) {
        check(false, std::string("U init ") + tag);
        return;
    }
    a.freezeCutoffsForCellChanges(0.15);
    const Eigen::Matrix3i M0 = a.engineCellBohr().reductionMatrix();
    a.Calculation(true);
    const double mu = 1.004;
    const Mol m1 = scaled(m0, mu);
    a.updateCell(m1.m_unit_cell);
    a.UpdateMolecule(m1.m_geometry);
    const double e1 = a.Calculation(true);
    const Matrix g1 = a.getWorkspace()->gradient();
    const Eigen::Matrix3d x1 = a.virial();
    const Eigen::Matrix3i M1 = a.engineCellBohr().reductionMatrix();
    GFNFF b(instanceConfig(pme));
    b.setWantVirial(true);
    b.InitialiseMolecule(m1);
    const double e2 = b.Calculation(true);
    const Matrix g2 = b.getWorkspace()->gradient();
    const Eigen::Matrix3d x2 = b.virial();
    const double dg = (g1 - g2).cwiseAbs().maxCoeff(), dx = (x1 - x2).cwiseAbs().maxCoeff();
    std::printf("U %s: M = [%d %d %d; %d %d %d; %d %d %d] (reduced %d); mu %.3f: E %.12f / %.12f\n", tag, M0(0, 0), M0(0, 1), M0(0, 2), M0(1, 0),
        M0(1, 1), M0(1, 2), M0(2, 0), M0(2, 1), M0(2, 2), a.engineCellBohr().reduced ? 1 : 0, mu, e1, e2);
    check(a.engineCellBohr().reduced && M1 == M0 && b.engineCellBohr().reductionMatrix() == M0,
        std::string("U ") + tag + ": the non-reduced input is reduced (M != I) and updateCell keeps M");
    check(std::abs(e1 - e2) < 1e-11 && dg < 1e-11 && dx < 1e-10,
        std::string("U ") + tag + ": updated instance == fresh instance on the scaled skewed cell: dE " + sci(e1 - e2) + " Eh, dG " + sci(dg)
            + " Eh/Bohr, dXi " + sci(dx) + " Eh (limits 1e-11, 1e-11, 1e-10)");
    // limit: w_min shrinks with the cell; a cell below it is refused and nothing changes
    bool threw = false;
    std::string why;
    try {
        a.updateCell(m0.m_unit_cell * 0.85);
    } catch (const std::exception& e) {
        threw = true;
        why = e.what();
    }
    a.UpdateMolecule(m1.m_geometry);
    const double e3 = a.Calculation(true);
    std::printf("U %s: refused: %.160s\n", tag, why.c_str());
    check(threw && why.find("w_min") != std::string::npos && e3 == e1,
        std::string("U ") + tag + ": a cell below w_min/2 of a cutoff is refused (message names w_min), instance unchanged");
}

/* U-tie: the cell a = (50, 0, 0), b = (-25, 54.54, 0), c = (0, 0, 60) Bohr written as (a, 2a + b, c). Its reduction has a
 * tie (b and a + b are equally short; a hexagonal tie would not do: with |a| = |b| both bases span the same mesh), so a fresh reduction of a scaled copy picks either basis depending on rounding (measured: about half of
 * 2000 scale factors flip). updateCell must keep M: the updated PME energy equals a fresh instance that takes the old
 * reduced basis as given (dev_cell_reduce false), while a fresh reduction of the same cell lands on another basis and another
 * PME mesh (printed; must differ, otherwise the check could not see a re-reduction). */
static void testUTie()
{
    // |a| = 50, |b| = |a + b| = 60 Bohr (b.a = -|a|^2/2): a tie between bases whose PME meshes differ (K_a != K_b)
    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    H(0, 0) = 50.0;
    H(0, 1) = -25.0;
    H(1, 1) = std::sqrt(60.0 * 60.0 - 25.0 * 25.0);
    H(2, 2) = 60.0;
    H /= A2B;
    Mol m0 = packCell(H, 120, 0, 77);
    m0.m_unit_cell.col(1) = H.col(1) + 2.0 * H.col(0);
    GFNFF a(instanceConfig(true));
    if (!a.InitialiseMolecule(m0)) {
        check(false, "U-tie init");
        return;
    }
    a.freezeCutoffsForCellChanges(0.15);
    a.Calculation(false);
    const Eigen::Matrix3i M0 = a.engineCellBohr().reductionMatrix();
    double mu_flip = 0.0;
    std::string err;
    for (int k = 1; k <= 200 && mu_flip == 0.0; ++k) {
        const double mu = 1.0 + 1e-4 * k / 7.0;
        if (PBCUtils::makeCellGeometry(mu * m0.m_unit_cell * A2B, err).reductionMatrix() != M0)
            mu_flip = mu;
    }
    check(mu_flip > 0.0, "U-tie: a scale factor exists where a fresh reduction picks another basis (mu = " + std::to_string(mu_flip) + ")");
    if (mu_flip == 0.0)
        return;
    const Mol m1 = scaled(m0, mu_flip);
    a.updateCell(m1.m_unit_cell);
    a.UpdateMolecule(m1.m_geometry);
    const double e_upd = a.Calculation(false);
    Mol keep = m1;
    keep.m_unit_cell = m1.m_unit_cell * M0.cast<double>();   // the old reduced basis, scaled
    json nored = instanceConfig(true);
    nored["dev_cell_reduce"] = false;
    GFNFF b(nored);
    b.InitialiseMolecule(keep);
    const double e_keep = b.Calculation(false);
    GFNFF c(instanceConfig(true));
    c.InitialiseMolecule(m1);
    const double e_fresh = c.Calculation(false);
    std::printf("U-tie: mu %.8f; E updated %.12f, old basis kept %.12f, fresh reduction %.12f (PME mesh of another basis)\n", mu_flip, e_upd, e_keep, e_fresh);
    check(a.engineCellBohr().reductionMatrix() == M0 && std::abs(e_upd - e_keep) < 1e-11,
        "U-tie: updateCell keeps M through a reduction tie: E(updated) - E(old basis) " + sci(e_upd - e_keep) + " Eh (limit 1e-11)");
    check(std::abs(e_fresh - e_keep) > 1e-9, "U-tie: a re-reduction would change the PME energy by " + sci(e_fresh - e_keep) + " Eh (> 1e-9: the check is sensitive)");
}

// ---------------------------------------------------------------------------------------------------------------------
// E: equivalence of trajectories

static void testE()
{
    std::printf("\n== E: MD equivalence ==\n");
    const int steps = 40;
    MDOpt o;
    // (1) the same lattice in two bases
    {
        Mol mr = packCell(mildCell(), 128, 0, 41);
        Mol mn = mr;
        mn.m_unit_cell.col(2) = mildCell().col(2) + mildCell().col(0);
        const Track a = runMD(mr, o, steps, "pbc_md_tri_e1a");
        const Track b = runMD(mn, o, steps, "pbc_md_tri_e1b", &a.v0);
        double dx = 0.0, de = 0.0;
        for (size_t s = 0; s < a.x.size() && s < b.x.size(); ++s) {
            dx = std::max(dx, latticeDiff(a.x[s], b.x[s], mildCell()));
            de = std::max(de, std::abs(a.epot[s] - b.epot[s]));
        }
        std::printf("E1: %zu / %zu steps; Epot %.10f -> %.10f\n", a.x.size(), b.x.size(), a.epot.front(), a.epot.back());
        check(a.ok && b.ok && dx < 1e-8 && de < 1e-9, "E1 NVE (a, b, c) vs (a, b, c + a), 40 steps: positions mod lattice " + sci(dx) + " A, Epot " + sci(de) + " Eh (limits 1e-8, 1e-9)");
        const Track c = runMD(mr, o, steps, "pbc_md_tri_e1c");
        bool bitwise = c.ok && c.x.size() == a.x.size();
        for (size_t s = 0; bitwise && s < a.x.size(); ++s)
            bitwise = (a.x[s].array() == c.x[s].array()).all() && a.epot[s] == c.epot[s];
        check(bitwise, "E3 two identical CPU runs (4 threads), 40 steps: positions and energies bitwise");
    }
    // (2) skewed cell vs its rectangular supercell
    {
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
        const Track a = runMD(cell, o, steps, "pbc_md_tri_e2a");
        Geometry v2(2 * N, 3);
        v2.topRows(N) = a.v0;
        v2.bottomRows(N) = a.v0;
        const Track b = runMD(sup, o, steps, "pbc_md_tri_e2b", &v2);
        double dx = 0.0, de = 0.0;
        for (size_t s = 0; s < a.x.size() && s < b.x.size(); ++s) {
            dx = std::max({ dx, latticeDiff(a.x[s], b.x[s].topRows(N), S), latticeDiff(a.x[s], b.x[s].bottomRows(N), S) });
            de = std::max(de, std::abs(b.epot[s] - 2.0 * a.epot[s]));
        }
        std::printf("E2: %d / %d atoms, Epot %.10f, box/2 %.10f (last step)\n", N, 2 * N, a.epot.back(), b.epot.back() / 2.0);
        check(a.ok && b.ok && dx < 1e-8 && de < 1e-8,
            "E2 NVE skewed cell vs box (Lx, 2Ly, Lz) with two copies, 40 steps: positions of both copies mod lattice " + sci(dx) + " A, |E_box - 2 E_skew| " + sci(de) + " Eh (limits 1e-8, 1e-8)");
        // the same under Berendsen NPT: the pressure is intensive, so both cells get the same mu at every coupling
        MDOpt on = o;
        on.barostat = "berendsen";
        on.pcoupl = 1;
        const Track an = runMD(cell, on, steps, "pbc_md_tri_e2c", &a.v0);
        const Track bn = runMD(sup, on, steps, "pbc_md_tri_e2d", &v2);
        double dxn = 0.0, den = 0.0, dmu = 0.0;
        for (size_t s = 0; s < an.x.size() && s < bn.x.size(); ++s) {
            dxn = std::max({ dxn, latticeDiff(an.x[s], bn.x[s].topRows(N), an.cell[s]), latticeDiff(an.x[s], bn.x[s].bottomRows(N), an.cell[s]) });
            den = std::max(den, std::abs(bn.epot[s] - 2.0 * an.epot[s]));
            dmu = std::max(dmu, std::abs(an.cell[s](0, 0) / S(0, 0) - bn.cell[s](0, 0) / Lx));
        }
        std::printf("E2 NPT: scale %.9f (skew) / %.9f (box) after %zu couplings\n", an.cell.back()(0, 0) / S(0, 0), bn.cell.back()(0, 0) / Lx, an.x.size());
        check(an.ok && bn.ok && an.events == steps && bn.events == steps && dxn < 1e-8 && den < 1e-8 && dmu < 1e-12 && std::abs(an.cell.back()(0, 0) / S(0, 0) - 1.0) > 1e-5,
            "E2 Berendsen NPT skewed cell vs box with two copies, 40 couplings: positions " + sci(dxn) + " A, |E_box - 2 E_skew| " + sci(den) + " Eh, cell scale " + sci(dmu)
                + " (limits 1e-8, 1e-8, 1e-12)");
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// P: pressure and NPT

static void testP1()
{
    const Mol m0 = mildNonReduced();
    GFNFF a(instanceConfig(false));
    a.setWantVirial(true);
    a.InitialiseMolecule(m0);
    a.freezeCutoffsForCellChanges(0.15);
    a.Calculation(true);
    const Eigen::Matrix3d Xi = a.virial();
    auto energyAt = [&](double eps) {
        const Mol s = scaled(m0, 1.0 + eps);
        a.updateCell(s.m_unit_cell);
        a.UpdateMolecule(s.m_geometry);
        return a.Calculation(false);
    };
    // h = 1e-6: at h = 1e-5 one D4 pair of this cell crosses the sharp 20 Bohr radius inside the stencil (FD of the
    // dispersion term 1.3e-3 Eh off; the crossing is the impulsive term V-LRC covers statistically, docs/NPT.md)
    const double h = 1e-6;
    const double d1 = (energyAt(h) - energyAt(-h)) / (2 * h), d2 = (energyAt(2 * h) - energyAt(-2 * h)) / (4 * h);
    const double fd = -(4.0 * d1 - d2) / 3.0;   // = tr Xi for r -> (1 + eps) r
    const double rel = std::abs(fd - Xi.trace()) / std::abs(Xi.trace());
    const double aniso = std::max({ std::abs(Xi(0, 0) - Xi.trace() / 3), std::abs(Xi(1, 1) - Xi.trace() / 3), std::abs(Xi(2, 2) - Xi.trace() / 3) });
    const double offd = std::max({ std::abs(Xi(0, 1)), std::abs(Xi(0, 2)), std::abs(Xi(1, 2)) });
    std::printf("P1: tr Xi %.10f Eh, FD %.10f Eh; diag %.6f %.6f %.6f, max off-diagonal %.3e Eh\n", Xi.trace(), fd, Xi(0, 0), Xi(1, 1), Xi(2, 2), offd);
    check(rel < 1e-6, "P1 tr Xi (3x3 virial of the skewed cell) vs -dE/d(eps) of the isotropic strain (FD, Richardson): relative " + sci(rel) + " (limit 1e-6)");
    check(aniso > 1e-3 * std::abs(Xi.trace()) && offd > 1e-6,
        "P1 the tensor is anisotropic (max |Xi_aa - tr/3| " + sci(aniso) + " Eh) with off-diagonal parts: a wrong component would be visible");
    // SimpleMD reads the same trace (pressure terms off, so the virial is the model derivative)
    MDOpt o;
    o.threads = 1;
    o.barostat = "berendsen";
    o.pcoupl = 1000;
    o.pressure_terms = false;
    SimpleMD sim(mdController(o), true);
    sim.overrideBasename("pbc_md_tri_p1");
    sim.setMolecule(curcuma::Molecule(m0));
    const bool ok = sim.Initialise();
    if (ok) {
        sim.prepareRun();
        sim.step();
    }
    // after the first step the positions moved; compare the SimpleMD trace at step 0 via a fresh instance at those positions
    GFNFF c(instanceConfig(false));
    c.setWantVirial(true);
    Mol mt = m0;
    if (ok)
        mt.m_geometry = sim.positions();
    c.InitialiseMolecule(mt);
    c.freezeCutoffsForCellChanges(0.15);
    c.Calculation(true);
    const double rel_md = ok ? std::abs(sim.virialTraceEh() - c.virial().trace()) / std::abs(c.virial().trace()) : 1.0;
    std::printf("P1: SimpleMD tr Xi after step 1 %.10f, instance %.10f; P %.3f bar\n", sim.virialTraceEh(), c.virial().trace(), sim.pressureBar());
    check(ok && rel_md < 1e-9, "P1 SimpleMD pressure uses tr Xi of the full tensor: relative " + sci(rel_md) + " (limit 1e-9)");
    if (ok)
        sim.finalizeRun();
}

static void shapeCheck(const char* tag, const Track& t, const Eigen::Matrix3d& c0, long expected_events)
{
    const std::vector<double> p0 = PBCUtils::getLatticeParameters(c0);
    double dang = 0.0, drat = 0.0, dmat = 0.0, smin = 1e30, smax = 0.0;
    for (const auto& c : t.cell) {
        const std::vector<double> p = PBCUtils::getLatticeParameters(c);
        for (int k = 3; k < 6; ++k)
            dang = std::max(dang, std::abs(p[k] - p0[k]));
        drat = std::max({ drat, std::abs(p[1] / p[0] - p0[1] / p0[0]), std::abs(p[2] / p[0] - p0[2] / p0[0]) });
        const double s = p[0] / p0[0];
        smin = std::min(smin, s);
        smax = std::max(smax, s);
        dmat = std::max(dmat, (c - s * c0).cwiseAbs().maxCoeff() / c0.cwiseAbs().maxCoeff());
    }
    std::printf("P2 %s: %ld couplings, scale %.6f .. %.6f; max |d angle| %.2e deg, |d ratio| %.2e, |C - s C0|/|C0| %.2e\n", tag, t.events, smin, smax,
        dang, drat, dmat);
    check(t.ok && t.events == expected_events && smax - smin > 1e-5, std::string("P2 ") + tag + ": the barostat changed the skewed cell at every coupling");
    check(dang < 1e-10 && drat < 1e-13 && dmat < 1e-13,
        std::string("P2 ") + tag + ": isotropic scaling keeps the cell shape (angles " + sci(dang) + " deg, ratios " + sci(drat) + ", matrix " + sci(dmat)
            + "; limits 1e-10, 1e-13, 1e-13)");
}

static void testP2(bool gpu)
{
    const Mol m0 = mildNonReduced();
    for (const char* b : { "berendsen", "crescale" }) {
        MDOpt o;
        o.gpu = gpu;
        o.barostat = b;
        o.thermostat = std::string(b) == "crescale" ? "csvr" : "none";
        o.pcoupl = 1;
        const Track t = runMD(m0, o, 30, std::string("pbc_md_tri_p2_") + b);
        shapeCheck(b, t, m0.m_unit_cell, 30);
    }
}

/// CSVR heat-up at a fixed cell (coupling 20 fs): returns the structure (positions) and the velocities after `steps`.
static std::pair<Mol, Geometry> heatUp(const Mol& m, bool gpu, int steps, const std::string& name)
{
    MDOpt eq;
    eq.gpu = gpu;
    eq.threads = 8;
    eq.thermostat = "csvr";
    eq.coupling = 20.0;
    SimpleMD heat(mdController(eq), true);
    heat.overrideBasename(name);
    heat.setMolecule(curcuma::Molecule(m));
    Mol me = m;
    if (!heat.Initialise())
        return { me, Geometry() };
    heat.prepareRun();
    for (int s = 0; s < steps; ++s)
        heat.step();
    me.m_geometry = heat.positions();
    const Geometry v = heat.velocities();
    heat.finalizeRun();
    return { me, v };
}

static double mean(const std::vector<double>& v)
{
    double s = 0.0;
    for (double x : v)
        s += x;
    return v.empty() ? 0.0 : s / v.size();
}

/* Direction of the volume response: the dense skewed water lattice is heated for 200 fs at a fixed cell; P_ref is the
 * mean pressure of 40 NVE steps from there. The same state scaled by s = 0.97 (compressed) and 1.03 (expanded), same
 * velocities, runs 40 steps with the barostat every step and P0 = P_ref: the compressed start (mean P above P_ref) must
 * gain volume, the expanded one lose volume. Berendsen and C-rescale. */
static void testP3(bool gpu)
{
    const auto hv = heatUp(latticeWater(denseSkewCell(), 8), gpu, 400, "pbc_md_tri_p3heat");
    const Mol& base = hv.first;
    MDOpt ref;
    ref.gpu = gpu;
    ref.threads = 8;
    ref.barostat = "berendsen";
    ref.pcoupl = 100000;
    const Track r = runMD(base, ref, 40, "pbc_md_tri_p3ref", &hv.second);
    const double p_ref = mean(r.p);
    std::printf("P3%s: %d atoms, reference pressure (mean of 40 NVE steps after 200 fs CSVR) %.1f bar\n", gpu ? (std::string(" ") + kGpuLabel).c_str() : "", base.m_number_atoms, p_ref);
    for (const char* b : { "berendsen", "crescale" }) {
        for (double s : { 0.97, 1.03 }) {
            MDOpt o = ref;
            o.barostat = b;
            o.pcoupl = 1;
            o.p0 = p_ref;
            o.thermostat = std::string(b) == "crescale" ? "csvr" : "none";
            const Track t = runMD(scaled(base, s), o, 40, std::string("pbc_md_tri_p3_") + b, &hv.second);
            const double v0 = std::abs(base.m_unit_cell.determinant()) * s * s * s;
            const double v1 = t.cell.empty() ? 0.0 : std::abs(t.cell.back().determinant());
            const double pm = mean(t.p);
            std::printf("P3 %s s=%.2f: mean P %.1f bar (P0 %.1f), V %.2f -> %.2f A^3 (%+.4f %%)\n", b, s, pm, p_ref, v0, v1, 100.0 * (v1 / v0 - 1.0));
            const bool right = s < 1.0 ? (pm > p_ref && v1 > v0) : (pm < p_ref && v1 < v0);
            check(t.ok && right, std::string("P3 ") + b + (gpu ? std::string(" (") + kGpuLabel + ")" : std::string()) + (s < 1.0 ? ": compressed start (P > P0) gains volume" : ": expanded start (P < P0) loses volume"));
        }
    }
}

static void testP4()
{
    const Mol base = latticeWater(denseSkewCell(), 8);
    std::string err;
    const PBCUtils::CellGeometry g0 = PBCUtils::makeCellGeometry(base.m_unit_cell * A2B, err);
    MDOpt o;
    o.threads = 8;
    o.barostat = "berendsen";
    o.p0 = 2.0e5;
    o.pcoupl = 1;
    const Track t = runMD(base, o, 30, "pbc_md_tri_p4");
    const PBCUtils::CellGeometry g1 = PBCUtils::makeCellGeometry((t.cell.empty() ? base.m_unit_cell : t.cell.back()) * A2B, err);
    std::printf("P4: w_min %.4f -> %.4f Bohr after %zu steps, stop reason %d\n", g0.minWidth(), g1.minWidth(), t.x.size(), static_cast<int>(t.stop));
    check(t.stop == SimpleMD::StopReason::CellLimit && g1.minWidth() > 2.0 * 21.2 && g1.minWidth() < g0.minWidth(),
        "P4 collapse of the skewed cell stops with CellLimit at a cell whose w_min (" + std::to_string(g1.minWidth()) + " Bohr) is above twice the HB search radius");
}

// ---------------------------------------------------------------------------------------------------------------------
// R: restart and trajectory

/* Restart round trip of an NPT run (Berendsen every 2 steps, no thermostat): run A writes its restart state after 20
 * steps and continues 20 steps; run B starts from the file. The cell is stored as 9 full-precision numbers (exact), the
 * positions and velocities with 6 decimals (Tools::Geometry2String, about 3 significant digits of a velocity), so B
 * follows A only to that precision; the same construction on an orthorhombic box is printed as the control. */
static std::pair<double, double> restartRoundTrip(const Mol& m0, const std::string& tag, bool check_traj)
{
    MDOpt o;
    o.barostat = "berendsen";
    o.pcoupl = 2;
    o.dump = 10;
    const std::string file = "pbc_md_tri_restart_" + tag + ".json";
    const std::string base_a = "pbc_md_tri_ra_" + tag;
    std::vector<double> e_cont;
    Eigen::Matrix3d c_saved, c_cont;
    {
        SimpleMD sim(mdController(o), true);
        sim.overrideBasename(base_a);
        sim.setMolecule(curcuma::Molecule(m0));
        check(sim.Initialise(), "R " + tag + " set up");
        sim.prepareRun();
        for (int s = 0; s < 20; ++s)
            sim.step();
        c_saved = sim.unitCell();
        json restart;
        restart["MD"] = sim.restartState();
        std::ofstream(file) << restart << std::endl;
        for (int s = 0; s < 20; ++s) {
            sim.step();
            e_cont.push_back(sim.potentialEnergy());
        }
        c_cont = sim.unitCell();
        sim.finalizeRun();
    }
    if (check_traj) {   // the trajectory's last frame: its unitcell line read back
        FileIterator it(base_a + ".snapshots/" + base_a + ".trj.xyz", true);
        curcuma::Molecule last;
        int frames = 0;
        while (!it.AtEnd()) {
            last = it.Next();
            ++frames;
        }
        const double d = frames > 0 ? (last.getUnitCell() - c_cont).cwiseAbs().maxCoeff() : 1e30;
        std::string err;
        const auto gr = PBCUtils::makeCellGeometry(last.getUnitCell(), err), gc = PBCUtils::makeCellGeometry(c_cont, err);
        std::printf("R %s: %d frames read, last frame cell vs run cell %.2e A\n", tag.c_str(), frames, d);
        check(frames >= 4 && d < 5e-6 && gr.reductionMatrix() == gc.reductionMatrix() && !gr.ortho,
            "R trajectory frame carries the skewed user cell (read back to the 6 printed decimals: " + sci(d) + " A, same reduction M)");
    }
    json c = mdController(o);
    c["simplemd"]["restart_file"] = file;
    c["simplemd"]["no_restart"] = false;
    SimpleMD sim(c, true);
    sim.overrideBasename("pbc_md_tri_rb_" + tag);
    sim.setMolecule(curcuma::Molecule(m0));
    check(sim.Initialise(), "R " + tag + " set up from the restart file");
    check((sim.unitCell().array() == c_saved.array()).all(), "R " + tag + ": the restart file carries the cell exactly (9 numbers)");
    sim.prepareRun();
    double de = 0.0;
    for (int s = 0; s < 20; ++s) {
        sim.step();
        de = std::max(de, std::abs(sim.potentialEnergy() - e_cont[s]));
    }
    const double dc = (sim.unitCell() - c_cont).cwiseAbs().maxCoeff();
    std::printf("R %s: continued vs uninterrupted, 20 steps: max |dEpot| %.2e Eh, cell %.2e A\n", tag.c_str(), de, dc);
    sim.finalizeRun();
    return { de, dc };
}

static void testR()
{
    std::printf("\n== R: restart and trajectory ==\n");
    const auto sk = restartRoundTrip(mildNonReduced(), "skew", true);
    Mol box = packCell(Eigen::Vector3d(52.0 / A2B, 54.0 / A2B, 56.0 / A2B).asDiagonal(), 128, 0, 41);
    const auto bx = restartRoundTrip(box, "box", false);
    check(sk.first < 1e-3 && sk.second < 1e-4,
        "R restarted NPT run follows the uninterrupted one to the restart precision: Epot " + sci(sk.first) + " Eh, cell " + sci(sk.second)
            + " A (limits 1e-3, 1e-4; orthorhombic control " + sci(bx.first) + " Eh, " + sci(bx.second) + " A)");
}

static void testX()
{
    std::printf("\n== X: refusals ==\n");
    const Mol m0 = mildNonReduced();
    {
        MDOpt o;
        json c = mdController(o);
        c["simplemd"]["wall_type"] = "rect";
        c["simplemd"]["wall_potential"] = "pbc";
        SimpleMD sim(c, true);
        sim.overrideBasename("pbc_md_tri_x1");
        sim.setMolecule(curcuma::Molecule(m0));
        check(!sim.Initialise(), "X rect wall (wall_potential pbc) with a skewed cell is refused");
    }
    {
        MDOpt o;
        o.barostat = "anisotropic";
        SimpleMD sim(mdController(o), true);
        sim.overrideBasename("pbc_md_tri_x2");
        sim.setMolecule(curcuma::Molecule(m0));
        check(!sim.Initialise(), "X an anisotropic barostat is refused (shape changes would need a re-reduction)");
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// CUDA: CPU vs GPU

static void compareTracks(const char* tag, const Track& a, const Track& b, const Eigen::Matrix3d& cell, double tol_x, double tol_e, double tol_c)
{
    double dx = 0.0, de = 0.0, dc = 0.0;
    for (size_t s = 0; s < a.x.size() && s < b.x.size(); ++s) {
        dx = std::max(dx, latticeDiff(a.x[s], b.x[s], b.cell[s]));
        de = std::max(de, std::abs(a.epot[s] - b.epot[s]));
        dc = std::max(dc, (a.cell[s] - b.cell[s]).cwiseAbs().maxCoeff());
    }
    (void)cell;
    std::printf("%s: %zu / %zu steps, events %ld / %ld; positions %.2e A, Epot %.2e Eh, cell %.2e A\n", tag, a.x.size(), b.x.size(), a.events, b.events, dx,
        de, dc);
    check(a.ok && b.ok && a.events == b.events && dx < tol_x && de < tol_e && dc < tol_c,
        std::string(tag) + ": positions " + sci(dx) + " A, Epot " + sci(de) + " Eh, cell " + sci(dc) + " A (limits " + sci(tol_x) + ", " + sci(tol_e) + ", "
            + sci(tol_c) + ")");
}

static int runCuda()
{
#ifndef TRI_HAVE_GPU
    std::printf("built without a GPU backend: skipped\n");
    return 77;
#else
    if (!gpuDeviceAvailable()) {
        std::printf("no %s device: skipped\n", kGpuLabel);
        return 77;
    }
    const int fb0 = fallbacks();
    const Mol m0 = mildNonReduced();
    for (bool pme : { false, true }) {
        MDOpt oc;
        oc.pme = pme;
        MDOpt og = oc;
        og.gpu = true;
        const Track a = runMD(m0, oc, 40, "pbc_md_tri_c1cpu");
        const Track b = runMD(m0, og, 40, "pbc_md_tri_c1gpu", &a.v0);
        compareTracks((std::string("C1 NVE CPU vs ") + kGpuLabel + (pme ? ", PME, 40 steps" : ", Ewald, 40 steps")).c_str(), a, b, m0.m_unit_cell, 1e-8, 1e-8, 1e-15);
    }
    const Mol dense = latticeWater(denseSkewCell(), 8);
    for (const char* bar : { "berendsen", "crescale" }) {
        MDOpt oc;
        oc.threads = 8;
        oc.barostat = bar;
        oc.pcoupl = 1;
        oc.thermostat = std::string(bar) == "crescale" ? "csvr" : "none";
        MDOpt og = oc;
        og.gpu = true;
        const Track a = runMD(dense, oc, 30, std::string("pbc_md_tri_c2cpu_") + bar);
        const Track b = runMD(dense, og, 30, std::string("pbc_md_tri_c2gpu_") + bar, &a.v0);
        compareTracks((std::string("C2 NPT ") + bar + std::string(" CPU vs ") + kGpuLabel + ", 1536 atoms, 30 couplings").c_str(), a, b, dense.m_unit_cell, 1e-7, 1e-7, 1e-9);
        if (std::string(bar) == "crescale") {
            const Track c = runMD(dense, og, 30, "pbc_md_tri_c3gpu", &a.v0);
            bool bitwise = c.ok && c.x.size() == b.x.size();
            for (size_t s = 0; bitwise && s < b.x.size(); ++s)
                bitwise = (b.x[s].array() == c.x[s].array()).all() && b.epot[s] == c.epot[s] && (b.cell[s].array() == c.cell[s].array()).all();
            check(bitwise, std::string("C3 two ") + kGpuLabel + " NPT crescale runs, 30 steps: positions, energies and cells bitwise");
        }
    }
    testP2(true);
    testP3(true);
    const int fb1 = fallbacks();
    check(fb1 == fb0, std::string(kGpuLabel) + " runs counted no GPU fallback (" + std::to_string(fb1 - fb0) + ")");
    return 0;
#endif
}

// ---------------------------------------------------------------------------------------------------------------------
// drift

struct Drift {
    double slope = 0.0, se = 0.0, rms = 0.0;   // Eh per atom per ps, its standard error, Eh per atom
    bool ok = false;
};

static Drift nveDrift(const Mol& m, bool gpu, const char* tag)
{
    Drift d;
    const auto hv = heatUp(m, gpu, 500, std::string("pbc_md_tri_drift_heat_") + tag);
    if (hv.second.rows() != m.m_number_atoms)
        return d;
    const Mol& me = hv.first;
    const Geometry& v = hv.second;
    MDOpt nve;
    nve.gpu = gpu;
    nve.threads = 8;
    nve.thermostat = "none";
    const int steps = 2000;
    const Track t = runMD(me, nve, steps, std::string("pbc_md_tri_drift_nve_") + tag, &v);
    if (!t.ok)
        return d;
    const int n = static_cast<int>(t.etot.size());
    double mt = 0.0, me_ = 0.0;
    for (int i = 0; i < n; ++i) {
        mt += i * 0.0005;
        me_ += t.etot[i];
    }
    mt /= n;
    me_ /= n;
    double sxx = 0.0, sxy = 0.0;
    for (int i = 0; i < n; ++i) {
        sxx += (i * 0.0005 - mt) * (i * 0.0005 - mt);
        sxy += (i * 0.0005 - mt) * (t.etot[i] - me_);
    }
    const double b = sxy / sxx;
    double rss = 0.0;
    for (int i = 0; i < n; ++i) {
        const double r = t.etot[i] - me_ - b * (i * 0.0005 - mt);
        rss += r * r;
    }
    const double N = m.m_number_atoms;
    d.slope = b / N;
    d.rms = std::sqrt(rss / n) / N;
    // the residuals are strongly correlated: the standard error uses blocks of 100 steps (20 blocks) instead of n
    d.se = std::sqrt(rss / (n - 2) / sxx) * std::sqrt(100.0) / N;
    d.ok = true;
    std::printf("drift %s: %d atoms, Etot %.6f -> %.6f Eh; slope %.3e Eh/atom/ps (block s.e. %.2e), rms %.2e Eh/atom\n", tag, m.m_number_atoms, t.etot.front(),
        t.etot.back(), d.slope, d.se, d.rms);
    return d;
}

static void testDrift(bool gpu)
{
    const Mol skew = latticeWater(denseSkewCell(), 8);
    const Mol box = latticeWater(Eigen::Matrix3d::Identity() * 24.8, 8);
    std::printf("volumes: skew %.3f A^3, cube %.3f A^3\n", std::abs(skew.m_unit_cell.determinant()), std::abs(box.m_unit_cell.determinant()));
    const Drift ds = nveDrift(skew, gpu, gpu ? "skew_cuda" : "skew_cpu");
    const Drift db = nveDrift(box, gpu, gpu ? "box_cuda" : "box_cpu");
    const double allowed = std::abs(db.slope) + 3.0 * std::sqrt(ds.se * ds.se + db.se * db.se) + 1e-7;
    check(ds.ok && db.ok && std::abs(ds.slope) <= allowed && ds.rms <= 2.0 * db.rms + 1e-7,
        std::string("drift ") + (gpu ? kGpuLabel : "CPU") + ": |slope| skewed " + sci(std::abs(ds.slope)) + " <= cube " + sci(std::abs(db.slope))
            + " + 3 s.e. + 1e-7 = " + sci(allowed) + " Eh/atom/ps; rms skewed " + sci(ds.rms) + " <= 2 x cube " + sci(db.rms) + " + 1e-7");
}

int main(int argc, char** argv)
{
    CurcumaLogger::set_verbosity(0);
    const std::string mode = argc > 1 ? argv[1] : "cpu";
    const bool cuda = argc > 2 && (std::strcmp(argv[2], "cuda") == 0 || std::strcmp(argv[2], "rocm") == 0);
    if (mode == "cuda" || mode == "rocm") {
        const int rc = runCuda();
        if (rc == 77)
            return 77;
    } else if (mode == "drift") {
#ifndef TRI_HAVE_GPU
        if (cuda) {
            std::printf("built without a GPU backend: skipped\n");
            return 77;
        }
#else
        if (cuda && !gpuDeviceAvailable()) {
            std::printf("no %s device: skipped\n", kGpuLabel);
            return 77;
        }
#endif
        testDrift(cuda);
    } else {
        const char* only = argc > 2 ? argv[2] : nullptr;
        auto run = [&](char c) { return !only || std::strchr(only, c); };
        if (run('U')) {
            std::printf("\n== U: cell update ==\n");
            testU(false);
            testU(true);
            testUTie();
        }
        if (run('E'))
            testE();
        if (run('P')) {
            std::printf("\n== P: pressure and NPT ==\n");
            testP1();
            testP2(false);
            testP3(false);
            testP4();
        }
        if (run('R'))
            testR();
        if (run('X'))
            testX();
    }
    std::printf("%s: %d failure(s)\n", g_failures ? "FAILED" : "ALL PBC MD TRICLINIC CHECKS PASSED", g_failures);
    return g_failures ? 1 : 0;
}
