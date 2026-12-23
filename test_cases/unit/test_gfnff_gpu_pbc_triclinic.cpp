/*
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 */
/**
 * GFN-FF CUDA periodic hybrid in skewed (non-orthorhombic) cells - Claude Generated (Dec 2026, stage 4 of
 * docs/GFNFF_TRICLINIC_PLAN_2026-12.md).
 *
 * The device runs the local terms in the reduced engine cell (CellGeometry A, Ainv uploaded by the wrapper), the device
 * Ewald (GfnffEwaldGPU, skew kernels: general minimum image, fractional phases) or the device PME (k = 2 pi Ainv^T m)
 * and the full 3 x 3 virial; the CPU path of stages 1-3 is the reference.
 *
 * Checks (limits fixed before the first run; all lengths of the cells in Bohr):
 *  G1 CUDA vs CPU, direct Ewald and PME, on three cells: "mild" triclinic (52, 54, 56; 78, 82, 68 deg), "strong" skew
 *     (a = (48,0,0), b = (76.8,50,0), c = (0,0,48): the reduction subtracts 2a from b), "non-reduced" input
 *     (the mild cell given as (a, b, c + a)), and a charged mild cell (one H3O+ among waters, neutralising background):
 *     charges 1e-9 e, energy 1e-9 Eh, gradient 1e-9 Eh/A, each of the 9 model virial components 1e-7 Eh; the device
 *     Ewald was used and no GPU fallback was counted. The mild cell once more with the matrix-free pcg EEQ
 *     (eeq_ewald_dense_max_atoms 0), whose operator then runs on the device (potentials calls counted).
 *  G2 supercell on the GPU: skewed cell (Lx,0,0), (Lx/2,Ly,0), (0,0,Lz) with N atoms against the box (Lx, 2Ly, Lz) with
 *     both copies (the box takes the orthorhombic device code): energy 2 E_skew 1e-9 Eh, gradient per copy 1e-9 Eh/A,
 *     charges per copy 1e-9 e (dgam_pi_membership true, Known Issue #34). Direct Ewald only: with PME the two cells have
 *     different meshes, so their mesh errors differ (2.5e-6 Eh measured at spacing 1 Bohr, order 6); G1 compares the
 *     GPU PME with the CPU PME on the same mesh instead.
 *  G3 FD gate of the fully assembled GPU gradient on the mild cell: 10 atoms nearest a face, Richardson of h and 2h,
 *     1e-8 Eh/A; h = 1e-4 A (Ewald), 5e-4 A (PME); the CPU instance's FD error is printed as the level of the structure.
 *     PME step: the fixed-point charge spread of the device PME (2^40 / max|q|) gives energy noise of about 2e-12 Eh;
 *     at h = 1e-4 A the GPU FD error was 1.9e-8 (skewed cell) and 2.2e-8 Eh/A on an orthorhombic box through the
 *     unchanged orthorhombic kernels (--pme --g3box), against 5e-10 / 5.9e-10 on the CPU; 3.5e-9 at 5e-4 A, 2.4e-9 at 1e-3 A.
 *  G4 GPU virial against strain derivatives of the GPU energy, xx yy zz and the three symmetric shears (fresh instance
 *     per strained cell, eps 1e-5 / 2e-5, Richardson), relative 1e-6 (Ewald) on the mild cell.
 *  G5 two GPU instances, two steps: energy, gradient, charges, virial bit for bit (Ewald and PME).
 *  G6 D4 pair list on the device against the host generator (gpu_disp_pairs_on_device true / false) and the CPU, three cells (mild,
 *     narrow, strong skew) with dispersion_cutoff_bohr just below w_min/2, so the generation radius (evaluation + skin) exceeds w_min/2:
 *     energy 1e-10 Eh, gradient 1e-10 Eh/A, virial 1e-9 Eh between the lists, 1e-9 against the CPU; the device list must be the active one.
 * Argument --neg runs only G1 on the mild cell (negative controls by hand); --diag prints the strong-cell diagnosis.
 * Exit 77 (ctest SKIP_RETURN_CODE) when built without CUDA or when no device answers.
 */
#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/ff_methods/gfnff.h"
#ifdef GFNFF_PBC_TRICLINIC_ROCM
// Claude Generated (Dec 2026, triclinic stage 4c on ROCm): the same source builds the ROCm variant (target
// test_gfnff_rocm_pbc_triclinic, compiled with GFNFF_PBC_TRICLINIC_ROCM): HIP method class, GfnffEwaldHip, `-gpu rocm`.
#define GFNFF_TRICLINIC_GPU 1
#include "src/core/energy_calculators/ff_methods/rocm/ewald_hip.h"
#include "src/core/energy_calculators/qm_methods/gfnff_hip_method.h"
using GpuGfnffMethod = GFNFFHipComputationalMethod;
using DeviceEwald = GfnffEwaldHip;
static const char* kGpuName = "ROCm";
#elif defined(USE_CUDA)
#define GFNFF_TRICLINIC_GPU 1
#include "src/core/energy_calculators/ff_methods/cuda/ewald_gpu.h"
#include "src/core/energy_calculators/qm_methods/gfnff_gpu_method.h"
using GpuGfnffMethod = GFNFFGPUComputationalMethod;
using DeviceEwald = GfnffEwaldGPU;
static const char* kGpuName = "CUDA";
#endif
#include "src/core/energy_calculators/qm_methods/gfnff_method.h"
#include "src/core/gpu_fallback.h"
#include "src/core/molecule.h"
#include "src/core/units.h"
#include "src/tools/pbc_utils.h"
#include "test_molecule_registry.h"
#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

using json = nlohmann::json;

#include "generated/parameter_registry.h"
static struct RegistryInitializer {
    RegistryInitializer() { initialize_generated_registry(); }
} registry_initializer;

#ifdef GFNFF_TRICLINIC_GPU
static int g_failures = 0;
static void check(bool ok, const std::string& what, double value, double limit)
{
    std::printf("  [%s] %-92s %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", what.c_str(), value, limit);
    if (!ok)
        ++g_failures;
}

static const double A2B = CurcumaUnit::Length::ANGSTROM_TO_BOHR;

static Mol registryMol(const char* name, int charge = 0)
{
    Mol m = TestMolecules::TestMoleculeRegistry::createMolecule(name, false).getMolInfo();
    m.m_charge = charge;
    return m;
}

/// Cell (columns = lattice vectors, Angstrom) from lengths in Bohr and angles in degrees
static Eigen::Matrix3d cellBohr(double a, double b, double c, double al, double be, double ga)
{
    return PBCUtils::buildLatticeVectors(a / A2B, b / A2B, c / A2B, al, be, ga);
}

/// Shortest image of d in the cell A (Angstrom): fractional rounding, then a search over 5^3 images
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

/// Rigid units (random orientation) in the cell A (Angstrom), heavy atoms at least dmin apart at the minimum image;
/// `ncaff` caffeines (atoms displaced by up to 0.05 A), `nh3o` H3O+ (from hydronium_water2), `nwat` waters.
static Mol packCell(const Eigen::Matrix3d& A, int nwat, int ncaff, unsigned seed, int nh3o = 0, double dmin = 2.9)
{
    const Mol d = registryMol("H2O_dimer");
    const Mol caf = registryMol("caffeine");
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_real_distribution<double> du(-0.05, 0.05);
    std::vector<Eigen::Vector3d> pos, heavy;
    std::vector<int> Z;
    auto place = [&](const Geometry& g, const std::vector<int>& at, bool distort) -> bool {
        const int nat = static_cast<int>(at.size());
        const Eigen::RowVector3d c = g.topRows(nat).colwise().mean();
        for (int tries = 0; tries < 20000; ++tries) {
            const Eigen::Vector3d p = A * Eigen::Vector3d(u(rng), u(rng), u(rng));
            Eigen::Quaterniond q(u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5, u(rng) - 0.5);
            q.normalize();
            const Eigen::Matrix3d R = q.toRotationMatrix();
            std::vector<Eigen::Vector3d> x(nat);
            bool ok = true;
            for (int i = 0; i < nat && ok; ++i) {
                x[i] = p + R * (g.row(i) - c).transpose();
                if (distort)
                    for (int k = 0; k < 3; ++k)
                        x[i][k] += du(rng);
                if (at[i] == 1)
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
                Z.push_back(at[i]);
                if (at[i] != 1)
                    heavy.push_back(x[i]);
            }
            return true;
        }
        return false;
    };
    int placed = 0, want = nwat + ncaff + nh3o;
    for (int k = 0; k < ncaff; ++k)
        placed += place(caf.m_geometry, caf.m_atoms, true);
    if (nh3o > 0) {
        // H3O+ of hydronium_water2: the O with three H within 1.2 A
        const Mol hw = registryMol("hydronium_water2", 1);
        int o3 = -1;
        std::vector<int> hs;
        for (int i = 0; i < hw.m_number_atoms && o3 < 0; ++i) {
            if (hw.m_atoms[i] != 8)
                continue;
            std::vector<int> h;
            for (int j = 0; j < hw.m_number_atoms; ++j)
                if (hw.m_atoms[j] == 1 && (hw.m_geometry.row(i) - hw.m_geometry.row(j)).norm() < 1.2)
                    h.push_back(j);
            if (h.size() == 3) {
                o3 = i;
                hs = h;
            }
        }
        if (o3 >= 0) {
            Geometry g(4, 3);
            g.row(0) = hw.m_geometry.row(o3);
            for (int k = 0; k < 3; ++k)
                g.row(k + 1) = hw.m_geometry.row(hs[k]);
            for (int k = 0; k < nh3o; ++k)
                placed += place(g, { 8, 1, 1, 1 }, false);
        }
    }
    for (int k = 0; k < nwat; ++k)
        placed += place(d.m_geometry.topRows(3), { d.m_atoms[0], d.m_atoms[1], d.m_atoms[2] }, false);
    check(placed == want, "packCell placed all molecules", placed, want);
    Mol m = d;
    m.m_number_atoms = static_cast<int>(pos.size());
    m.m_geometry = Geometry(m.m_number_atoms, 3);
    for (int i = 0; i < m.m_number_atoms; ++i)
        m.m_geometry.row(i) = pos[i].transpose();
    m.m_atoms = Z;
    m.m_charge = nh3o;
    m.m_has_pbc = true;
    m.m_unit_cell = A;
    return m;
}

static bool g_pme = false;
static bool g_fd_box = false;   ///< --g3box: G3 on an orthorhombic box (control of the existing GPU PME)
static double g_fd_h = 0.0;    ///< 0: 1e-4 A (Ewald), 5e-4 A (PME), see G3 in the header   ///< G3 step in Angstrom (Richardson of h and 2h); --fdh H for the noise check
static json config(int threads, const json& extra = json::object())
{
    json c = json::object();
    c["verbosity"] = 0;
    c["threads"] = threads;
    c["cache_topology"] = false;
    c["gpu_periodic"] = true;
    c["gpu_ewald_device"] = true;
    c["coulomb_ewald"] = true;
    c["frag_charge_model"] = "reference";
    c["hb_update_force_every"] = 1;
    c["hb_min_pair_energy_eh"] = 0.0;
    c["eeq_ewald_tol"] = 1e-14;
    c["ewald_tolerance"] = 1e-14;
    c["ewald_alpha"] = 0.32;
    c["ewald_r_cut"] = 19.0;
    c["dispersion_cutoff_bohr"] = 20.0;
    if (g_pme) {
        c["pme"] = true;
        c["pme_spacing"] = 1.0;
        c["pme_order"] = 6;
    }
    for (auto it = extra.begin(); it != extra.end(); ++it)
        c[it.key()] = it.value();
    return c;
}

struct Result {
    bool ok = false;
    double e = 0.0;
    Matrix grad;
    Vector q;
    Eigen::Matrix3d vir = Eigen::Matrix3d::Zero();
};

struct Instance {
    std::unique_ptr<ComputationalMethod> meth;
    GpuGfnffMethod* gpu = nullptr;
    bool ok = false;
    Instance(bool on_gpu, const Mol& m, const json& cfg)
    {
        try {
            if (!on_gpu) {
                auto c = std::make_unique<GFNFFComputationalMethod>("gfnff", cfg);
                ok = c->setMolecule(m) && !c->hasError();
                meth = std::move(c);
            } else {
                auto g = std::make_unique<GpuGfnffMethod>("gfnff", cfg);
                ok = g->setMolecule(m) && !g->hasError() && g->periodicHybridActive() && g->deviceEwaldActive();
                gpu = g.get();
                meth = std::move(g);
            }
        } catch (const std::exception& e) {
            std::printf("  set-up threw: %s\n", e.what());
            ok = false;
        }
    }
    Result evaluate(const Geometry& g_ang, bool virial)
    {
        Result r;
        if (!ok)
            return r;
        try {
            GFNFF* ff = meth->gfnffInstance();
            meth->updateGeometry(g_ang);
            ff->setWantVirial(virial);
            r.e = meth->calculateEnergy(true);
            r.grad = meth->getGradient();
            r.q = meth->getCharges();
            if (virial) {
                if (!ff->virialValid() || !ff->virialComponents())
                    return r;
                r.vir = ff->virialComponents()->total();
            }
            r.ok = std::isfinite(r.e);
        } catch (const std::exception& e) {
            std::printf("  evaluate threw: %s\n", e.what());
        }
        return r;
    }
};

static double maxAbs(const Matrix& a, const Matrix& b)
{
    if (a.rows() != b.rows() || a.cols() != b.cols())
        return 1e300;
    return a.rows() ? (a - b).cwiseAbs().maxCoeff() : 0.0;
}
static double maxAbsV(const Vector& a, const Vector& b)
{
    if (a.size() != b.size())
        return 1e300;
    return a.size() ? (a - b).cwiseAbs().maxCoeff() : 0.0;
}
static int fallbackCount()
{
    int n = 0;
    for (const auto& c : curcuma::gpuFallbackCounts())
        n += c.second;
    return n;
}
static std::string tag(const std::string& s) { return std::string(g_pme ? "[PME] " : "[Ewald] ") + s; }

static Eigen::Matrix3d mildCell() { return cellBohr(52, 54, 56, 78, 82, 68); }
static Eigen::Matrix3d strongCell()
{
    Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
    S.col(0) = Eigen::Vector3d(48, 0, 0) / A2B;
    S.col(1) = Eigen::Vector3d(76.8, 50, 0) / A2B;
    S.col(2) = Eigen::Vector3d(0, 0, 48) / A2B;
    return S;
}

// G1 CUDA vs CPU
static void testParity(const std::string& label, const Mol& m, bool force_pcg = false)
{
    std::printf("G1 %s (%d atoms, charge %d)\n", tag(label).c_str(), m.m_number_atoms, m.m_charge);
    const int fb0 = fallbackCount();
    json x = json::object();
    if (force_pcg)
        x["eeq_ewald_dense_max_atoms"] = 0;   // matrix-free pcg EEQ with the device operator (potentials) below 1000 atoms
    Instance gpu(true, m, config(4, x)), cpu(false, m, config(4, x));
    check(gpu.ok && cpu.ok, tag(label) + ": instances (GPU hybrid with device Ewald, CPU)", gpu.ok && cpu.ok, 1);
    if (!gpu.ok || !cpu.ok)
        return;
    const Result g = gpu.evaluate(m.m_geometry, true), c = cpu.evaluate(m.m_geometry, true);
    check(g.ok && c.ok, tag(label) + ": evaluated with virial", g.ok && c.ok, 1);
    if (!g.ok || !c.ok)
        return;
    std::printf("    E GPU %.12f CPU %.12f\n", g.e, c.e);
    check(maxAbsV(g.q, c.q) <= 1e-9, tag(label) + ": charges (e)", maxAbsV(g.q, c.q), 1e-9);
    check(std::abs(g.e - c.e) <= 1e-9, tag(label) + ": energy (Eh)", std::abs(g.e - c.e), 1e-9);
    check(maxAbs(g.grad, c.grad) <= 1e-9, tag(label) + ": gradient (Eh/A)", maxAbs(g.grad, c.grad), 1e-9);
    const char* ax = "xyz";
    for (int a = 0; a < 3; ++a)
        for (int b = a; b < 3; ++b) {
            const double dv = std::max(std::abs(g.vir(a, b) - c.vir(a, b)), std::abs(g.vir(b, a) - c.vir(b, a)));
            check(dv <= 1e-7, tag(label) + ": virial Xi_" + ax[a] + ax[b] + " (and transposed) (Eh), value " + std::to_string(c.vir(a, b)), dv, 1e-7);
        }
    const auto* ew = dynamic_cast<const DeviceEwald*>(gpu.gpu->deviceEwald());
    const long calls = ew ? ew->stats().evaluate_calls : 0;
    check(calls >= 1, tag(label) + ": Ewald/PME evaluated on the device (calls)", static_cast<double>(calls), 1);
    if (force_pcg) {
        const long pc = ew ? ew->stats().potentials_calls : 0;
        check(pc > 0, tag(label) + ": pcg operator ran on the device (calls)", static_cast<double>(pc), 1);
    }
    check(fallbackCount() == fb0, tag(label) + ": no GPU fallback counted", fallbackCount() - fb0, 0);
}

// G6 D4 pair list: device builder against the host generator, in cells whose D4 generation radius exceeds w_min/2
// Claude Generated (Dec 2026). Three cells (mild, narrow, strong skew), `dispersion_cutoff_bohr` set 0.5 to 0.9 Bohr below w_min/2
// (the evaluation radius must stay below it): the generation radius (evaluation + skin) is then above w_min/2 and the list
// contains pairs there, where the device rounds fractional coordinates and the host uses the exact minimum image.
static void testD4Lists(const std::string& label, const Mol& m, double cutoff_bohr)
{
    std::printf("G6 %s (%d atoms)\n", tag(label).c_str(), m.m_number_atoms);
    const int fb0 = fallbackCount();
    const json x = json{ { "dispersion_cutoff_bohr", cutoff_bohr } };
    json xh = x, xd = x;
    xh["gpu_disp_pairs_on_device"] = false;
    xd["gpu_disp_pairs_on_device"] = true;
    Instance host(true, m, config(4, xh)), dev(true, m, config(4, xd)), cpu(false, m, config(4, x));
    check(host.ok && dev.ok && cpu.ok, tag(label) + ": instances (GPU host list, GPU device list, CPU)", host.ok && dev.ok && cpu.ok, 1);
    if (!host.ok || !dev.ok || !cpu.ok)
        return;
    check(dev.gpu->dispPairsOnDevice() && !host.gpu->dispPairsOnDevice(), tag(label) + ": D4 list on the device / on the host as requested", 1, 1);
    const Result h = host.evaluate(m.m_geometry, true), d = dev.evaluate(m.m_geometry, true), c = cpu.evaluate(m.m_geometry, true);
    check(h.ok && d.ok && c.ok, tag(label) + ": evaluated with virial", h.ok && d.ok && c.ok, 1);
    if (!h.ok || !d.ok || !c.ok)
        return;
    std::printf("    E device list %.12f host list %.12f CPU %.12f\n", d.e, h.e, c.e);
    check(std::abs(d.e - h.e) <= 1e-10, tag(label) + ": device list vs host list, energy (Eh)", std::abs(d.e - h.e), 1e-10);
    check(maxAbs(d.grad, h.grad) <= 1e-10, tag(label) + ": device list vs host list, gradient (Eh/A)", maxAbs(d.grad, h.grad), 1e-10);
    check(maxAbs(d.vir, h.vir) <= 1e-9, tag(label) + ": device list vs host list, virial (Eh)", maxAbs(d.vir, h.vir), 1e-9);
    check(std::abs(d.e - c.e) <= 1e-9 && maxAbs(d.grad, c.grad) <= 1e-9, tag(label) + ": device list vs CPU, energy (Eh)", std::abs(d.e - c.e), 1e-9);
    check(fallbackCount() == fb0, tag(label) + ": no GPU fallback counted", fallbackCount() - fb0, 0);
}

// G2 supercell on the GPU
static void testSupercell()
{
    std::printf("G2 %s supercell equivalence on the GPU\n", tag("").c_str());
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
    json x = json::object();
    x["dgam_pi_membership"] = true;
    Instance is(true, cell, config(4, x)), ib(true, sup, config(4, x));
    check(is.ok && ib.ok, tag("G2 instances"), is.ok && ib.ok, 1);
    if (!is.ok || !ib.ok)
        return;
    const Result rs = is.evaluate(cell.m_geometry, false), rb = ib.evaluate(sup.m_geometry, false);
    const double de = std::abs(rb.e - 2.0 * rs.e);
    const double dg = std::max(maxAbs(rs.grad, rb.grad.topRows(N)), maxAbs(rs.grad, rb.grad.bottomRows(N)));
    const double dq = std::max((rb.q.head(N) - rs.q).cwiseAbs().maxCoeff(), (rb.q.tail(N) - rs.q).cwiseAbs().maxCoeff());
    check(de <= 1e-9, tag("G2 |E_box - 2 E_skew| (Eh)"), de, 1e-9);
    check(dg <= 1e-9, tag("G2 gradient per copy (Eh/A)"), dg, 1e-9);
    check(dq <= 1e-9, tag("G2 charges per copy (e)"), dq, 1e-9);
}

// G3 FD gate
static void testFD()
{
    std::printf("G3 %s FD of the assembled GPU gradient%s\n", tag("").c_str(), g_fd_box ? " (control: orthorhombic box)" : "");
    const Eigen::Matrix3d G = g_fd_box ? Eigen::Matrix3d((Eigen::Vector3d(52.0, 54.0, 56.0) / A2B).asDiagonal()) : mildCell();
    Mol m = packCell(G, 100, 0, 41);
    const Eigen::Matrix3d Gi = G.inverse();
    std::vector<std::pair<double, int>> dist;
    for (int i = 0; i < m.m_number_atoms; ++i) {
        Eigen::Vector3d s = Gi * m.m_geometry.row(i).transpose();
        for (int k = 0; k < 3; ++k)
            s[k] -= std::floor(s[k]);
        m.m_geometry.row(i) = (G * s).transpose();
        double dmin = 1e300;
        for (int k = 0; k < 3; ++k) {
            const double wk = 1.0 / Gi.row(k).norm();
            dmin = std::min({ dmin, s[k] * wk, (1.0 - s[k]) * wk });
        }
        dist.push_back({ dmin, i });
    }
    std::sort(dist.begin(), dist.end());
    json x = json::object();
    x["hb_update_force_every"] = 0;
    if (g_fd_h <= 0.0)
        g_fd_h = g_pme ? 5e-4 : 1e-4;
    std::printf("    h = %.1e A\n", g_fd_h);
    // the same FD on the CPU instance, printed as the reference level of this structure
    double worst_side[2] = { 0.0, 0.0 }, gmax = 0.0;
    for (int side = 0; side < 2; ++side) {
        Instance inst(side == 0, m, config(1, x));
        check(inst.ok, tag(side == 0 ? "G3 GPU instance" : "G3 CPU instance"), inst.ok, 1);
        if (!inst.ok)
            return;
        const Result r = inst.evaluate(m.m_geometry, false);
        for (int n = 0; n < 10; ++n) {
            const int a = dist[n].second;
            for (int k = 0; k < 3; ++k) {
                const double hs[4] = { -2.0 * g_fd_h, -g_fd_h, g_fd_h, 2.0 * g_fd_h };
                double e[4];
                for (int s = 0; s < 4; ++s) {
                    Geometry g = m.m_geometry;
                    g(a, k) += hs[s];
                    e[s] = inst.evaluate(g, false).e;
                }
                const double fd1 = (e[2] - e[1]) / (2.0 * g_fd_h), fd2 = (e[3] - e[0]) / (4.0 * g_fd_h);
                worst_side[side] = std::max(worst_side[side], std::abs((4.0 * fd1 - fd2) / 3.0 - r.grad(a, k)));
                gmax = std::max(gmax, std::abs(r.grad(a, k)));
            }
        }
    }
    std::printf("    %d atoms, max |g| %.3e Eh/A; CPU instance: Richardson FD error %.3e Eh/A\n", m.m_number_atoms, gmax, worst_side[1]);
    const double worst = worst_side[0];
    check(worst <= 1e-8, tag("G3 Richardson FD vs GPU gradient, 10 atoms nearest a face (Eh/A)"), worst, 1e-8);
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

// G4 virial vs strain FD on the GPU
static void testVirialStrain()
{
    std::printf("G4 %s GPU virial against strain derivatives\n", tag("").c_str());
    const Mol m = packCell(mildCell(), 30, 0, 71);
    const json cfg = config(1);
    Instance an(true, m, cfg);
    const Result ra = an.evaluate(m.m_geometry, true);
    check(an.ok && ra.ok, tag("G4 analytic virial"), an.ok && ra.ok, 1);
    if (!ra.ok)
        return;
    const char* ax = "xyz";
    const std::vector<std::pair<int, int>> comps = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
    for (const auto& ab : comps) {
        const int a = ab.first, b = ab.second;
        Eigen::Matrix3d U = Eigen::Matrix3d::Zero();
        if (a == b)
            U(a, a) = 1.0;
        else
            U(a, b) = U(b, a) = 0.5;
        double fd[2];
        bool ok = true;
        const double hs[2] = { 1e-5, 2e-5 };
        for (int hi = 0; hi < 2; ++hi) {
            const Mol mp = strainedMol(m, hs[hi] * U), mm = strainedMol(m, -hs[hi] * U);
            Instance ip(true, mp, cfg), im(true, mm, cfg);
            const Result p = ip.evaluate(mp.m_geometry, false), q = im.evaluate(mm.m_geometry, false);
            ok = ok && p.ok && q.ok;
            fd[hi] = -(p.e - q.e) / (2.0 * hs[hi]);
        }
        const double rich = (4.0 * fd[0] - fd[1]) / 3.0;
        const double xab = 0.5 * (ra.vir(a, b) + ra.vir(b, a));
        const double rel = std::abs(xab - rich) / std::max(std::abs(rich), 1e-6);
        check(ok && rel <= 1e-6, tag(std::string("G4 Xi_") + ax[a] + ax[b] + " relative to Richardson FD, analytic " + std::to_string(xab)), rel, 1e-6);
    }
}

// G5 bitwise repeat
static void testBitwise()
{
    std::printf("G5 %s two GPU instances bit for bit\n", tag("").c_str());
    const Mol m = packCell(strongCell(), 80, 1, 55);
    Instance a(true, m, config(4)), b(true, m, config(4));
    if (!a.ok || !b.ok) {
        check(false, tag("G5 instances"), 0, 1);
        return;
    }
    bool same = true;
    std::mt19937 rng(901);
    std::uniform_real_distribution<double> u(-0.003, 0.003);
    for (int s = 0; s < 2; ++s) {
        Geometry x = m.m_geometry;
        for (int i = 0; i < x.rows(); ++i)
            for (int k = 0; k < 3; ++k)
                x(i, k) += u(rng);
        const Result ra = a.evaluate(x, true), rb = b.evaluate(x, true);
        same = same && ra.ok && rb.ok && ra.e == rb.e && ra.grad.size() == rb.grad.size()
            && std::memcmp(ra.grad.data(), rb.grad.data(), ra.grad.size() * sizeof(double)) == 0 && ra.q.size() == rb.q.size()
            && std::memcmp(ra.q.data(), rb.q.data(), ra.q.size() * sizeof(double)) == 0
            && std::memcmp(ra.vir.data(), rb.vir.data(), 9 * sizeof(double)) == 0;
    }
    check(same, tag("G5 energy, gradient, charges, virial bit for bit over two steps"), same ? 0 : 1, 0);
}

/// --diag: strong cell, CPU vs GPU gradient with the device and with the host Ewald (gpu_ewald_device false); worst atom,
/// its fractional position, and at the worst atom central FD of both energies (found the shared-k_x/k_y defect of the
/// per-atom reciprocal pass, Dec 2026)
static void diag()
{
    Mol m = packCell(strongCell(), 100, 1, 13);
    const Eigen::Matrix3d Ai = m.m_unit_cell.inverse();
    for (const char* off : { "", "hostewald" }) {
        json x = json::object();
        if (off[0]) x["gpu_ewald_device"] = false;
        Instance gpu(true, m, config(4, x)), cpu(false, m, config(4, x));
        if (off[0]) { gpu.ok = gpu.meth && !gpu.meth->hasError(); }
        const Result g = gpu.evaluate(m.m_geometry, false), c = cpu.evaluate(m.m_geometry, false);
        if (!g.ok || !c.ok) { std::printf("diag %s: failed\n", off); continue; }
        Eigen::Index r = 0, k = 0;
        const double d = (g.grad - c.grad).cwiseAbs().maxCoeff(&r, &k);
        const Eigen::Vector3d s = Ai * m.m_geometry.row(r).transpose();
        int nbad = 0;
        for (int i = 0; i < g.grad.rows(); ++i) nbad += (g.grad.row(i) - c.grad.row(i)).cwiseAbs().maxCoeff() > 1e-8;
        std::printf("diag off=%-10s dE %.3e  max dG %.3e at atom %ld (Z %d, s %.3f %.3f %.3f), %d atoms > 1e-8\n", off, g.e - c.e, d, (long)r,
            m.m_atoms[r], s[0], s[1], s[2], nbad);
        if (off[0] == 0) {
            const Eigen::RowVector3d sum = (g.grad - c.grad).colwise().sum();
            std::printf("   sum of dG rows %.3e %.3e %.3e\n", sum[0], sum[1], sum[2]);
            for (int i = 0; i < 4; ++i)
                std::printf("   atom %d dG %.3e %.3e %.3e   g_cpu %.3e %.3e %.3e\n", i, g.grad(i, 0) - c.grad(i, 0), g.grad(i, 1) - c.grad(i, 1),
                    g.grad(i, 2) - c.grad(i, 2), c.grad(i, 0), c.grad(i, 1), c.grad(i, 2));
            for (int kk = 0; kk < 3; ++kk) {
                Geometry gp = m.m_geometry, gm = m.m_geometry;
                gp(r, kk) += 1e-4;
                gm(r, kk) -= 1e-4;
                const double fdg = (gpu.evaluate(gp, false).e - gpu.evaluate(gm, false).e) / 2e-4;
                const double fdc = (cpu.evaluate(gp, false).e - cpu.evaluate(gm, false).e) / 2e-4;
                std::printf("   atom %ld k %d: FD gpu %.6e an gpu %.6e | FD cpu %.6e an cpu %.6e\n", (long)r, kk, fdg, g.grad(r, kk), fdc, c.grad(r, kk));
            }
        }
    }
}

static void runAll(bool neg_only)
{
    const Mol mild = packCell(mildCell(), 120, 1, 12);
    testParity("mild skew 52/54/56 Bohr, 78/82/68 deg", mild);
    if (neg_only)
        return;
    testParity("strong skew, reduction b - 2a", packCell(strongCell(), 100, 1, 13));
    testParity("mild skew, matrix-free pcg EEQ", mild, true);
    testD4Lists("mild skew 52/54/56 Bohr (w_min/2 24.05 Bohr, cutoff 23.5)", mild, 23.5);
    testD4Lists("narrow skew 52/54/56 Bohr, 70/74/64 deg (w_min/2 23.1 Bohr, cutoff 22.5)", packCell(cellBohr(52, 54, 56, 70, 74, 64), 100, 0, 15), 22.5);
    testD4Lists("strong skew, reduction b - 2a (w_min/2 22.4 Bohr, cutoff 21.5)", packCell(strongCell(), 100, 1, 13), 21.5);
    Mol nonred = mild;
    nonred.m_unit_cell.col(2) = mild.m_unit_cell.col(2) + mild.m_unit_cell.col(0);
    testParity("mild cell given as (a, b, c + a)", nonred);
    {   // the non-reduced input and the reduced one give the same energy on the GPU
        Instance a(true, mild, config(4)), b(true, nonred, config(4));
        const Result ra = a.evaluate(mild.m_geometry, false), rb = b.evaluate(nonred.m_geometry, false);
        const double de = ra.ok && rb.ok ? std::abs(ra.e - rb.e) : 1e300;
        const double dg = ra.ok && rb.ok ? maxAbs(ra.grad, rb.grad) : 1e300;
        // PME: the mesh follows the reduced basis, which is the same for both inputs
        check(de <= 1e-9 && dg <= 1e-9, tag("GPU (a, b, c + a) vs (a, b, c): energy (Eh), gradient within 1e-9 Eh/A ") + std::to_string(dg), de, 1e-9);
    }
    testParity("charged mild cell, one H3O+ (background)", packCell(mildCell(), 110, 0, 14, 1));
    if (!g_pme)
        testSupercell();
    testFD();
    if (!g_pme)
        testVirialStrain();
    testBitwise();
}
#endif

int main(int argc, char** argv)
{
#ifndef GFNFF_TRICLINIC_GPU
    (void)argc;
    (void)argv;
    std::printf("built without a GPU backend: skipped\n");
    return 77;
#else
    CurcumaLogger::set_verbosity(0);
    {   // a device must answer
        Mol w = registryMol("H2O_dimer");
        w.m_has_pbc = false;
        GpuGfnffMethod probe("gfnff", json{ { "verbosity", 0 } });
        if (!probe.setMolecule(w) || probe.hasError()) {
            std::printf("no %s device: skipped\n", kGpuName);
            return 77;
        }
    }
    bool neg = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--pme") == 0)
            g_pme = true;
        if (std::strcmp(argv[i], "--neg") == 0)
            neg = true;
        if (std::strcmp(argv[i], "--fdh") == 0 && i + 1 < argc)
            g_fd_h = std::atof(argv[++i]);
        if (std::strcmp(argv[i], "--g3box") == 0) {
            g_fd_box = true;
            testFD();
            return g_failures ? 1 : 0;
        }
        if (std::strcmp(argv[i], "--g3") == 0) {   // the FD gate alone
            testFD();
            return g_failures ? 1 : 0;
        }
        if (std::strcmp(argv[i], "--diag") == 0) {
            diag();
            return 0;
        }
    }
    std::printf("GFN-FF %s hybrid in skewed cells, %s\n", kGpuName, g_pme ? "PME" : "direct Ewald");
    runAll(neg);
    std::printf("%s: %d failure(s)\n", g_failures ? "FAILED" : "PASSED", g_failures);
    return g_failures ? 1 : 0;
#endif
}
