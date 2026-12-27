/*
 * <Periodic (orthorhombic cell, Gamma point) kernels of the native xTB>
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
 *
 * Claude Generated (Nov 2026, WP-PERIODIC-XTB). Status: AI-generated, machine-tested, no human
 * production testing. Plan, decisions and tests: docs/WP-PERIODIC-XTB.md.
 *
 * Every function here is the periodic twin of a cell-free kernel in xtb_h0.cpp / xtb_native.cpp
 * and is reached only through `if (m_pbc)` at that kernel's entry, so the cell-free statements
 * stay verbatim (bitwise gate). Image sums use PBCUtils::forEachImage: lattice translations T
 * with |x_i - x_j - T| < cutoff, self images (i, i, T != 0) included, no L/2 restriction. The
 * cutoffs are those of tblite 0.4.0 (kPbc* in xtb_native.h), the reference of this work.
 *
 * P1 (this file): coordination number of the self-energies, repulsion, GFN1 halogen bond, GFN1 D3,
 * GFN2 D4 (CN, pairs, ATM, CN chain rule, dE/dq). The electronic part (S, H0, Coulomb, multipoles)
 * follows in P2.
 */

#include "src/core/energy_calculators/cell_sums.h"
#include "xtb_native.h"

#include "parameters/gfn1_params.hpp"
#include "parameters/gfn2_params.hpp"
#include "parameters/xtb_params_extra.hpp"

#include "STO_CGTO.hpp"
#include "xtb_ao_utils.hpp"
#include "xtb_coulomb.hpp"
#include "xtb_multipole_ints.hpp"

#include "src/core/curcuma_logger.h"
#include "src/core/gpu_fallback.h"
#include "src/core/energy_calculators/ff_methods/ewald.h"
#include "src/core/energy_calculators/dispersion/d4_evaluator.h"
#include "src/core/energy_calculators/dispersion/d4_ncoord.h"
#include "src/core/energy_calculators/dispersion/d4param_generator.h"
#include "src/core/energy_calculators/ff_methods/cn_calculator.h"
#include "src/core/energy_calculators/ff_methods/d3param_generator.h"
#include "src/tools/pbc_gather.h"

#include <stdexcept>
#include <chrono>
#include <cstdlib>
#include <string>
#include <cmath>
#include <limits>

namespace MI = curcuma::xtb::multipole_ints;

namespace curcuma::xtb {

namespace {

/// Geometry (Angstrom rows) to a flat Bohr array, as the cell-free kernels do.
std::vector<double> geometryBohr(const Matrix& geometry, int nat)
{
    std::vector<double> xyz(3 * nat);
    for (int i = 0; i < nat; ++i) {
        xyz[3 * i + 0] = geometry(i, 0) * AA_TO_AU;
        xyz[3 * i + 1] = geometry(i, 1) * AA_TO_AU;
        xyz[3 * i + 2] = geometry(i, 2) * AA_TO_AU;
    }
    return xyz;
}

inline bool xb_is_halogen(int z) { return z == 17 || z == 35 || z == 53 || z == 85; }
inline bool xb_is_acceptor(int z) { return z == 7 || z == 8 || z == 15 || z == 16; }

} // namespace

namespace {
/// G5d (Nov 2026): per-atom repulsion inputs and the image list as flat arrays for GpuScfBackend::repulsionPeriodic.
struct PbcRepulsionArrays {
    std::vector<double> alpha, zeff, trans;
    std::vector<int> light;
};
PbcRepulsionArrays pbcRepulsionArrays(const std::vector<int>& atoms, bool g1, const PBCUtils::LatticeImageList& images)
{
    PbcRepulsionArrays a;
    const int nat = static_cast<int>(atoms.size());
    a.alpha.resize(nat); a.zeff.resize(nat); a.light.resize(nat);
    for (int i = 0; i < nat; ++i) {
        const int z = atoms[i];
        a.alpha[i] = g1 ? gfn1_params::rep_alpha[z - 1] : gfn2_params::rep_alpha[z - 1];
        a.zeff[i] = g1 ? gfn1_params::rep_zeff[z - 1] : gfn2_params::rep_zeff[z - 1];
        a.light[i] = (!g1 && z <= 2) ? 1 : 0;
    }
    a.trans.resize(3 * images.trans.size());
    for (size_t t = 0; t < images.trans.size(); ++t)
        for (int k = 0; k < 3; ++k) a.trans[3 * t + k] = images.trans[t][k];
    return a;
}
} // namespace

namespace {
/// Claude Generated (Nov 23, 2026): exact token match in a list separated by comma, space, colon or semicolon;
/// "all" matches every token.
bool envTokenListHas(const char* env_name, const char* token)
{
    const char* e = std::getenv(env_name);
    if (!e || !*e) return false;
    const std::string v(e), t(token);
    size_t pos = 0;
    while (pos <= v.size()) {
        const size_t end = v.find_first_of(", :;", pos);
        const std::string item = v.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
        if (item == "all" || item == t) return true;
        if (end == std::string::npos) break;
        pos = end + 1;
    }
    return false;
}
} // namespace

/// G2-G6 (Nov 2026): CURCUMA_PBC_GPU_HOST=<list> keeps the named periodic device stages on the host (comparison and
/// timing in one binary). Diagnostic only; default empty = every ported stage on the device. Exact tokens since
/// Nov 23, 2026 (before, a substring match let d4cn/cnchain/cnfold also switch cn): list in docs/WP-PERIODIC-XTB.md
/// "Stage tokens"; host side: ints mpdl devpot resloop eigref dcompl pseudo potdl d4dedq cn rep d3 d4cn d4pair atm
/// cnfold gamma mpmat mpgrad h0grad wmat ewgrad kograd cnchain; inside the CUDA plugin: triview mppair dedq1; all.
bool pbcGpuStageOnHost(const char* token)   // declared in xtb_native.h
{
    return envTokenListHas("CURCUMA_PBC_GPU_HOST", token);
}

bool pbcGpuStageInjectFail(const char* token)   // declared in xtb_native.h
{
    return envTokenListHas("CURCUMA_PBC_GPU_FAIL", token);
}

void pbcGpuStageFallback(const char* token, const std::string& reason)   // declared in xtb_native.h
{
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::warn_fmt("periodic device stage '{}' failed ({}); host loop", token, reason.empty() ? "no reason given" : reason);
    curcuma::reportGpuFallback(std::string("xTB periodic device stage ") + token + ": host loop", reason);
}


/* ------------------------------------------------------------------ *
 *  Cell                                                               *
 * ------------------------------------------------------------------ */
bool XTB::setPeriodicCell(const Eigen::Matrix3d& cell_angstrom, std::string& error)
{
    error.clear();
    Eigen::Matrix3d cell_bohr = cell_angstrom * AA_TO_AU;
    PBCUtils::OrthoCell c = PBCUtils::makeOrthoCell(cell_bohr, error);
    if (!c.active) {
        if (error.empty()) error = "cell is not orthorhombic";
        error = "native " + methodName() + " with a unit cell: " + error
              + " (only orthorhombic cells are supported, docs/WP-PERIODIC-XTB.md)";
        return false;
    }
    if (m_has_dshell) {
        error = "native " + methodName() + " with a unit cell: d-shell elements are not implemented with periodic "
                "boundary conditions (the periodic gradient of the d multipole integrals, P3)";
        return false;
    }
    if (m_method == MethodType::GFN2 && m_d4_charge_source != "mulliken") {
        error = "native gfn2 with a unit cell: d4_charge_source '" + m_d4_charge_source
              + "' is not implemented with periodic boundary conditions (the EEQ/CPSCF q-response "
                "is not periodic); use the default 'mulliken'";
        return false;
    }
    m_cell_bohr = c;
    m_pbc = true;
    m_cn_cache_valid = false;
    m_d4_prepared = false;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Coordination number of the self-energies (tblite ncoord with trans) *
 *  GFN1: exp counting (kcn 16), GFN2: double exp (ka 10, kb 20, +2 Bohr) *
 * ------------------------------------------------------------------ */
namespace {
/// Results of a loop over the rows of cell_sums.h, one row per atom or shell; the sums run in the order of the rows, whatever thread made
/// them. Claude Generated (Dec 2026).
struct RowResults {
    int n;
    std::vector<double> e, g, w;
    explicit RowResults(int rows) : n(rows), e(rows, 0.0), g(3 * static_cast<std::size_t>(rows), 0.0), w(9 * static_cast<std::size_t>(rows), 0.0) {}
    double energy() const { double s = 0.0; for (const double v : e) s += v; return s; }
    void addGradient(Matrix& to, const std::vector<int>* atom = nullptr) const
    {
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k) to(atom ? (*atom)[i] : i, k) += g[3 * i + k];
    }
    void addVirial(Eigen::Matrix3d& to) const
    {
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) to(a, b) += w[9 * i + 3 * a + b];
    }
};
/// f(i, g, w) -> energy for every row, on the stripes of run(threads, worker)
template <class Run, class F>
void forRows(const Run& run, RowResults& r, F&& f)
{
    run([&](int tid, int nth) {
        for (int i = tid; i < r.n; i += nth) {
            double g[3] = {}, w[9] = {};
            r.e[i] = f(i, g, w);
            std::copy(g, g + 3, &r.g[3 * i]);
            std::copy(w, w + 9, &r.w[9 * i]);
        }
    });
}
cellsum::Rows cellRows(const PBCUtils::OrthoCell& cell, int n, const std::vector<double>& xyz, double cutoff, const int* atom = nullptr)
{
    cellsum::Rows R;
    R.setCell(cell);
    R.setAtoms(n, xyz.data(), atom);
    R.setCutoff(cutoff);
    return R;
}
/// Values per atom, padded with zeros for the kernels of cell_sums.h
template <class F>
std::vector<double> paddedValues(int n, F&& f)
{
    std::vector<double> v((n + 7) / 8 * 8, 0.0);
    for (int i = 0; i < n; ++i) v[i] = f(i);
    return v;
}
/// Ewald split of the CPU: real space up to the shortest edge of the box with images, not only to half of it with the nearest one. That
/// leaves an eighth of the k vectors at the same tolerance. An explicit r_cut (-xtb.pbc_ewald_r_cut_bohr) wins.
curcuma::ewald::EwaldParameters hostEwaldParameters(const PBCUtils::OrthoCell& cell, double tolerance, double r_cut)
{
    curcuma::ewald::EwaldParameters p = curcuma::ewald::chooseEwaldParameters(cell, tolerance, r_cut > 0.0 ? r_cut : cell.minLength());
    return p;
}
/// The k vectors of that split; EwaldSum itself knows the nearest image only, so its real-space part is not used
curcuma::ewald::EwaldSum reciprocalEwald(const PBCUtils::OrthoCell& cell, const curcuma::ewald::EwaldParameters& p)
{
    return curcuma::ewald::EwaldSum(cell, p.alpha, std::min(p.r_cut, 0.5 * cell.minLength()), p.k_max);
}
} // namespace

Vector XTB::computeCoordinationNumbersPeriodic() const
{
    const int nat = m_atomcount;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcCnCutoffBohr);
    std::vector<double> rcov(nat);
    for (int i = 0; i < nat; ++i) rcov[i] = covalent_rad_d3_au(m_atoms[i]);

    Vector cn = Vector::Zero(nat);
    const bool gfn1 = (m_method == MethodType::GFN1);
    // H3 (Nov 2026): on the CUDA device (host loop on failure or CURCUMA_PBC_GPU_HOST=cn)
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("cn")) {
        std::vector<double> tr(3 * images.trans.size()), c(nat, 0.0);
        for (size_t t = 0; t < images.trans.size(); ++t)
            for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
        const bool cn_dev = !pbcGpuStageInjectFail("cn") && m_gpu_scf->cnPeriodic(nat, xyz.data(), rcov.data(), m_cell_bohr.L,
            static_cast<int>(images.trans.size()), tr.data(), images.cutoff2, gfn1 ? 1 : 0, c.data());
        if (!cn_dev) pbcGpuStageFallback("cn", m_gpu_scf->lastError());
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info_fmt("  periodic CN on the {}", cn_dev ? "device" : "host (device call failed)");
        if (cn_dev) {
            for (int i = 0; i < nat; ++i) cn(i) = c[i];
            return cn;
        }
    }
    const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, kPbcCnCutoffBohr);
    const std::vector<double> rc = paddedValues(nat, [&](int i) { return rcov[i]; }), on = paddedValues(nat, [](int) { return 1.0; });
    parallelStripes(effectiveIntraThreads(nat), [&](int tid, int nth) {
        for (int i = tid; i < nat; i += nth) cn(i) = cellsum::coordination(!gfn1, R, &xyz[3 * i], rcov[i], rc.data(), on.data());
    });
    return cn;
}

/* ------------------------------------------------------------------ *
 *  Repulsion with images (tblite repulsion/effective.f90 with trans)  *
 * ------------------------------------------------------------------ */
double XTB::calcRepulsionEnergyPeriodic() const
{
    const int nat = m_atomcount;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcRepulsionCutoffBohr);
    const bool g1 = (m_method == MethodType::GFN1);
    const double kexp = g1 ? gfn1_params::rep_kexp : gfn2_params::rep_kexp;
    const double rexp = g1 ? gfn1_params::rep_rexp : gfn2_params::rep_rexp;

    // G5d (Nov 2026): the pair loop on the CUDA device when the periodic device SCF is on; the host loop below runs on
    // any failure or with CURCUMA_PBC_GPU_HOST=rep.
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("rep")) {
        const PbcRepulsionArrays ra = pbcRepulsionArrays(m_atoms, g1, images);
        double e_dev = 0.0;
        const bool ok_dev = !pbcGpuStageInjectFail("rep") && m_gpu_scf->repulsionPeriodic(nat, xyz.data(), ra.alpha.data(), ra.zeff.data(),
            ra.light.data(), kexp, g1 ? kexp : gfn2_params::rep_kexp_light, rexp, m_cell_bohr.L,
            static_cast<int>(images.trans.size()), ra.trans.data(), images.cutoff2, false, false, &e_dev, nullptr, nullptr);
        if (!ok_dev) pbcGpuStageFallback("rep", m_gpu_scf->lastError());
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info_fmt("  periodic repulsion energy on the {}", ok_dev ? "device" : "host (device call failed)");
        if (ok_dev) return e_dev;
    }

    const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, kPbcRepulsionCutoffBohr);
    static_assert(gfn1_params::rep_rexp == 1.0 && gfn2_params::rep_rexp == 1.0 && gfn1_params::rep_kexp == 1.5 && gfn2_params::rep_kexp == 1.5
        && gfn1_params::rep_kexp_light == 1.5 && gfn2_params::rep_kexp_light == 1.0, "exponents of cellsum::repulsion()");
    const std::vector<double> zeff = paddedValues(nat, [&](int i) { return g1 ? gfn1_params::rep_zeff[m_atoms[i] - 1] : gfn2_params::rep_zeff[m_atoms[i] - 1]; });
    const std::vector<double> root = paddedValues(nat, [&](int i) { return std::sqrt(g1 ? gfn1_params::rep_alpha[m_atoms[i] - 1] : gfn2_params::rep_alpha[m_atoms[i] - 1]); });
    const std::vector<double> light = paddedValues(nat, [&](int i) { return !g1 && m_atoms[i] <= 2 ? 1.0 : 0.0; });
    RowResults rows(nat);
    forRows([&](const std::function<void(int, int)>& w) { parallelStripes(effectiveIntraThreads(nat), w); }, rows, [&](int i, double* g, double* w) {
        return cellsum::repulsion(R, &xyz[3 * i], zeff[i], root[i], light[i], zeff.data(), root.data(), light.data(), g, w);
    });
    return rows.energy();
}

/* ------------------------------------------------------------------ *
 *  GFN1 halogen bond with images (tblite classical/halogen.f90)       *
 *  X-A pairs over images within 20 Bohr; B = nearest atom or image of X *
 * ------------------------------------------------------------------ */
double XTB::calcHalogenBondEnergyPeriodic() const
{
    if (m_method != MethodType::GFN1) return 0.0;
    const int nat = m_atomcount;
    if (nat < 2) return 0.0;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcHalogenCutoffBohr);

    double exb = 0.0;
    for (int x = 0; x < nat; ++x) {
        const int zx = m_atoms[x];
        if (!xb_is_halogen(zx)) continue;
        const double cc = gfn1_params::halogen_bond[zx - 1];
        if (cc == 0.0) continue;   // Cl in GFN1
        // nearest neighbour B of X over atoms and images (dxb = B - X)
        double best = std::numeric_limits<double>::max();
        double dxb[3] = { 0.0, 0.0, 0.0 };
        bool found = false;
        for (int m = 0; m < nat; ++m) {
            PBCUtils::forEachImage(images, &xyz[3 * x], &xyz[3 * m], m == x,
                [&](double dx, double dy, double dz, double r2) {
                    if (r2 < best) {
                        best = r2;
                        dxb[0] = -dx; dxb[1] = -dy; dxb[2] = -dz;   // d = X - (B + T)
                        found = true;
                    }
                });
        }
        if (!found) continue;
        const double d2bx = best;
        for (int a = 0; a < nat; ++a) {
            if (!xb_is_acceptor(m_atoms[a])) continue;
            const double r0ax = gfn1_params::halogen_radscale * (atomic_rad_au(zx) + atomic_rad_au(m_atoms[a]));
            PBCUtils::forEachImage(images, &xyz[3 * x], &xyz[3 * a], false,
                [&](double dx, double dy, double dz, double d2ax) {
                    const double dxa[3] = { -dx, -dy, -dz };   // A + T - X
                    const double dba[3] = { dxa[0] - dxb[0], dxa[1] - dxb[1], dxa[2] - dxb[2] };
                    const double d2ab = dba[0]*dba[0] + dba[1]*dba[1] + dba[2]*dba[2];
                    const double rax = std::sqrt(d2ax);
                    const double xy = std::sqrt(d2bx * d2ax);
                    const double term = (d2bx + d2ax - d2ab) / xy;
                    const double aterm = std::pow(0.5 - 0.25 * term, 6.0);
                    const double t13 = r0ax / rax;
                    const double t14 = std::pow(t13, 12.0);
                    exb += aterm * cc * (t14 - gfn1_params::halogen_damping * std::pow(t13, 6.0)) / (1.0 + t14);
                });
        }
    }
    return exb;
}

/* ------------------------------------------------------------------ *
 *  GFN1 D3 with images                                                *
 * ------------------------------------------------------------------ */
double XTB::calcD3DispersionPeriodic(bool need_gradient) const
{
    if (!m_d3_generator)
        m_d3_generator = std::make_unique<::D3ParameterGenerator>(::D3ParameterGenerator::createForGFN1());
    ::D3ParameterGenerator& d3 = *m_d3_generator;
    const int nat = m_atomcount;

    // D3 coordination number (exp counting, k1 16, k2 4/3 on the D3 covalent radii) over images within 25 Bohr
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList cn_images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD3CnCutoffBohr);
    const std::vector<double>& rcov_A = CNCalculator::covalentRadiiD3();

    // H4 (Nov 2026): CN, weights, pair sum, chain rule and virial on the CUDA device (host below on failure, with an
    // element without D3 data, or with CURCUMA_PBC_GPU_HOST=d3)
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("d3")) {
        const auto tb = d3.buildDeviceTables(m_atoms);
        bool typed = tb.nt > 0;
        for (int i = 0; i < nat && typed; ++i) typed = tb.atom_type[i] >= 0;
        if (typed) {
            const PBCUtils::LatticeImageList pimg = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD3PairCutoffBohr);
            std::vector<double> ctr(3 * cn_images.trans.size()), ptr(3 * pimg.trans.size());
            for (size_t t = 0; t < cn_images.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) ctr[3 * t + k] = cn_images.trans[t][k];
            for (size_t t = 0; t < pimg.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) ptr[3 * t + k] = pimg.trans[t][k];
            const bool vir_on = need_gradient && m_want_virial;
            std::vector<double> g(3 * nat, 0.0), v9(9, 0.0);
            double e_dev = 0.0;
            const bool d3_dev = !pbcGpuStageInjectFail("d3") && m_gpu_scf->d3DispersionPeriodic(nat, m_atoms.data(), xyz.data(), tb.nt,
                tb.atom_type.data(), tb.c6tab.data(), tb.r6tab.data(), tb.nref.data(), tb.refcn.data(), rcov_A.data(),
                static_cast<int>(rcov_A.size()), tb.s6, tb.s8, tb.a1, tb.a2, AA_TO_AU, m_cell_bohr.L,
                static_cast<int>(cn_images.trans.size()), ctr.data(), cn_images.cutoff2,
                static_cast<int>(pimg.trans.size()), ptr.data(), pimg.cutoff2, need_gradient, vir_on, &e_dev,
                g.data(), v9.data());
            if (!d3_dev) pbcGpuStageFallback("d3", m_gpu_scf->lastError());
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic D3 on the {}", d3_dev ? "device" : "host (device call failed)");
            if (d3_dev) {
                m_disp_gradient = Matrix::Zero(nat, 3);
                m_disp_dEdcn = Vector();
                m_disp_dEdq = Vector();
                m_disp_virial.setZero();
                if (need_gradient)
                    for (int i = 0; i < nat; ++i)
                        for (int k = 0; k < 3; ++k) m_disp_gradient(i, k) = g[3 * i + k];
                if (vir_on)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) m_disp_virial(a, b) = v9[3 * a + b];
                m_disp_gradient_valid = need_gradient;
                return e_dev;
            }
        } else {
            pbcGpuStageFallback("d3", "element without D3 device table");
        }
    }
    // CPU stage 2 (Nov 2026): CN, pair term and chain rule in the gather form (src/tools/pbc_gather.h): CN,
    // gradient and dE/dCN, and the replayed energy and virial, bitwise the serial loops for any thread count.
    using d3clk = std::chrono::steady_clock;   // verbosity-3 profile, no numerical effect
    const auto td3_0 = d3clk::now();
    const PBCGather::StripeRunner run = PBCGather::StripeRunner([this, nthr_ = effectiveIntraThreads(nat)](const std::function<void(int, int)>& w) { parallelStripes(nthr_, w); });
    std::vector<double> cn(nat, 0.0);
    const cellsum::Rows cn_rows = cellRows(m_cell_bohr, nat, xyz, kPbcD3CnCutoffBohr);
    const auto known = [&](int i) { return m_atoms[i] >= 1 && m_atoms[i] <= static_cast<int>(rcov_A.size()); };
    const std::vector<double> rc = paddedValues(nat, [&](int i) { return known(i) ? (4.0 / 3.0) * rcov_A[m_atoms[i] - 1] * AA_TO_AU : 0.0; });
    const std::vector<double> on = paddedValues(nat, [&](int i) { return known(i) ? 1.0 : 0.0; });
    parallelStripes(effectiveIntraThreads(nat), [&](int tid, int nth) {
        for (int i = tid; i < nat; i += nth)
            if (known(i)) cn[i] = cellsum::coordination(false, cn_rows, &xyz[3 * i], rc[i], rc.data(), on.data());
    });
    const auto td3_1 = d3clk::now();
    d3.prepareForEnergyGradientWithCN(m_atoms, m_geometry, cn);

    const PBCUtils::LatticeImageList pair_images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD3PairCutoffBohr);
    m_disp_gradient = Matrix::Zero(nat, 3);
    m_disp_dEdcn = need_gradient ? Vector::Zero(nat) : Vector();
    m_disp_dEdq = Vector();
    m_disp_virial.setZero();
    Eigen::Matrix3d* vir = (need_gradient && m_want_virial) ? &m_disp_virial : nullptr;
    const auto td3_2 = d3clk::now();
    const double e_disp = d3.getEnergyAndGradientPeriodic(need_gradient, m_disp_gradient, m_disp_dEdcn, pair_images, vir,
                                                          &run);
    const auto td3_3 = d3clk::now();
    auto d3_report = [&]() {
        if (CurcumaLogger::get_verbosity() < 3) return;
        auto ms = [](d3clk::time_point a, d3clk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        CurcumaLogger::info_fmt("  periodic D3: CN {:.1f} ms, weights {:.1f} ms, pairs {:.1f} ms, CN chain {:.1f} ms",
                                ms(td3_0, td3_1), ms(td3_1, td3_2), ms(td3_2, td3_3), ms(td3_3, d3clk::now()));
    };
    if (!need_gradient) {
        m_disp_gradient_valid = false;
        d3_report();
        return e_disp;
    }
    // CN chain rule with the same image sum (P3 gate): dE/dCN_k * dCN_k/dx over images (j, T) of each pair
    if (m_disp_dEdcn.size() == nat) {
        const std::vector<double> dE = paddedValues(nat, [&](int i) { return m_disp_dEdcn(i); });
        RowResults rows(nat);
        forRows(run, rows, [&](int i, double* g, double* w) {
            if (known(i)) cellsum::coordinationGradient(false, cn_rows, &xyz[3 * i], rc[i], rc.data(), on.data(), dE[i], dE.data(), g, w);
            return 0.0;
        });
        rows.addGradient(m_disp_gradient);
        if (vir) rows.addVirial(*vir);
        m_disp_dEdcn = Vector();
    }
    m_disp_gradient_valid = true;
    d3_report();
    return e_disp;
}

/* ------------------------------------------------------------------ *
 *  GFN2 D4 with images                                                *
 * ------------------------------------------------------------------ */
void XTB::primeD4CnPeriodic(const Matrix& geom_bohr) const
{
    if (!m_d4_generator) return;
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD4CnCutoffBohr);
    // B1 (Claude Generated, Nov 2026): on the CUDA device (host loop on failure or CURCUMA_PBC_GPU_HOST=d4cn)
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("d4cn")) {
        const int nat = m_atomcount;
        std::vector<double> xyz(3 * static_cast<size_t>(nat)), tr(3 * images.trans.size()), cn(nat, 0.0);
        for (int i = 0; i < nat; ++i)
            for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geom_bohr(i, k);
        for (size_t t = 0; t < images.trans.size(); ++t)
            for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
        const auto tab = curcuma::dispersion::d4CovalentCNTables();
        if (!pbcGpuStageInjectFail("d4cn")
            && m_gpu_scf->d4CovalentCnPeriodic(nat, m_atoms.data(), xyz.data(), tab.rad, tab.en, tab.kn, tab.k4, tab.k5,
                                            tab.k6, m_cell_bohr.L, static_cast<int>(images.trans.size()), tr.data(),
                                            images.cutoff2, cn.data())) {
            m_d4_generator->setPrecomputedCovalentCN(std::move(cn));
            return;
        }
        pbcGpuStageFallback("d4cn", m_gpu_scf->lastError());
    }
    const PBCGather::StripeRunner run = PBCGather::StripeRunner([this, nthr_ = effectiveIntraThreads(m_atomcount)](const std::function<void(int, int)>& w) { parallelStripes(nthr_, w); });   // CPU stage 2
    m_d4_generator->setPrecomputedCovalentCN(
        curcuma::dispersion::computeD4CovalentCNPeriodic(m_atoms, geom_bohr, images, &run));
}

double XTB::calcD4DispersionPeriodic(bool need_gradient) const
{
    (void)need_gradient;   // the gradient block is cheap and always filled, as on the cell-free path
    if (!m_d4_generator) {
        nlohmann::json d4_config;
        d4_config["d4_s6"] = 1.0;
        d4_config["d4_s8"] = 2.7;
        d4_config["d4_a1"] = 0.52;
        d4_config["d4_a2"] = 5.0;
        d4_config["d4_alp"] = 16.0;
        ConfigManager cfg("d4param", d4_config);
        m_d4_generator = std::make_unique<::D4ParameterGenerator>(cfg);
        m_d4_generator->setBuildPairLists(false);
    }
    if (!m_d4_evaluator) {
        curcuma::dispersion::D4Params p;
        p.s6 = 1.0; p.s8 = 2.7; p.a1 = 0.52; p.a2 = 5.0; p.s9 = 5.0; p.alpha = 16.0;
        p.damping = curcuma::dispersion::DampingFormula::StandardBJ_D4;
        p.per_reference_charge = true;
        m_d4_evaluator = std::make_unique<curcuma::dispersion::D4Evaluator>(m_d4_generator.get(), p);
        m_d4_evaluator->setParallel([this](int n, const std::function<void(int, int)>& f) { parallelStripes(n, f); });
    }
    const int nat = m_atomcount;
    const Matrix geom_bohr = m_geometry * AA_TO_AU;
    m_d4_generator->setTopologyCharges(m_wfn.q_at);
    if (!m_d4_prepared) {
        m_d4_generator->setUseD4SingleShotEEQ(false);
        m_d4_generator->setD4CovalentCN(true);
        primeD4CnPeriodic(geom_bohr);
        m_d4_generator->GenerateParameters(m_atoms, geom_bohr);
        ++m_d4_genparams_calls;
        m_d4_prepared = true;
        m_d4_evaluator->invalidatePairCache();
    }

    const PBCUtils::LatticeImageList pair_images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD4PairCutoffBohr);
    const PBCUtils::LatticeImageList atm_images = PBCUtils::makeLatticeImageList(m_cell_bohr, d4AtmCutoffEffective());
    const PBCUtils::LatticeImageList cn_images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcD4CnCutoffBohr);

    // Stage T: the periodic pair and ATM loops run on fixed blocks over the gated intra-thread budget
    m_d4_evaluator->setThreads(effectiveIntraThreads(nat));
    using d4clk = std::chrono::steady_clock;
    const auto td0 = d4clk::now();
    m_disp_virial.setZero();
    Eigen::Matrix3d* vir = m_want_virial ? &m_disp_virial : nullptr;   // P4
    // H5 (Nov 2026): the pair term on the CUDA device (reference weights on the host, O(N)); host evaluator on any
    // failure, before the device C6 cache exists, or with CURCUMA_PBC_GPU_HOST=d4pair
    bool pairs_device = false;
    double E = 0.0;
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("d4pair")) {
        std::vector<double> W, dWq, dWc;
        m_d4_generator->buildRefWFlat(m_atoms, m_d4_generator->getZetaCharges(), W, dWq, dWc);
        const std::vector<int>& refn = m_d4_generator->getRefN();
        std::vector<int> nrefv(nat);
        std::vector<double> sq(nat), xyz(3 * nat), tr(3 * pair_images.trans.size()), g(3 * nat), dcn(nat), dq(nat),
            v9(9, 0.0);
        for (int a = 0; a < nat; ++a) {
            const int Z = m_atoms[a];
            nrefv[a] = (Z >= 1 && (Z - 1) < static_cast<int>(refn.size())) ? refn[Z - 1] : 0;
            sq[a] = m_d4_generator->getSqrtZr4r2(Z);
            for (int k = 0; k < 3; ++k) xyz[3 * a + k] = geom_bohr(a, k);
        }
        for (size_t t = 0; t < pair_images.trans.size(); ++t)
            for (int k = 0; k < 3; ++k) tr[3 * t + k] = pair_images.trans[t][k];
        const curcuma::dispersion::D4Params& dp = m_d4_evaluator->params();
        pairs_device = !pbcGpuStageInjectFail("d4pair") && m_gpu_scf->d4PairsPeriodic(nat, m_atoms.data(), nrefv.data(), sq.data(), xyz.data(), W.data(),
            dWq.data(), dWc.data(), dp.s6, dp.s8, dp.a1, dp.a2, m_cell_bohr.L, static_cast<int>(pair_images.trans.size()),
            tr.data(), pair_images.cutoff2, vir != nullptr, &E, g.data(), dcn.data(), dq.data(), v9.data());
        if (!pairs_device) pbcGpuStageFallback("d4pair", m_gpu_scf->lastError());
        if (pairs_device) {
            m_disp_gradient = Matrix::Zero(nat, 3);
            m_disp_dEdcn = Vector::Zero(nat);
            m_disp_dEdq = Vector::Zero(nat);
            for (int a = 0; a < nat; ++a) {
                for (int k = 0; k < 3; ++k) m_disp_gradient(a, k) = g[3 * a + k];
                m_disp_dEdcn(a) = dcn[a];
                m_disp_dEdq(a) = dq[a];
            }
            if (vir)
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) (*vir)(a, b) += v9[3 * a + b];
        }
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info_fmt("  periodic D4 pairs on the {}", pairs_device ? "device" : "host (device call failed)");
    }
    if (!pairs_device)
        E = m_d4_evaluator->computeEnergyAndGradientPeriodic(m_atoms, geom_bohr, pair_images,
            /*with_gradient=*/true, m_disp_gradient, m_disp_dEdcn, m_disp_dEdq, /*with_dEdq=*/true, vir);
    const auto td1 = d4clk::now();
    // G4a (Nov 2026): the ATM on the CUDA device when the periodic device SCF is on (G1 wrapper); every failure
    // (backend without the kernel, allocation) falls back to the host loop below.
    bool atm_device = false;
    double t_atm_c6 = 0.0;
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("atm")) {
        std::vector<double> c6f, dc6f;
        m_d4_generator->buildAtmC6Flat(m_atoms, c6f, dc6f);
        t_atm_c6 = std::chrono::duration<double, std::milli>(d4clk::now() - td1).count();
        std::vector<double> xyz(3 * nat), r4r2(nat), trans(3 * atm_images.trans.size());
        for (int i = 0; i < nat; ++i) {
            for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geom_bohr(i, k);
            r4r2[i] = m_d4_generator->getSqrtZr4r2(m_atoms[i]);
        }
        for (size_t t = 0; t < atm_images.trans.size(); ++t)
            for (int k = 0; k < 3; ++k) trans[3 * t + k] = atm_images.trans[t][k];
        std::vector<double> e_at(nat), g_at(3 * nat), dcn_at(nat), v_at(m_want_virial ? 6 * nat : 0);
        if (!pbcGpuStageInjectFail("atm") && m_gpu_scf->dispersionATMPeriodic(nat, xyz.data(), r4r2.data(), c6f.data(), dc6f.data(), m_cell_bohr.L,
                static_cast<int>(atm_images.trans.size()), trans.data(), atm_images.cutoff2, /*s9=*/5.0, /*a1=*/0.52,
                /*a2=*/5.0, /*alp=*/16.0, m_want_virial, e_at.data(), g_at.data(), dcn_at.data(),
                m_want_virial ? v_at.data() : nullptr)) {
            double esum = 0.0;
            double vs[6] = { 0, 0, 0, 0, 0, 0 };
            for (int a = 0; a < nat; ++a) {
                esum += e_at[a];
                for (int k = 0; k < 3; ++k) m_disp_gradient(a, k) += g_at[3 * a + k];
                m_disp_dEdcn(a) += dcn_at[a];
                if (m_want_virial)
                    for (int k = 0; k < 6; ++k) vs[k] += v_at[6 * a + k];
            }
            E += esum / 3.0;   // every translation class of triples once per member
            if (vir) {
                const int ia[6] = { 0, 0, 0, 1, 1, 2 }, ib[6] = { 0, 1, 2, 1, 2, 2 };
                for (int k = 0; k < 6; ++k) {
                    (*vir)(ia[k], ib[k]) += vs[k] / 3.0;
                    if (ia[k] != ib[k]) (*vir)(ib[k], ia[k]) += vs[k] / 3.0;
                }
            }
            atm_device = true;
        }
        if (!atm_device) pbcGpuStageFallback("atm", m_gpu_scf->lastError());
    }
    if (!atm_device) {
        m_d4_evaluator->setFastPow(m_fast_atm);   // -xtb.fast_cpu lever atm
        E += m_d4_evaluator->computeATMPeriodic(m_atoms, geom_bohr, atm_images, /*with_gradient=*/true,
            m_disp_gradient, m_disp_dEdcn, vir);
        t_atm_c6 = m_d4_evaluator->lastAtmSetupMs();   // profile only (C6 set-up inside the host ATM)
    }
    const auto td2 = d4clk::now();

    // CN chain rule with the D4 CN's own derivative over images (as the cell-free path, d4_ncoord)
    bool cnfold_device = false;
    if (m_disp_dEdcn.size() == nat) {
        // C1 (Nov 2026): on the CUDA device when the periodic device SCF is on; the host loop runs on any failure or
        // with CURCUMA_PBC_GPU_HOST=cnfold.
        if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("cnfold")) {
            const auto tab = curcuma::dispersion::d4CovalentCNTables();
            std::vector<double> xyz(3 * nat), rc(nat), enz(nat), dcn(nat), tr(3 * cn_images.trans.size()),
                g(3 * nat, 0.0), v9(9, 0.0);
            for (int i = 0; i < nat; ++i) {
                for (int k = 0; k < 3; ++k) xyz[3 * i + k] = geom_bohr(i, k);
                const int z = m_atoms[i];
                const bool zok = (z >= 1 && z <= 118);
                rc[i] = zok ? tab.rad[z] : 0.0;
                enz[i] = zok ? tab.en[z] : 0.0;
                dcn[i] = m_disp_dEdcn(i);
            }
            for (size_t t = 0; t < cn_images.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) tr[3 * t + k] = cn_images.trans[t][k];
            cnfold_device = !pbcGpuStageInjectFail("cnfold") && m_gpu_scf->d4CnFoldPeriodic(nat, xyz.data(), rc.data(), enz.data(), dcn.data(), tab.kn,
                tab.k4, tab.k5, tab.k6, m_cell_bohr.L, static_cast<int>(cn_images.trans.size()), tr.data(),
                cn_images.cutoff2, vir != nullptr, g.data(), v9.data());
            if (!cnfold_device) pbcGpuStageFallback("cnfold", m_gpu_scf->lastError());
            if (cnfold_device) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) m_disp_gradient(i, k) += g[3 * i + k];
                if (vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) (*vir)(a, b) += v9[3 * a + b];
            }
        }
        if (!cnfold_device) {
            const PBCGather::StripeRunner run = PBCGather::StripeRunner([this, nthr_ = effectiveIntraThreads(nat)](const std::function<void(int, int)>& w) { parallelStripes(nthr_, w); });   // CPU stage 2
            curcuma::dispersion::addD4CovalentCNGradientPeriodic(m_atoms, geom_bohr, m_disp_dEdcn, m_disp_gradient, cn_images,
                                                                 vir, &run);
        }
        m_disp_dEdcn = Vector();
    }
    if (CurcumaLogger::get_verbosity() >= 3) {
        auto ms = [](d4clk::time_point a, d4clk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        CurcumaLogger::info_fmt("  periodic D4: pairs {:8.2f} ms, ATM {:8.2f} ms ({}, host C6 {:.1f} ms), CN fold {:8.2f} ms ({})",
                                ms(td0, td1), ms(td1, td2), atm_device ? "device" : "host", t_atm_c6, ms(td2, d4clk::now()),
                                cnfold_device ? "device" : "host");
    }
    // q-response: only the variational route (dE_D4/dq in the Fock potential, charge Pulay) exists with a
    // cell; setPeriodicCell() refuses the other d4_charge_source values.
    m_disp_gradient_valid = true;
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::param("dispersion_d4_native_periodic", fmt::format("{:.6f} Eh", E));
    return E;
}

/* ------------------------------------------------------------------ *
 *  P2a: overlap and bare Hamiltonian at the Gamma point               *
 *  S(Gamma) = sum_T S(T), H0 likewise (tblite xtb/h0.f90 with trans):   *
 *  every shell pair over the images within the integral cutoff, the   *
 *  self images (iat == jat, T != 0) with the off-site hscale/shpoly    *
 *  of Z_i = Z_j, the on-atom T = 0 block exactly as the vacuum kernel. *
 * ------------------------------------------------------------------ */
double XTB::pbcIntegralCutoffBohr() const
{
    if (m_pbc_integral_cutoff > 0.0) return m_pbc_integral_cutoff;
    // tblite basis/type.f90 get_cutoff: intcut = 25 at accuracy 1; cutoff = min(sqrt(2 intcut / min_alpha), 40)
    double min_alpha = std::numeric_limits<double>::max();
    for (const auto& sh : m_basis.cgto)
        for (double a : sh.alpha)
            if (a > 0.0 && a < min_alpha) min_alpha = a;
    if (!(min_alpha < std::numeric_limits<double>::max())) return 40.0;
    return std::min(std::sqrt(2.0 * 25.0 / min_alpha), 40.0);
}

void XTB::getHamiltonianH0Periodic(const Vector& se, Matrix& S, Matrix& H0) const
{
    const int nat = m_atomcount;
    const int nsh = m_basis.nsh;
    const int nao = m_basis.nao;
    const std::vector<double> xyz_bohr = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, pbcIntegralCutoffBohr());

    S = Matrix::Zero(nao, nao);
    H0 = Matrix::Zero(nao, nao);

    std::vector<bool> valence(nsh, false);
    if (m_method == MethodType::GFN1) {
        for (int iat = 0; iat < nat; ++iat) {
            bool ang_seen[3] = { false, false, false };
            for (int ish = 0; ish < m_basis.nsh_at[iat]; ++ish) {
                const int sh = m_basis.ish_at[iat] + ish;
                const int l = m_basis.ang_sh[sh];
                if (!ang_seen[l]) { valence[sh] = true; ang_seen[l] = true; }
            }
        }
    }
    std::vector<int> sh_z(nsh);
    for (int s = 0; s < nsh; ++s) sh_z[s] = m_basis.z[m_basis.sh2at[s]];
    std::vector<CGTO::Shell> shells(nsh);
    for (int ish = 0; ish < nsh; ++ish) shells[ish] = as_cgto_shell(m_basis.cgto[ish]);

    const int n_threads = effectiveIntraThreads(nsh);
    parallelStripes(n_threads, [&](int tid, int nth) {
    for (int ish_a = tid; ish_a < nsh; ish_a += nth) {
        const int iat = m_basis.sh2at[ish_a];
        const int ia_start = m_basis.iao_sh[ish_a];
        const int ia_nao = m_basis.nao_sh[ish_a];
        const CGTO::Shell& sh_a = shells[ish_a];
        const double zeta_a = m_basis.cgto[ish_a].slater_exp;
        const int ang_a = m_basis.ang_sh[ish_a];
        const double* xi = &xyz_bohr[3 * iat];

        for (int ish_b = 0; ish_b < nsh; ++ish_b) {
            const int jat = m_basis.sh2at[ish_b];
            const int jb_start = m_basis.iao_sh[ish_b];
            const int jb_nao = m_basis.nao_sh[ish_b];
            const CGTO::Shell& sh_b = shells[ish_b];
            const int ang_b = m_basis.ang_sh[ish_b];
            const double avg_eps = 0.5 * (se(ish_a) + se(ish_b));
            const int zi = sh_z[ish_a], zj = sh_z[ish_b];

            // off-site scaling (distance independent part), also for the self images
            double hs;
            if (m_method == MethodType::GFN1) {
                const bool vi = valence[ish_a], vj = valence[ish_b];
                if (vi && vj) {
                    const double den = std::pow(pauling_en[zi - 1] - pauling_en[zj - 1], 2);
                    hs = gfn1::kpair(zi, zj) * gfn1::kshell(ang_a, ang_b) * (1.0 + gfn1::enscale * den);
                } else if (vi && !vj) {
                    hs = 0.5 * (gfn1::kshell(ang_a, ang_a) + gfn1::kdiff);
                } else if (!vi && vj) {
                    hs = 0.5 * (gfn1::kshell(ang_b, ang_b) + gfn1::kdiff);
                } else {
                    hs = gfn1::kdiff;
                }
            } else {
                const double zeta_b = m_basis.cgto[ish_b].slater_exp;
                const double den = std::pow(pauling_en[zi - 1] - pauling_en[zj - 1], 2);
                const double enp = 1.0 + gfn2::enscale * den;
                const double km = gfn2::kpair(zi, zj) * gfn2::kshell(ang_a, ang_b) * enp;
                const double zij = std::pow(2.0 * std::sqrt(zeta_a * zeta_b) / (zeta_a + zeta_b), gfn2::wexp);
                hs = zij * km;
            }
            const double rad_sum = atomic_rad_au(zi) + atomic_rad_au(zj);

            // one image block: positions of a at xi, of b at xj_img; h_factor given
            auto addBlock = [&](const double* xj_img, double h_factor, bool onsite) {
                if (ang_a < 2 && ang_b < 2) {
                    double blk_s[9];
                    CGTO::cgto_overlap_block(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2],
                                             xj_img[0], xj_img[1], xj_img[2], blk_s);
                    for (int ia = 0; ia < ia_nao; ++ia) {
                        const int mu = ia_start + ia;
                        const int t_a = ao_to_type(ang_a, ia);
                        if (t_a < 0) continue;
                        for (int jb = 0; jb < jb_nao; ++jb) {
                            const int nu = jb_start + jb;
                            const int t_b = ao_to_type(ang_b, jb);
                            if (t_b < 0) continue;
                            const double s_ab = (onsite && ish_a == ish_b && t_a == t_b)
                                ? 1.0 : blk_s[ia * jb_nao + jb];
                            S(mu, nu) += s_ab;
                            H0(mu, nu) += avg_eps * h_factor * s_ab;
                        }
                    }
                } else {
                    double blk[6 * 6];
                    sphericalOverlapBlock(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2],
                                          xj_img[0], xj_img[1], xj_img[2], blk, 6);
                    for (int ia = 0; ia < ia_nao; ++ia) {
                        const int mu = ia_start + ia;
                        for (int jb = 0; jb < jb_nao; ++jb) {
                            const int nu = jb_start + jb;
                            double s_ab = blk[ia * 6 + jb];
                            if (onsite && ish_a == ish_b && ia == jb) s_ab = 1.0;
                            S(mu, nu) += s_ab;
                            H0(mu, nu) += avg_eps * h_factor * s_ab;
                        }
                    }
                }
            };

            if (iat == jat)
                addBlock(&xyz_bohr[3 * jat], 1.0, true);   // T = 0 on-atom block (vacuum kernel)

            // images: d = x_i - (x_j + T), so the image of j sits at x_i - d
            PBCUtils::forEachImage(images, xi, &xyz_bohr[3 * jat], iat == jat,
                [&](double dx, double dy, double dz, double r2) {
                    const double xj_img[3] = { xi[0] - dx, xi[1] - dy, xi[2] - dz };
                    const double rr = std::sqrt(std::sqrt(r2) / rad_sum);
                    const double pi_ij = (1.0 + m_h0.shpoly[ish_a] * rr) * (1.0 + m_h0.shpoly[ish_b] * rr);
                    addBlock(xj_img, hs * pi_ij, false);
                });
        }
    }
    });
}

/* ------------------------------------------------------------------ *
 *  P2a: isotropic Coulomb gamma with Ewald summation                  *
 *  gamma(is, js) = A_pt(at(is), at(js))                              *
 *                + sum_T fcut(r) [KO_gam(r) - 1/r]   (r < switch)     *
 *                + on-atom hardness as in the vacuum kernel           *
 *  A_pt: point-charge Ewald matrix (real erfc(a r)/r under the         *
 *  minimum image, reciprocal, self -2a/sqrt(pi), background           *
 *  -pi/(a^2 V)); tblite effective.f90 get_amat_3d has the same split   *
 *  except for the background term (docs/WP-PERIODIC-XTB.md, P0.4).    *
 * ------------------------------------------------------------------ */
namespace {
// tblite effective.f90 fsmooth: 1 below rcut - 1, 0 above rcut, quintic in between
inline double koSwitch(double r, double rcut)
{
    constexpr double offset = 1.0;
    if (r < rcut - offset) return 1.0;
    if (r > rcut) return 0.0;
    const double x = (r - (rcut - offset)) / offset;
    return -6.0 * x * x * x * x * x + 15.0 * x * x * x * x - 10.0 * x * x * x + 1.0;
}
} // namespace

void XTB::buildGammaMatrixPeriodic()
{
    const int nat = m_atomcount;
    const int nsh = m_basis.nsh;
    const std::vector<double> xyz_bohr = geometryBohr(m_geometry, nat);
    const coulomb::Method meth = (m_method == MethodType::GFN1) ? coulomb::Method::GFN1 : coulomb::Method::GFN2;
    const double gexp = (m_method == MethodType::GFN1) ? gfn1_params::gexp : gfn2_params::gexp;
    const double inv_gexp = 1.0 / gexp;

    using gmclk = std::chrono::steady_clock;   // G2 profile (verbosity 3), no numerical effect
    const auto tgm0 = gmclk::now();
    // 1. point-charge Ewald matrix of the atoms
    Eigen::MatrixXd pos(nat, 3);
    for (int i = 0; i < nat; ++i)
        for (int k = 0; k < 3; ++k) pos(i, k) = xyz_bohr[3 * i + k];
    const bool over_images = m_gpu_scf && m_gpu_scf->ewaldOverImages();
    const curcuma::ewald::EwaldParameters par = over_images ? hostEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut)
        : curcuma::ewald::chooseEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut > 0.0 ? m_pbc_ewald_r_cut : -1.0);
    const curcuma::ewald::EwaldSum ewald = reciprocalEwald(m_cell_bohr, par);
    std::vector<double> g(nsh);
    for (int is = 0; is < nsh; ++is)
        g[is] = coulomb::shell_hardness(meth, m_basis.z[m_basis.sh2at[is]], m_basis.ang_sh[is]);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, m_pbc_coulomb_switch);
    const double rcut = m_pbc_coulomb_switch;

    // G2 (Nov 2026): Ewald matrix, KO remainder and shell expansion on the CUDA device when the periodic device SCF
    // is on (G1 wrapper); the host statements below run on any failure or with CURCUMA_PBC_GPU_HOST=gamma.
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("gamma")) {
        const std::vector<double> ktab = ewald.kVectorTable();
        std::vector<double> tr(3 * images.trans.size());
        for (size_t t = 0; t < images.trans.size(); ++t)
            for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
        m_gamma.resize(nsh, nsh);
        const bool gm_device = !pbcGpuStageInjectFail("gamma") && m_gpu_scf->ewaldGammaPeriodic(nat, xyz_bohr.data(), m_cell_bohr.L, ewald.parameters().alpha,
            ewald.volume(), par.r_cut, ewald.numberOfKVectors(), ktab.data(), nsh, m_basis.sh2at.data(), g.data(),
            meth == coulomb::Method::GFN1, gexp, static_cast<int>(images.trans.size()), tr.data(), rcut, m_gamma.data());
        if (!gm_device) pbcGpuStageFallback("gamma", m_gpu_scf->lastError());
        if (gm_device) {
            m_pbc_ewald_alpha_used = par.alpha;
            m_pbc_ewald_nk_used = ewald.numberOfKVectors();
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic gamma on the device: {:.1f} ms ({} k vectors)",
                    std::chrono::duration<double, std::milli>(gmclk::now() - tgm0).count(), m_pbc_ewald_nk_used);
            return;
        }
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info("  periodic gamma: device call failed, host loop");
    }

    const curcuma::ewald::EwaldParameters split = hostEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut);
    const curcuma::ewald::EwaldSum reciprocal = reciprocalEwald(m_cell_bohr, split);
    const int threads = effectiveIntraThreads(nat), nk = reciprocal.numberOfKVectors();
    // reciprocal part: 2 w cos(k (x_i - x_j)) = C C^T + S S^T with C = sqrt(2 w) cos(k x), S = sqrt(2 w) sin(k x)
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(nat, nat);
    {
        const curcuma::ewald::EwaldPhaseTable tab = reciprocal.phaseTable(pos);
        const std::vector<double> k_table = reciprocal.kVectorTable();
        const std::vector<int> index = reciprocal.kVectorIndices();
        const int block = std::max(1, std::min(nk, (16 << 20) / (16 * nat)));
        Eigen::MatrixXd C(nat, 2 * block);
        // CURCUMA_PBC_SERIAL_BLAS=1 (diagnostic): serial BLAS here and in the overlap Cholesky, for thread-count tests
        static const bool serial_blas = std::getenv("CURCUMA_PBC_SERIAL_BLAS") != nullptr;
        for (int first = 0; first < nk; first += block) {
            const int nb = std::min(block, nk - first);
            parallelStripes(threads, [&](int tid, int nth) {
                for (int kk = tid; kk < nb; kk += nth) {
                    const double sw = std::sqrt(2.0 * k_table[4 * (first + kk) + 3]);
                    const double *re[3], *im[3];
                    double sign[3];
                    for (int a = 0; a < 3; ++a) {
                        const int n = index[3 * (first + kk) + a];
                        re[a] = tab.re[a].data() + static_cast<std::size_t>(std::abs(n)) * nat;
                        im[a] = tab.im[a].data() + static_cast<std::size_t>(std::abs(n)) * nat;
                        sign[a] = n < 0 ? -1.0 : 1.0;
                    }
                    double *c = &C(0, kk), *d = &C(0, nb + kk);
                    for (int i = 0; i < nat; ++i) {
                        const double yi = sign[1] * im[1][i], zi = sign[2] * im[2][i], xi = sign[0] * im[0][i];
                        const double r = re[0][i] * re[1][i] - xi * yi, t = re[0][i] * yi + xi * re[1][i];
                        c[i] = sw * (r * re[2][i] - t * zi);
                        d[i] = sw * (r * zi + t * re[2][i]);
                    }
                }
            });
            MklThreadScope blas(serial_blas ? 1 : threads);
            A.selfadjointView<Eigen::Lower>().rankUpdate(C.leftCols(2 * nb));
        }
    }
    // real space with images, self and background
    {
        const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz_bohr, split.r_cut);
        const double background = M_PI / (split.alpha * split.alpha * reciprocal.volume());
        parallelStripes(threads, [&](int tid, int nth) {
            std::vector<double> K(R.padded());
            for (int j = tid; j < nat; j += nth) {
                std::fill(K.begin(), K.end(), 0.0);
                cellsum::ewald(R, &xyz_bohr[3 * j], split.alpha, cellsum::ErfcSeries::get().c, K.data());
                for (int i = j; i < nat; ++i) A(i, j) += K[i] - background;
                A(j, j) -= 2.0 * split.alpha / std::sqrt(M_PI);
            }
        });
    }
    m_pbc_ewald_alpha_used = split.alpha;
    m_pbc_ewald_nk_used = nk;
    const auto tgm1 = gmclk::now();

    // 2. shell matrix: Ewald part per atom pair plus the short-range Klopman-Ohno remainder over the images
    static_assert(gfn1_params::gexp == 2.0 && gfn2_params::gexp == 2.0, "exponent of cellsum::klopmanOhno()");
    m_gamma.resize(nsh, nsh);
    const cellsum::Rows R = cellRows(m_cell_bohr, nsh, xyz_bohr, rcut, m_basis.sh2at.data());
    parallelStripes(threads, [&](int tid, int nth) {
        std::vector<double> K(R.padded()), a(R.padded(), 1.0), gam(nsh);
        for (int is = tid; is < nsh; is += nth) {
            const int iat = m_basis.sh2at[is];
            for (int js = is; js < nsh; ++js) {
                gam[js] = is == js ? g[is] : coulomb::average(meth, g[is], g[js]);
                a[js] = 1.0 / (gam[js] * gam[js]);
            }
            std::fill(K.begin(), K.end(), 0.0);
            cellsum::klopmanOhno(R, &xyz_bohr[3 * iat], rcut, a.data(), K.data());
            for (int js = is; js < nsh; ++js) {
                const int jat = m_basis.sh2at[js];
                const double val = A(std::max(iat, jat), std::min(iat, jat)) + K[js] + (iat == jat ? gam[js] : 0.0);   // on-atom: raw hardness or the pair average
                m_gamma(is, js) = val;
                m_gamma(js, is) = val;
            }
        }
    });
    if (CurcumaLogger::get_verbosity() >= 3) {
        auto ms = [](gmclk::time_point a, gmclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        CurcumaLogger::info_fmt("  periodic gamma: Ewald matrix {:.1f} ms ({} k vectors), KO remainder {:.1f} ms",
                                ms(tgm0, tgm1), m_pbc_ewald_nk_used, ms(tgm1, gmclk::now()));
    }
}

/* ------------------------------------------------------------------ *
 *  P2b: GFN2 anisotropic electrostatics (dipole, quadrupole) with a    *
 *  cell. The Ewald parameters and translation lists follow tblite     *
 *  exactly (coulomb/ewald.f90 search_alpha / search_cutoff with the    *
 *  multipole terms, conv = 100 eps, box-shaped lattice points of       *
 *  cutoff.f90) because the direct sum also truncates the damping       *
 *  remainder (fdmp - 1) g3 ~ r^-6 of the damped kernels: a different   *
 *  direct cutoff is a different (converging) model value, documented   *
 *  in docs/WP-PERIODIC-XTB.md P2b.                                      *
 * ------------------------------------------------------------------ */
namespace {

constexpr double kTbliteEps = 1.4901161193847656e-08;   // sqrt(epsilon(0.0_wp))
constexpr double kSqrtPi = 1.7724538509055159;

inline double tbDirMp(double dist, double alpha)
{
    const double arg = alpha * dist;
    return (2.0 / kSqrtPi * arg * std::exp(-arg * arg) + std::erfc(arg)) / (dist * dist * dist);
}
inline double tbRecMp(double dist, double alpha, double vol)
{
    return 4.0 * M_PI * std::exp(-0.25 * dist * dist / (alpha * alpha)) / vol;
}

// tblite search_cutoff: smallest x (by bisection) with term(x) <= conv
template <class F>
double tbSearchCutoff(F term, double conv)
{
    double x = kTbliteEps;
    double y = term(x);
    while (y > conv && x <= 1.0e300) { x *= 2.0; y = term(x); }
    double xl = 0.5 * x, yl = term(xl), xr = x, yr = y;
    for (int iter = 0; iter < 30; ++iter) {
        if (yl - yr <= conv) break;
        x = 0.5 * (xl + xr);
        y = term(x);
        if (y >= conv) { xl = x; yl = y; } else { xr = x; yr = y; }
    }
    return x;
}

// tblite search_alpha for the multipole terms (lattice orthorhombic: rlen = 2 pi / L_max, dlen = L_min)
double tbSearchAlphaMultipole(const PBCUtils::OrthoCell& cell)
{
    const double vol = cell.L[0] * cell.L[1] * cell.L[2];
    const double dlen = cell.minLength();
    const double rlen = 2.0 * M_PI / std::max(cell.L[0], std::max(cell.L[1], cell.L[2]));
    auto diff = [&](double a) {
        return (tbRecMp(4.0 * rlen, a, vol) - tbRecMp(5.0 * rlen, a, vol))
             - (tbDirMp(2.0 * dlen, a) - tbDirMp(3.0 * dlen, a));
    };
    const double tol = kTbliteEps;
    double alpha = kTbliteEps;
    double d = diff(alpha);
    while (d < -tol && alpha <= 1.0e300) { alpha *= 2.0; d = diff(alpha); }
    if (alpha > 1.0e300 || alpha == kTbliteEps) return 0.25;
    double alpl = 0.5 * alpha;
    while (d < tol && alpha <= 1.0e300) { alpha *= 2.0; d = diff(alpha); }
    if (alpha > 1.0e300) return 0.25;
    double alpr = alpha;
    alpha = 0.5 * (alpl + alpr);
    d = diff(alpha);
    int ibs = 0;
    while (std::abs(d) > tol && ibs <= 30) {
        if (d < 0) alpl = alpha; else alpr = alpha;
        alpha = 0.5 * (alpl + alpr);
        d = diff(alpha);
        ++ibs;
    }
    if (ibs > 30) return 0.25;
    return alpha;
}

// tblite get_lattice_points: every n with |n_a| <= ceil(rthr / L_a) (box, no spherical filter); origin optional
std::vector<std::array<double, 3>> tbBoxPoints(const double L[3], double rthr, bool with_origin)
{
    int rep[3];
    for (int a = 0; a < 3; ++a) rep[a] = static_cast<int>(std::ceil(rthr / L[a]));
    std::vector<std::array<double, 3>> pts;
    for (int ix = -rep[0]; ix <= rep[0]; ++ix)
        for (int iy = -rep[1]; iy <= rep[1]; ++iy)
            for (int iz = -rep[2]; iz <= rep[2]; ++iz) {
                if (!with_origin && ix == 0 && iy == 0 && iz == 0) continue;
                pts.push_back({ ix * L[0], iy * L[1], iz * L[2] });
            }
    return pts;
}

} // namespace

void XTB::buildMultipoleInteractionMatricesPeriodic(bool host_copy) const
{
    using namespace curcuma::xtb::gfn2_params;
    const int nat = m_atomcount;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    // R4 (Nov 2026): without a host copy only the device matrices are made (no 18 nat^2 download, no host memset);
    // any device failure falls back to the host build with a copy.
    const bool device_only = !host_copy && m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("mpmat")
                             && !std::getenv("CURCUMA_PBC_MP_DEBUG");
    auto size_host = [&]() {
        for (int k = 0; k < 3; ++k) m_mp_amat_sd[k].resize(nat, nat);   // every element is written below
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) m_mp_amat_dd[a][b].resize(nat, nat);
        for (int k = 0; k < 6; ++k) m_mp_amat_sq[k].resize(nat, nat);
    };
    if (!device_only) size_host();
    bool built_device_only = false;

    const double vol = m_cell_bohr.L[0] * m_cell_bohr.L[1] * m_cell_bohr.L[2];
    double alpha = tbSearchAlphaMultipole(m_cell_bohr);
    double conv = 100.0 * kTbliteEps;
    // Diagnostic overrides (convergence experiments, tests): announced as such at warning level (Nov 23, 2026)
    if (const char* e = std::getenv("CURCUMA_PBC_MP_ALPHA")) {
        alpha = std::atof(e);
        CurcumaLogger::warn_fmt("diagnostic override CURCUMA_PBC_MP_ALPHA = {} (multipole Ewald alpha; not a production setting)", alpha);
    }
    if (const char* e = std::getenv("CURCUMA_PBC_MP_CONV")) {
        conv = std::atof(e);
        CurcumaLogger::warn_fmt("diagnostic override CURCUMA_PBC_MP_CONV = {} (multipole Ewald convergence; not a production setting)", conv);
    }
    // charge-dipole reciprocal term: -grad of (4 pi/V) sum_k w_k cos(k.r) over the full k set is sum_k w_k k sin(k.r)
    // (factor 1); tblite's get_amat_sdq_rec_3d uses 2 k sin (factor 2) over the same full set. Experiment switch.
    // Nov 23, 2026: the env overrides CURCUMA_PBC_MP_SD_FACTOR/SQ_FACTOR were removed; the PARAM is the only switch
    const double sd_rec_factor = m_pbc_mp_tblite_factors ? 2.0 : 1.0;   // -xtb.pbc_multipole_tblite_factors
    const double sq_rec_factor = m_pbc_mp_tblite_factors ? 1.0 : -1.0 / 3.0;   // tblite: +1 (see the comment at the reciprocal loop)
    auto build = [&](double alpha) {
    const double dir_cut = tbSearchCutoff([&](double x) { return tbDirMp(x, alpha); }, conv);
    const double rec_cut = tbSearchCutoff([&](double x) { return tbRecMp(x, alpha, vol); }, conv);
    const std::vector<std::array<double, 3>> dtrans = tbBoxPoints(m_cell_bohr.L, dir_cut, true);
    const double Lrec[3] = { 2.0 * M_PI / m_cell_bohr.L[0], 2.0 * M_PI / m_cell_bohr.L[1], 2.0 * M_PI / m_cell_bohr.L[2] };
    const std::vector<std::array<double, 3>> rtrans = tbBoxPoints(Lrec, rec_cut, false);
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info_fmt("  periodic multipoles: alpha {:.4f}, direct cutoff {:.2f} Bohr ({} translations), "
                                "reciprocal cutoff {:.3f} ({} k vectors)", alpha, dir_cut, dtrans.size(), rec_cut, rtrans.size());
    m_mp_pbc_alpha = alpha;      // the gradient (P3) uses the same split
    m_mp_pbc_dtrans = dtrans;
    m_mp_pbc_rtrans = rtrans;

    const double fac = 4.0 * M_PI / vol;
    const double alp2 = alpha * alpha;
    const double eps_r = kTbliteEps;

    // reciprocal weights per k (independent of the pair)
    std::vector<double> kexp(rtrans.size());
    for (size_t t = 0; t < rtrans.size(); ++t) {
        const double g2 = rtrans[t][0] * rtrans[t][0] + rtrans[t][1] * rtrans[t][1] + rtrans[t][2] * rtrans[t][2];
        kexp[t] = (g2 < eps_r) ? 0.0 : fac * std::exp(-0.25 * g2 / alp2) / g2;
    }

    // G3 (Nov 2026): the pair loop on the CUDA device when the periodic device SCF is on (G1 wrapper); it writes
    // every off-diagonal and diagonal element of the 18 blocks like the loop below, which runs on any failure.
    bool mp_device = false;
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("mpmat")) {
        std::vector<double> dt(3 * dtrans.size()), rt(3 * rtrans.size());
        for (size_t t = 0; t < dtrans.size(); ++t)
            for (int k = 0; k < 3; ++k) dt[3 * t + k] = dtrans[t][k];
        for (size_t t = 0; t < rtrans.size(); ++t)
            for (int k = 0; k < 3; ++k) rt[3 * t + k] = rtrans[t][k];
        double* outs[18];
        if (!device_only) {
            for (int k = 0; k < 3; ++k) outs[k] = m_mp_amat_sd[k].data();
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) outs[3 + a * 3 + b] = m_mp_amat_dd[a][b].data();
            for (int k = 0; k < 6; ++k) outs[12 + k] = m_mp_amat_sq[k].data();
        }
        mp_device = !pbcGpuStageInjectFail("mpmat") && m_gpu_scf->multipoleMatricesPeriodic(nat, xyz.data(), m_mp_mrad.data(), m_cell_bohr.L,
            static_cast<int>(dtrans.size()), dt.data(), static_cast<int>(rtrans.size()), rt.data(), kexp.data(),
            alpha, mp_dmp3, mp_dmp5, sd_rec_factor, sq_rec_factor, fac, device_only ? nullptr : outs);
        if (!mp_device) pbcGpuStageFallback("mpmat", m_gpu_scf->lastError());
        if (device_only && !mp_device) size_host();   // host loop below
        built_device_only = device_only && mp_device;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info_fmt("  periodic multipole matrices on the {}", !mp_device ? "host (device call failed)"
                                    : (built_device_only ? "device (no host copy)" : "device"));
    }
    if (!mp_device) {
        // Claude Generated (Dec 2026). v = x_i - x_j, target j (row), source i (column). Reciprocal part (tblite get_amat_sdq_rec_3d):
        //   SD_a = f_sd sum_k w k_a sin(k v),  DD_ab = sum_k w k_a k_b cos(k v) + fac/6 delta_ab,
        //   SQ_ab = f_sq (2 - delta_ab) sum_k w k_a k_b cos(k v) - fac/9 delta_ab
        // as products of matrices cos(k x), sin(k x); of k and -k one with twice the weight. The charge-quadrupole kernel v_a v_b / r^5 is
        // 1/3 d_a d_b (1/r) for a traceless quadrupole, hence f_sq = -1/3 (tblite has +1, docs/WP-PERIODIC-XTB.md P2b).
        // Direct part (get_amat_sdq_dir_3d): every translation of the box, damped kernel minus the screened bare one, cell_sums.h.
        std::vector<int> half;
        for (size_t t = 0; t < rtrans.size(); ++t) {
            const auto& k = rtrans[t];
            const double lead = k[0] != 0.0 ? k[0] : (k[1] != 0.0 ? k[1] : k[2]);
            if (kexp[t] != 0.0 && lead > 0.0) half.push_back(static_cast<int>(t));
        }
        const int nk = static_cast<int>(half.size()), threads = effectiveIntraThreads(nat);
        Eigen::MatrixXd X(nat, 2 * nk);
        parallelStripes(threads, [&](int tid, int nth) {
            for (int k = tid; k < nk; k += nth) {
                const auto& kv = rtrans[half[k]];
                for (int i = 0; i < nat; ++i) {
                    const double phase = kv[0] * xyz[3 * i] + kv[1] * xyz[3 * i + 1] + kv[2] * xyz[3 * i + 2];
                    X(i, k) = std::cos(phase);
                    X(i, nk + k) = std::sin(phase);
                }
            }
        });
        cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, 1.0);
        R.trans = dtrans;
        R.cutoff2 = std::numeric_limits<double>::max();
        const std::vector<double> radius = paddedValues(nat, [&](int i) { return m_mp_mrad[i]; });
        static_assert(mp_dmp3 == 3.0 && mp_dmp5 == 4.0, "damping exponents of cellsum::multipoleRadial()");
        static const int qa[6] = { 0, 0, 1, 0, 1, 2 }, qb[6] = { 0, 1, 1, 2, 2, 2 };
        const int len = R.padded(), width = 48, blocks = (nat + width - 1) / width;   // the width does not depend on the threads
        parallelStripes(std::min(threads, blocks), [&](int tid, int nth) {
            MklThreadScope serial_blas(1);
            Eigen::MatrixXd rec[9], Y(2 * nk, width), direct(len, 15);
            for (int b = tid; b < blocks; b += nth) {
                const int first = b * width, nb = std::min(width, nat - first);
                for (int m = 0; m < 9; ++m) {
                    for (int i = 0; i < nb; ++i)
                        for (int k = 0; k < nk; ++k) {
                            const auto& kv = rtrans[half[k]];
                            const double w = 2.0 * kexp[half[k]] * (m < 3 ? sd_rec_factor * kv[m] : kv[qa[m - 3]] * kv[qb[m - 3]]);
                            // sin(k x_i - k x_j) = cos_j sin_i - sin_j cos_i;  cos = cos_j cos_i + sin_j sin_i
                            Y(k, i) = w * (m < 3 ? X(first + i, nk + k) : X(first + i, k));
                            Y(nk + k, i) = w * (m < 3 ? -X(first + i, k) : X(first + i, nk + k));
                        }
                    rec[m].noalias() = X * Y.leftCols(nb);
                }
                for (int i = 0; i < nb; ++i) {
                    const int iat = first + i;
                    direct.setZero();
                    double *sd[3], *dd[6], *sq[6];
                    for (int k = 0; k < 3; ++k) sd[k] = &direct(0, k);
                    for (int k = 0; k < 6; ++k) { dd[k] = &direct(0, 3 + k); sq[k] = &direct(0, 9 + k); }
                    cellsum::multipoleMatrices(R, &xyz[3 * iat], alpha, cellsum::ErfcSeries::get().c, m_mp_mrad[iat], radius.data(), sd, dd, sq);
                    for (int k = 0; k < 3; ++k) {
                        m_mp_amat_sd[k].col(iat) = direct.col(k).head(nat) + rec[k].col(i);
                        m_mp_amat_sd[k](iat, iat) = 0.0;
                    }
                    for (int k = 0; k < 6; ++k) {
                        const bool diagonal = qa[k] == qb[k];
                        const auto r = rec[3 + k].col(i).array();
                        m_mp_amat_dd[qa[k]][qb[k]].col(iat) = direct.col(3 + k).head(nat).array() + r + (diagonal ? fac / 6.0 : 0.0);
                        if (!diagonal) m_mp_amat_dd[qb[k]][qa[k]].col(iat) = m_mp_amat_dd[qa[k]][qb[k]].col(iat);
                        m_mp_amat_sq[k].col(iat) = direct.col(9 + k).head(nat).array() + ((diagonal ? 1.0 : 2.0) * sq_rec_factor) * r - (diagonal ? fac / 9.0 : 0.0);
                    }
                }
            }
        });
    }
    // self terms (tblite): dipole -2/3 alpha^3/sqrt(pi) (x2 on the diagonal), quadrupole trace 4/9 alpha^3/sqrt(pi)
    // (the device copy adds them itself, k_mp_pbc_self)
    const double a3 = alpha * alpha * alpha / kSqrtPi;
    if (!built_device_only)
    for (int iat = 0; iat < nat; ++iat) {
        for (int k = 0; k < 3; ++k) m_mp_amat_dd[k][k](iat, iat) += 2.0 * (-2.0 / 3.0 * a3);
        const double rq = 4.0 / 9.0 * a3;
        m_mp_amat_sq[0](iat, iat) += rq; m_mp_amat_sq[2](iat, iat) += rq; m_mp_amat_sq[5](iat, iat) += rq;
    }
    };   // build(alpha)
    build(alpha);
    if (std::getenv("CURCUMA_PBC_MP_DEBUG")) {
        // alpha-independence probe per block: rebuild with 1.5 alpha, print the largest element change
        const auto sd0 = m_mp_amat_sd;
        const auto dd0 = m_mp_amat_dd;
        const auto sq0 = m_mp_amat_sq;
        build(1.5 * alpha);
        double dsd = 0, ddd = 0, dsq = 0, msd = 0, mdd = 0, msq = 0;
        for (int k = 0; k < 3; ++k) { dsd = std::max(dsd, (m_mp_amat_sd[k] - sd0[k]).cwiseAbs().maxCoeff()); msd = std::max(msd, sd0[k].cwiseAbs().maxCoeff()); }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { ddd = std::max(ddd, (m_mp_amat_dd[a][b] - dd0[a][b]).cwiseAbs().maxCoeff()); mdd = std::max(mdd, dd0[a][b].cwiseAbs().maxCoeff()); }
        for (int k = 0; k < 6; ++k) { dsq = std::max(dsq, (m_mp_amat_sq[k] - sq0[k]).cwiseAbs().maxCoeff()); msq = std::max(msq, sq0[k].cwiseAbs().maxCoeff()); }
        CurcumaLogger::result(fmt::format("MP_DEBUG alpha {:.4f} vs {:.4f}: max|dSD| {:.3e} (max {:.3e}), max|dDD| {:.3e} (max {:.3e}), max|dSQ| {:.3e} (max {:.3e})",
                                          alpha, 1.5 * alpha, dsd, msd, ddd, mdd, dsq, msq));
        build(alpha);
    }
    if (built_device_only) {   // R4: host copies empty until ensureHostMultipoleMatrices()
        for (int k = 0; k < 3; ++k) m_mp_amat_sd[k].resize(0, 0);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) m_mp_amat_dd[a][b].resize(0, 0);
        for (int k = 0; k < 6; ++k) m_mp_amat_sq[k].resize(0, 0);
    }
    m_mp_amat_deferred = built_device_only;
}

void XTB::setupMultipolePeriodic(bool ao_ints_on_device)
{
    using namespace curcuma::xtb::gfn2_params;
    const int nat = m_atomcount;
    const int nao = m_basis.nao;
    const int nsh = m_basis.nsh;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, pbcIntegralCutoffBohr());
    std::vector<CGTO::Shell> shells(nsh);
    for (int ish = 0; ish < nsh; ++ish) shells[ish] = as_cgto_shell(m_basis.cgto[ish]);
    using mpclk = std::chrono::steady_clock;   // G2 profile (verbosity 3 setup table), no numerical effect
    auto mpms = [](mpclk::time_point a, mpclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    const auto tmp0 = mpclk::now();

    // 1 + 2: AO dipole and raw quadrupole integrals, per image shifted to the image position of the column atom
    // (origin at atom(nu) + T), summed over the images; the traceless transform is linear and applied at the end.
    // G1b (Nov 2026): with ao_ints_on_device the device built them (k_multipole_ints_pbc); the host copies stay
    // empty until ensureHostMultipoleIntegrals() rebuilds them here.
    if (ao_ints_on_device) {
        for (int k = 0; k < 3; ++k) m_dp_int[k].resize(0, 0);
        for (int k = 0; k < 6; ++k) m_qp_int[k].resize(0, 0);
    }
    for (int k = 0; k < 3 && !ao_ints_on_device; ++k) m_dp_int[k] = Eigen::MatrixXd::Zero(nao, nao);
    if (!ao_ints_on_device) {
    std::array<Eigen::MatrixXd, 6> qraw;
    for (int k = 0; k < 6; ++k) qraw[k] = Eigen::MatrixXd::Zero(nao, nao);

    const int mp_threads = effectiveIntraThreads(nsh);
    parallelStripes(mp_threads, [&](int tid, int nth) {
    for (int ish_a = tid; ish_a < nsh; ish_a += nth) {
        const int ang_a = m_basis.ang_sh[ish_a];
        const int iat = m_basis.sh2at[ish_a];
        const int ia0 = m_basis.iao_sh[ish_a];
        const int nca = m_basis.nao_sh[ish_a];
        const CGTO::Shell& sh_a = shells[ish_a];
        const double* xi = &xyz[3 * iat];
        for (int ish_b = 0; ish_b < nsh; ++ish_b) {
            const int ang_b = m_basis.ang_sh[ish_b];
            const int jat = m_basis.sh2at[ish_b];
            const int jb0 = m_basis.iao_sh[ish_b];
            const int ncb = m_basis.nao_sh[ish_b];
            const CGTO::Shell& sh_b = shells[ish_b];
            const bool dpair = (ang_a >= 2 || ang_b >= 2);

            auto addBlock = [&](const double* xj) {
                double bS[9], bD[27], bQ[54];
                double Db[5 * 5 * 3], Qb[5 * 5 * 6], Sb[6 * 6];
                if (!dpair) {
                    MI::cgto_multipole_block(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], bS, bD, bQ);
                } else {
                    sphericalMultipoleBlock(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], Db, Qb, 5);
                    sphericalOverlapBlock(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], Sb, 6);
                }
                const double Rx = xj[0], Ry = xj[1], Rz = xj[2];
                for (int ia = 0; ia < nca; ++ia) {
                    const int mu = ia0 + ia;
                    for (int jb = 0; jb < ncb; ++jb) {
                        const int nu = jb0 + jb;
                        double Smn, dx, dy, dz, q[6];
                        if (!dpair) {
                            const int c = ia * ncb + jb;
                            Smn = bS[c]; dx = bD[c * 3]; dy = bD[c * 3 + 1]; dz = bD[c * 3 + 2];
                            for (int k = 0; k < 6; ++k) q[k] = bQ[c * 6 + k];
                        } else {
                            const int o = ia * 5 + jb;
                            Smn = Sb[ia * 6 + jb]; dx = Db[o * 3]; dy = Db[o * 3 + 1]; dz = Db[o * 3 + 2];
                            for (int k = 0; k < 6; ++k) q[k] = Qb[o * 6 + k];
                        }
                        m_dp_int[0](mu, nu) += dx - Rx * Smn;
                        m_dp_int[1](mu, nu) += dy - Ry * Smn;
                        m_dp_int[2](mu, nu) += dz - Rz * Smn;
                        qraw[0](mu, nu) += q[0] - 2 * Rx * dx + Rx * Rx * Smn;
                        qraw[1](mu, nu) += q[1] - Rx * dy - Ry * dx + Rx * Ry * Smn;
                        qraw[2](mu, nu) += q[2] - 2 * Ry * dy + Ry * Ry * Smn;
                        qraw[3](mu, nu) += q[3] - Rx * dz - Rz * dx + Rx * Rz * Smn;
                        qraw[4](mu, nu) += q[4] - Ry * dz - Rz * dy + Ry * Rz * Smn;
                        qraw[5](mu, nu) += q[5] - 2 * Rz * dz + Rz * Rz * Smn;
                    }
                }
            };
            if (iat == jat) addBlock(&xyz[3 * jat]);   // T = 0 on-atom block
            PBCUtils::forEachImage(images, xi, &xyz[3 * jat], iat == jat,
                [&](double dx, double dy, double dz, double) {
                    const double xj_img[3] = { xi[0] - dx, xi[1] - dy, xi[2] - dz };
                    addBlock(xj_img);
                });
        }
    }
    });
    for (int k = 0; k < 6; ++k) m_qp_int[k] = Eigen::MatrixXd::Zero(nao, nao);
    for (int mu = 0; mu < nao; ++mu)
        for (int nu = 0; nu < nao; ++nu) {
            const double qxx = qraw[0](mu, nu), qxy = qraw[1](mu, nu), qyy = qraw[2](mu, nu);
            const double qxz = qraw[3](mu, nu), qyz = qraw[4](mu, nu), qzz = qraw[5](mu, nu);
            const double tr = 0.5 * (qxx + qyy + qzz);
            m_qp_int[0](mu, nu) = 1.5 * qxx - tr;
            m_qp_int[1](mu, nu) = 1.5 * qxy;
            m_qp_int[2](mu, nu) = 1.5 * qyy - tr;
            m_qp_int[3](mu, nu) = 1.5 * qxz;
            m_qp_int[4](mu, nu) = 1.5 * qyz;
            m_qp_int[5](mu, nu) = 1.5 * qzz - tr;
        }

    }   // !ao_ints_on_device
    const auto tmp_ao = mpclk::now();
    // 3 + 4: periodic GFN2 CN (the same double-exponential CN as the self-energies) and the damping radii
    const Vector cn = computeCoordinationNumbers();
    m_mp_mrad.resize(nat);
    m_mp_dkernel.resize(nat);
    m_mp_qkernel.resize(nat);
    for (int i = 0; i < nat; ++i) {
        const int z = m_atoms[i];
        const double vcn = p_vcn[z - 1];
        const double rad = p_rad[z - 1];
        const double arg = cn(i) - vcn - mp_shift;
        const double t1 = std::exp(-mp_kexp * arg);
        const double t2 = (mp_rmax - rad) / (1.0 + t1);
        m_mp_mrad[i] = rad + t2;
        m_mp_dkernel[i] = p_dkernel[z - 1];
        m_mp_qkernel[i] = p_qkernel[z - 1];
    }
    const auto tmp_cn = mpclk::now();
    // 5: interaction matrices by Ewald summation (R4: device only when the resident periodic loop consumes them)
    buildMultipoleInteractionMatricesPeriodic(!m_pbc_mp_device_only);
    m_mp_t_d_block = m_mp_t_shift = 0.0;
    m_mp_t_ao_ints = mpms(tmp0, tmp_ao);
    m_mp_t_cn_mrad = mpms(tmp_ao, tmp_cn);
    m_mp_t_amat = mpms(tmp_cn, mpclk::now());
    m_mp_initialized = true;
    ++m_mp_version;
}

/* ------------------------------------------------------------------ *
 *  P3: nuclear gradient with a cell (Eh/Bohr into m_gradient)          *
 *  Sections as in calculateGradient() (xtb_gradient.cpp), each over    *
 *  the lattice images; a self image (i, i, T != 0) has no Cartesian    *
 *  derivative but contributes to dE/dCN (H0 of the self-image block).  *
 * ------------------------------------------------------------------ */
void XTB::addHalogenBondGradientPeriodic(Matrix& gradient, Eigen::Matrix3d* virial) const
{
    // P4: every pair of (gradient(p) += G, gradient(q) -= G) along d = x_p - x_q adds -G (x) d to the virial
    auto vir = [&](double gx, double gy, double gz, const double d[3]) {
        if (!virial) return;
        const double G[3] = { gx, gy, gz };
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) (*virial)(a, b) -= G[a] * d[b];
    };
    if (m_method != MethodType::GFN1) return;
    const int nat = m_atomcount;
    if (nat < 2 || gradient.rows() != nat || gradient.cols() != 3) return;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcHalogenCutoffBohr);
    constexpr double xb_alp = 6.0, xb_lj2 = 6.0;

    for (int x = 0; x < nat; ++x) {
        const int zx = m_atoms[x];
        if (!xb_is_halogen(zx)) continue;
        const double cc = gfn1_params::halogen_bond[zx - 1];
        if (cc == 0.0) continue;
        double best = std::numeric_limits<double>::max();
        double dxb[3] = { 0.0, 0.0, 0.0 };
        int b = -1;
        for (int m = 0; m < nat; ++m) {
            PBCUtils::forEachImage(images, &xyz[3 * x], &xyz[3 * m], m == x,
                [&](double dx, double dy, double dz, double r2) {
                    if (r2 < best) { best = r2; dxb[0] = -dx; dxb[1] = -dy; dxb[2] = -dz; b = m; }
                });
        }
        if (b < 0) continue;
        const double d2bx = best;
        const double rbx = std::sqrt(d2bx) + 1.0e-18;
        const double damping = gfn1_params::halogen_damping;
        for (int a = 0; a < nat; ++a) {
            if (!xb_is_acceptor(m_atoms[a])) continue;
            const double r0ax = gfn1_params::halogen_radscale * (atomic_rad_au(zx) + atomic_rad_au(m_atoms[a]));
            PBCUtils::forEachImage(images, &xyz[3 * x], &xyz[3 * a], false,
                [&](double dx, double dy, double dz, double d2ax) {
                    const double dxa[3] = { -dx, -dy, -dz };
                    const double dba[3] = { dxa[0] - dxb[0], dxa[1] - dxb[1], dxa[2] - dxb[2] };
                    const double d2ab = dba[0]*dba[0] + dba[1]*dba[1] + dba[2]*dba[2];
                    const double rax = std::sqrt(d2ax) + 1.0e-18;
                    const double xy = std::sqrt(d2bx * d2ax);
                    const double term = (d2bx + d2ax - d2ab) / xy;
                    const double aterm = std::pow(0.5 - 0.25 * term, xb_alp);
                    const double t14 = std::pow(r0ax / rax, xb_lj2);
                    const double numerator = t14 * t14 - damping * t14;
                    const double denominator = 1.0 + t14 * t14;
                    const double termlj = numerator / denominator;
                    double dtermlj = 2.0 * xb_lj2 * numerator * t14 * t14 / (rax * denominator * denominator);
                    dtermlj += xb_lj2 * t14 * (damping - 2.0 * t14) / (rax * denominator);
                    dtermlj *= aterm * cc / rax;
                    for (int k = 0; k < 3; ++k) { gradient(a, k) += dtermlj * dxa[k]; gradient(x, k) -= dtermlj * dxa[k]; }
                    vir(dtermlj * dxa[0], dtermlj * dxa[1], dtermlj * dxa[2], dxa);
                    double prefactor = -0.25 * xb_alp * std::pow(0.5 - 0.25 * term, xb_alp - 1.0);
                    prefactor *= cc * termlj;
                    double dcosterm = (2.0 / rbx - term / rax) * prefactor / rax;
                    for (int k = 0; k < 3; ++k) { gradient(a, k) += dcosterm * dxa[k]; gradient(x, k) -= dcosterm * dxa[k]; }
                    vir(dcosterm * dxa[0], dcosterm * dxa[1], dcosterm * dxa[2], dxa);
                    dcosterm = (2.0 / rax - term / rbx) * prefactor / rbx;
                    for (int k = 0; k < 3; ++k) { gradient(b, k) += dcosterm * dxb[k]; gradient(x, k) -= dcosterm * dxb[k]; }
                    vir(dcosterm * dxb[0], dcosterm * dxb[1], dcosterm * dxb[2], dxb);
                    const double t13 = 2.0 * prefactor / xy;
                    for (int k = 0; k < 3; ++k) { gradient(a, k) -= t13 * dba[k]; gradient(b, k) += t13 * dba[k]; }
                    vir(-t13 * dba[0], -t13 * dba[1], -t13 * dba[2], dba);
                });
        }
    }
}

// Port of tblite get_multipole_gradient_3d / get_damat_sdq_{dir,rec}_3d with the P2b reciprocal factors
// (charge-dipole 1, charge-quadrupole -1/3). vec = x_j - x_i + T (tblite gradient convention), gradient(i) += dG,
// gradient(j) -= dG; dE/d(mrad) into dEdcn through dmrad/dCN as in section 5 of calculateGradient().
void XTB::addMultipoleGradientPeriodic(Matrix& gradient, Vector& dEdcn, Eigen::Matrix3d* virial) const
{
    using namespace curcuma::xtb::gfn2_params;
    const int nat = m_atomcount;
    if (!m_mp_initialized || m_mp_pbc_alpha <= 0.0) return;
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    const double vol = m_cell_bohr.L[0] * m_cell_bohr.L[1] * m_cell_bohr.L[2];
    const double alp = m_mp_pbc_alpha, alp2 = alp * alp;
    const double fac = 4.0 * M_PI / vol;
    const double eps_r = kTbliteEps;
    const double sd_f = m_pbc_mp_tblite_factors ? 2.0 : 1.0, sq_f = m_pbc_mp_tblite_factors ? 1.0 : -1.0 / 3.0;   // PARAM only
    const auto& q = m_wfn.q_at;
    const auto& dp = m_wfn.dp_at;
    const auto& qp = m_wfn.qp_at;

    std::vector<double> kexp(m_mp_pbc_rtrans.size());
    for (size_t t = 0; t < m_mp_pbc_rtrans.size(); ++t) {
        const auto& k = m_mp_pbc_rtrans[t];
        const double g2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
        kexp[t] = (g2 < eps_r) ? 0.0 : fac * std::exp(-0.25 * g2 / alp2) / g2;
    }

    Vector dEdr_mp = Vector::Zero(nat);
    // G5a (Nov 2026): the pair loop on the CUDA device when the periodic device SCF is on (fixed-point sums,
    // order independent); on any failure the host blocks below run.
    bool mpg_device = false;
    if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("mpgrad")) {
        std::vector<double> qv(nat), dpv(3 * nat), qpv(6 * nat);
        for (int i = 0; i < nat; ++i) {
            qv[i] = q(i);
            for (int k = 0; k < 3; ++k) dpv[3 * i + k] = dp(k, i);
            for (int k = 0; k < 6; ++k) qpv[6 * i + k] = qp(k, i);
        }
        std::vector<double> dt(3 * m_mp_pbc_dtrans.size()), rt(3 * m_mp_pbc_rtrans.size());
        for (size_t t = 0; t < m_mp_pbc_dtrans.size(); ++t)
            for (int k = 0; k < 3; ++k) dt[3 * t + k] = m_mp_pbc_dtrans[t][k];
        for (size_t t = 0; t < m_mp_pbc_rtrans.size(); ++t)
            for (int k = 0; k < 3; ++k) rt[3 * t + k] = m_mp_pbc_rtrans[t][k];
        std::vector<double> g3(3 * nat), der(nat), vir9(9);
        mpg_device = !pbcGpuStageInjectFail("mpgrad") && m_gpu_scf->multipoleGradientPeriodic(nat, xyz.data(), m_mp_mrad.data(), qv.data(), dpv.data(),
            qpv.data(), m_cell_bohr.L, static_cast<int>(m_mp_pbc_dtrans.size()), dt.data(),
            static_cast<int>(m_mp_pbc_rtrans.size()), rt.data(), kexp.data(), alp, fac, sd_f, sq_f, mp_dmp3, mp_dmp5,
            virial != nullptr, g3.data(), der.data(), vir9.data());
        if (!mpg_device) pbcGpuStageFallback("mpgrad", m_gpu_scf->lastError());
        if (mpg_device) {
            for (int i = 0; i < nat; ++i) {
                for (int k = 0; k < 3; ++k) gradient(i, k) += g3[3 * i + k];
                dEdr_mp(i) += der[i];
            }
            if (virial)
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) (*virial)(a, b) += vir9[3 * a + b];
        }
    }
    if (!mpg_device) {
        // Claude Generated (Dec 2026). Direct part: cell_sums.h. Reciprocal part, with v = x_j - x_i, a = k.mu, t = k.theta.k:
        //   E = 1/2 sum_ij sum_k w [ f_sd sin(k v) (a_i q_j - q_i a_j) + cos(k v) a_i a_j + f_sq cos(k v) (q_i t_j + t_i q_j) ]
        // which the sums over the atoms Q = sum q exp(i k x), D = sum a exp(i k x), T = sum t exp(i k x) take apart. The terms i = j are the
        // self terms with their weight 1/2. Strain: k_a -> k_a - eps_ba k_b, w -> w [1 - tr eps + k_a k_b eps_ab (2/k^2 + 1/(2 alpha^2))],
        // k.x fixed; the constant fac/6 of the dipoles goes with 1/V.
        const int threads = effectiveIntraThreads(nat);
        std::vector<int> half;
        for (size_t t = 0; t < m_mp_pbc_rtrans.size(); ++t) {
            const auto& k = m_mp_pbc_rtrans[t];
            const double lead = k[0] != 0.0 ? k[0] : (k[1] != 0.0 ? k[1] : k[2]);
            if (kexp[t] != 0.0 && lead > 0.0) half.push_back(static_cast<int>(t));
        }
        const int nk = static_cast<int>(half.size());
        Matrix cosine(nk, nat), sine(nk, nat);
        std::vector<std::array<double, 6>> factor(nk);   // Q, D, T, real and imaginary part
        std::vector<Eigen::Matrix3d> strain(virial ? nk : 0);
        parallelStripes(threads, [&](int tid, int nth) {
            for (int n = tid; n < nk; n += nth) {
                const auto& kv = m_mp_pbc_rtrans[half[n]];
                std::array<double, 6> F {};
                double M[3][2] = {}, H[3][2] = {};   // sums of mu and of theta.k
                for (int i = 0; i < nat; ++i) {
                    const double phase = kv[0] * xyz[3 * i] + kv[1] * xyz[3 * i + 1] + kv[2] * xyz[3 * i + 2];
                    const double c = std::cos(phase), s = std::sin(phase);
                    cosine(n, i) = c;
                    sine(n, i) = s;
                    const double tk[3] = { qp(0, i) * kv[0] + qp(1, i) * kv[1] + qp(3, i) * kv[2], qp(1, i) * kv[0] + qp(2, i) * kv[1] + qp(4, i) * kv[2],
                        qp(3, i) * kv[0] + qp(4, i) * kv[1] + qp(5, i) * kv[2] };
                    const double a = kv[0] * dp(0, i) + kv[1] * dp(1, i) + kv[2] * dp(2, i), t = kv[0] * tk[0] + kv[1] * tk[1] + kv[2] * tk[2];
                    F[0] += q(i) * c; F[1] += q(i) * s; F[2] += a * c; F[3] += a * s; F[4] += t * c; F[5] += t * s;
                    for (int x = 0; x < 3; ++x) { M[x][0] += dp(x, i) * c; M[x][1] += dp(x, i) * s; H[x][0] += tk[x] * c; H[x][1] += tk[x] * s; }
                }
                factor[n] = F;
                if (!virial) continue;
                const double w = 2.0 * kexp[half[n]], g2 = kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2], X = 2.0 / g2 + 0.5 / alp2;
                const double sdk = sd_f * (F[2] * F[1] - F[3] * F[0]), ddk = 0.5 * (F[2] * F[2] + F[3] * F[3]), sqk = sq_f * (F[0] * F[4] + F[1] * F[5]);
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        strain[n](a, b) = w * ((kv[a] * kv[b] * X - (a == b ? 1.0 : 0.0)) * (sdk + ddk + sqk)
                            - kv[b] * (sd_f * (M[a][0] * F[1] - M[a][1] * F[0]) + M[a][0] * F[2] + M[a][1] * F[3] + 2.0 * sq_f * (F[0] * H[a][0] + F[1] * H[a][1])));
            }
        });
        cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, 1.0);
        R.trans = m_mp_pbc_dtrans;
        R.cutoff2 = std::numeric_limits<double>::max();
        const std::vector<double> radius = paddedValues(nat, [&](int i) { return m_mp_mrad[i]; }), charge = paddedValues(nat, [&](int i) { return q(i); });
        std::vector<double> moment[9];
        cellsum::Moments M { charge.data(), {}, {} };
        for (int k = 0; k < 9; ++k) moment[k] = paddedValues(nat, [&](int i) { return k < 3 ? dp(k, i) : qp(k - 3, i); });
        for (int k = 0; k < 3; ++k) M.d[k] = moment[k].data();
        for (int k = 0; k < 6; ++k) M.t[k] = moment[3 + k].data();
        RowResults rows(nat);
        forRows([&](const std::function<void(int, int)>& w) { parallelStripes(threads, w); }, rows, [&](int i, double* g, double* w) {
            for (int n = 0; n < nk; ++n) {
                const auto& kv = m_mp_pbc_rtrans[half[n]];
                const auto& F = factor[n];
                const double c = cosine(n, i), s = sine(n, i);
                const double a = kv[0] * dp(0, i) + kv[1] * dp(1, i) + kv[2] * dp(2, i);
                const double t = kv[0] * kv[0] * qp(0, i) + kv[1] * kv[1] * qp(2, i) + kv[2] * kv[2] * qp(5, i)
                    + 2.0 * (kv[0] * kv[1] * qp(1, i) + kv[0] * kv[2] * qp(3, i) + kv[1] * kv[2] * qp(4, i));
                const double f = 2.0 * kexp[half[n]] * (sd_f * (q(i) * (F[2] * c + F[3] * s) - a * (F[0] * c + F[1] * s)) + a * (F[3] * c - F[2] * s)
                    + sq_f * (q(i) * (F[5] * c - F[4] * s) + t * (F[1] * c - F[0] * s)));
                for (int x = 0; x < 3; ++x) g[x] += f * kv[x];
            }
            return cellsum::multipoleGradient(R, &xyz[3 * i], i, alp, cellsum::ErfcSeries::get().c, radius.data(), M, g, w);
        });
        rows.addGradient(gradient);
        for (int i = 0; i < nat; ++i) dEdr_mp(i) += rows.e[i];
        if (virial) {
            rows.addVirial(*virial);
            for (const Eigen::Matrix3d& e : strain) *virial -= e;
            Eigen::Vector3d dipole = Eigen::Vector3d::Zero();
            for (int i = 0; i < nat; ++i) dipole += Eigen::Vector3d(dp(0, i), dp(1, i), dp(2, i));
            virial->diagonal().array() += 0.5 * (fac / 6.0) * dipole.squaredNorm();
        }
    }
    const Vector cn = computeCoordinationNumbers();
    for (int i = 0; i < nat; ++i) {
        const int zi = m_atoms[i];
        const double rad = p_rad[zi - 1], vcn = p_vcn[zi - 1];
        const double arg = cn(i) - vcn - mp_shift;
        const double t1 = std::exp(-mp_kexp * arg);
        const double t2 = (mp_rmax - rad) / (1.0 + t1);
        const double dmrdcn = -t2 * mp_kexp * t1 / (1.0 + t1);
        dEdcn(i) += dEdr_mp(i) * dmrdcn;
    }
}

void XTB::calculateGradientPeriodic()
{
    ensureHostGamma(__func__);   // G1b: the periodic gradient reads gamma, P and W, not the host S/H0/L
    const int nat = m_atomcount;
    const int nsh = m_basis.nsh;
    const int nao = m_basis.nao;
    m_gradient = Matrix::Zero(nat, 3);
    const std::vector<double> xyz = geometryBohr(m_geometry, nat);
    // P4: atomic virial Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates; every image term contributes
    // -(dE/dd_a) d_b with its pair vector d (self images included: |T| scales with the cell), Ewald terms their
    // own strain derivatives. Symmetrised at the end.
    const bool want_vir = m_want_virial;
    Eigen::Matrix3d Xi = Eigen::Matrix3d::Zero();
    m_virial_valid = false;
    auto virPair = [&](Eigen::Matrix3d& X, double gx, double gy, double gz, double dx, double dy, double dz) {
        const double G[3] = { gx, gy, gz }, d[3] = { dx, dy, dz };
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) X(a, b) -= G[a] * d[b];
    };

    using gclk = std::chrono::steady_clock;   // G2 profile (verbosity 3), no numerical effect
    const auto tg0 = gclk::now();
    // energy-weighted density W (as calculateGradient)
    const int nocc_orbs = static_cast<int>(std::round(m_wfn.nocc / 2.0));
    Matrix W;
    // H1 (Nov 2026): with the resident periodic wavefunction the H0/Pulay section runs on the CUDA device and builds W
    // there (never downloaded); W is then formed on the host only if that call fails (buildW below).
    int h0_ncol = 0;
    Eigen::VectorXd h0_we;
    const bool h0_device_try = m_gpu_scf && m_pbc_device_scf && m_pbc_dev_wfn && !pbcGpuStageOnHost("h0grad")
        && m_gpu_scf->periodicStageOnDevice("h0grad")   // ROCm A3: a backend without the stage skips it uncounted
        && !(m_wfn.W_valid && m_wfn.W.rows() == nao && m_wfn.W.cols() == nao)
        && m_wfn.focc.size() == nao && (m_wfn_on_device || m_wfn.C.cols() == nao);
    if (h0_device_try) {
        for (int i = 0; i < nao; ++i)
            if (m_wfn.focc(i) > 1.0e-12) h0_ncol = i + 1;
        h0_we = (m_wfn.focc.head(h0_ncol).array() * m_wfn.eps.head(h0_ncol).array()).matrix();
    }
    Vector p_diagonal;   // of P, when P and C stay on the device
    if (m_wfn_on_device && !(h0_device_try && h0_ncol > 0 && m_gpu_scf->densityDiagonal(p_diagonal))) {
        p_diagonal.resize(0);
        ensureHostWavefunction();
    }
    auto buildW = [&]() {
    ensureHostWavefunction();
    if (m_wfn.W_valid && m_wfn.W.rows() == nao && m_wfn.W.cols() == nao) {
        W = m_wfn.W;
    } else if (splitWeightedDensity(W)) {   // xtb_eigen_split.cpp
    } else if (m_wfn.focc.size() == nao && m_wfn.C.cols() == nao) {
        int ncol = 0;
        for (int i = 0; i < nao; ++i)
            if (m_wfn.focc(i) > 1.0e-12) ncol = i + 1;
        const Eigen::VectorXd we = (m_wfn.focc.head(ncol).array() * m_wfn.eps.head(ncol).array()).matrix();
        // G5b (Nov 2026): the GEMM on the CUDA device from its resident eigenvectors (same C as m_wfn.C) when the
        // periodic device SCF ran; host GEMM on any failure or with CURCUMA_PBC_GPU_HOST=wmat.
        bool w_device = false;
        if (m_gpu_scf && m_pbc_device_scf && m_pbc_dev_wfn && ncol > 0 && (!pbcGpuStageOnHost("wmat") || !m_gpu_scf->orbitalsAreEigenvectors())) {
            Eigen::MatrixXd Wcm(nao, nao);
            w_device = !pbcGpuStageInjectFail("wmat") && m_gpu_scf->energyWeightedDensity(we.data(), ncol, nao, Wcm.data());
            if (!w_device) pbcGpuStageFallback("wmat", m_gpu_scf->lastError());
            if (w_device) W = Wcm;   // element (i, j) kept (Matrix is row-major)
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic gradient: W on the {}", w_device ? "device" : "host (device call failed)");
        }
        if (!w_device && m_gpu_scf && m_pbc_dev_wfn && !m_gpu_scf->orbitalsAreEigenvectors())
            throw std::runtime_error("periodic gradient: the energy-weighted density of rotated orbitals could not be formed on the GPU");
        if (!w_device) {
            const auto Cocc = m_wfn.C.leftCols(ncol);
            // CPU stage 2 (Nov 2026): the GEMM in fixed row blocks (count from nao only), one serial BLAS call per
            // block on the stripe pool; the blocking does not depend on the thread count.
            const Matrix Cw = Cocc * we.asDiagonal();
            W.resize(nao, nao);
            const int nbw = std::max(1, std::min(32, nao / 64));
            parallelStripes(std::min(nbw, effectiveIntraThreads(nat)), [&](int tid, int nth) {
                MklThreadScope serial_blas(1);
                for (int b = tid; b < nbw; b += nth) {
                    const int r0 = static_cast<int>((static_cast<long long>(nao) * b) / nbw);
                    const int r1 = static_cast<int>((static_cast<long long>(nao) * (b + 1)) / nbw);
                    W.middleRows(r0, r1 - r0).noalias() = Cw.middleRows(r0, r1 - r0) * Cocc.transpose();
                }
            });
        }
    } else {
        const auto Cocc = m_wfn.C.leftCols(nocc_orbs);
        const Eigen::VectorXd w2 = 2.0 * m_wfn.eps.head(nocc_orbs);
        W = (Cocc * w2.asDiagonal()) * Cocc.transpose();
    }
    };
    // P and W by atom pairs as in calculateGradient() (Claude Generated, Dec 2026)
    const bool pairs = !h0_device_try && m_pair_blocks.valid && m_pair_blocks.cell && (m_mp_initialized || !m_pair_blocks.integrals)
        && !(m_method == MethodType::GFN2 && m_mp_grad_off);
    if (!pairs) completeDensity();
    if (!(h0_device_try && h0_ncol > 0) && !(pairs && splitWeightedPairs())) buildW();
    if (pairs && W.size() > 0) gatherPairBlocks(W, &PairBlocks::Column::w);
    if (pairs && !m_density_pairs) gatherPairBlocks(m_wfn.P, &PairBlocks::Column::p);
    Vector se;
    getSelfEnergies(m_coordination_numbers, se);
    std::vector<bool> valence(nsh, false);
    if (m_method == MethodType::GFN1) {
        for (int iat = 0; iat < nat; ++iat) {
            bool ang_seen[3] = { false, false, false };
            for (int ish = 0; ish < m_basis.nsh_at[iat]; ++ish) {
                const int sh = m_basis.ish_at[iat] + ish;
                const int l = m_basis.ang_sh[sh];
                if (!ang_seen[l]) { valence[sh] = true; ang_seen[l] = true; }
            }
        }
    }
    std::vector<int> sh_z(nsh);
    for (int s = 0; s < nsh; ++s) sh_z[s] = m_basis.z[m_basis.sh2at[s]];
    std::vector<CGTO::Shell> shells(nsh);
    for (int ish = 0; ish < nsh; ++ish) shells[ish] = as_cgto_shell(m_basis.cgto[ish]);

    const auto tg_w = gclk::now();
    // 1. repulsion over images (j < i; self images have no derivative)
    {
        const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcRepulsionCutoffBohr);
        const bool g1m = (m_method == MethodType::GFN1);
        const double kexp = g1m ? gfn1_params::rep_kexp : gfn2_params::rep_kexp;
        const double rexp = g1m ? gfn1_params::rep_rexp : gfn2_params::rep_rexp;
        // G5d (Nov 2026): the pair loop on the CUDA device (host loop on failure or CURCUMA_PBC_GPU_HOST=rep)
        bool rep_device = false;
        if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("rep")) {
            const PbcRepulsionArrays ra = pbcRepulsionArrays(m_atoms, g1m, images);
            std::vector<double> g(3 * nat, 0.0), v9(9, 0.0);
            rep_device = !pbcGpuStageInjectFail("rep") && m_gpu_scf->repulsionPeriodic(nat, xyz.data(), ra.alpha.data(), ra.zeff.data(),
                ra.light.data(), kexp, g1m ? kexp : gfn2_params::rep_kexp_light, rexp, m_cell_bohr.L,
                static_cast<int>(images.trans.size()), ra.trans.data(), images.cutoff2, true, want_vir, nullptr,
                g.data(), v9.data());
            if (!rep_device) pbcGpuStageFallback("rep", m_gpu_scf->lastError());
            if (rep_device) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) m_gradient(i, k) += g[3 * i + k];
                if (want_vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) Xi(a, b) += v9[3 * a + b];
            }
        }
        if (!rep_device) {
    const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, kPbcRepulsionCutoffBohr);
    static_assert(gfn1_params::rep_rexp == 1.0 && gfn2_params::rep_rexp == 1.0 && gfn1_params::rep_kexp == 1.5 && gfn2_params::rep_kexp == 1.5
        && gfn1_params::rep_kexp_light == 1.5 && gfn2_params::rep_kexp_light == 1.0, "exponents of cellsum::repulsion()");
    const std::vector<double> zeff = paddedValues(nat, [&](int i) { return g1m ? gfn1_params::rep_zeff[m_atoms[i] - 1] : gfn2_params::rep_zeff[m_atoms[i] - 1]; });
    const std::vector<double> root = paddedValues(nat, [&](int i) { return std::sqrt(g1m ? gfn1_params::rep_alpha[m_atoms[i] - 1] : gfn2_params::rep_alpha[m_atoms[i] - 1]); });
    const std::vector<double> light = paddedValues(nat, [&](int i) { return !g1m && m_atoms[i] <= 2 ? 1.0 : 0.0; });
    RowResults rows(nat);
    forRows([&](const std::function<void(int, int)>& w) { parallelStripes(effectiveIntraThreads(nat), w); }, rows, [&](int i, double* g, double* w) {
        return cellsum::repulsion(R, &xyz[3 * i], zeff[i], root[i], light[i], zeff.data(), root.data(), light.data(), g, w);
    });
        rows.addGradient(m_gradient);
        if (want_vir) rows.addVirial(Xi);
        }
    }
    // 1b. halogen bond
    addHalogenBondGradientPeriodic(m_gradient, want_vir ? &Xi : nullptr);

    const auto tg_rep = gclk::now();
    // 2a. on-site CN term
    Vector dEdcn = Vector::Zero(nat);
    std::vector<const double*> on_atom(pairs ? nat : 0);   // block (i, i) of P, the last one of its column
    for (int i = 0; pairs && i < nat; ++i) {
        std::size_t first = 0;
        for (const int a : m_pair_blocks.columns[i].atom) if (a != i) first += static_cast<std::size_t>(m_pair_blocks.n_ao[a]) * m_pair_blocks.n_ao[i];
        on_atom[i] = m_pair_blocks.columns[i].p.data() + first;
    }
    for (int ish = 0; ish < nsh; ++ish) {
        const int iat = m_basis.sh2at[ish];
        for (int ia = 0; ia < m_basis.nao_sh[ish]; ++ia) {
            const int mu = m_basis.iao_sh[ish] + ia, k = pairs ? mu - m_pair_blocks.first_ao[iat] : 0;
            dEdcn(iat) += (-m_h0.kcn[ish]) * (pairs ? on_atom[iat][k * (m_pair_blocks.n_ao[iat] + 1)] : p_diagonal.size() == nao ? p_diagonal(mu) : m_wfn.P(mu, mu));
        }
    }

    // 2b. H0 / Pulay over images: pairs iat < jat (all images) and iat == jat (T != 0, dE/dCN only)
    {
        const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, pbcIntegralCutoffBohr());
        const bool do_mp = (m_method == MethodType::GFN2 && m_mp_initialized && !m_mp_grad_off);
        // H1 (Nov 2026): the pair loop on the CUDA device (kernel k_grad_h0_pulay_pbc); host loop on any failure or
        // with CURCUMA_PBC_GPU_HOST=h0grad.
        bool h0_device = false;
        if (h0_device_try && h0_ncol > 0) {
            std::vector<double> tr(3 * images.trans.size()), v_ao(nao), v_dp, v_qp;
            for (size_t t = 0; t < images.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
            for (int ish = 0; ish < nsh; ++ish)
                for (int ia = 0; ia < m_basis.nao_sh[ish]; ++ia)
                    v_ao[m_basis.iao_sh[ish] + ia] = m_pot.v_sh(ish) + m_pot.v_at(m_basis.sh2at[ish]);
            if (do_mp) {
                v_dp.resize(3 * nat); v_qp.resize(6 * nat);
                for (int i = 0; i < nat; ++i) {
                    for (int k = 0; k < 3; ++k) v_dp[3 * i + k] = m_pot.v_dp(k, i);
                    for (int k = 0; k < 6; ++k) v_qp[6 * i + k] = m_pot.v_qp(k, i);
                }
            }
            std::vector<double> g(3 * nat, 0.0), de(nat, 0.0), v9(9, 0.0);
            h0_device = !pbcGpuStageInjectFail("h0grad") && m_gpu_scf->h0PulayGradientPeriodic(nat, xyz.data(), se.data(), v_ao.data(),
                do_mp ? v_dp.data() : nullptr, do_mp ? v_qp.data() : nullptr, h0_we.data(), h0_ncol, m_cell_bohr.L,
                static_cast<int>(images.trans.size()), tr.data(), images.cutoff2, do_mp, want_vir, g.data(), de.data(),
                v9.data());
            if (!h0_device) pbcGpuStageFallback("h0grad", m_gpu_scf->lastError());
            if (h0_device) {
                for (int i = 0; i < nat; ++i) {
                    for (int k = 0; k < 3; ++k) m_gradient(i, k) += g[3 * i + k];
                    dEdcn(i) += de[i];
                }
                if (want_vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) Xi(a, b) += v9[3 * a + b];
            } else {
                buildW();
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic H0/Pulay gradient on the {}", h0_device ? "device" : "host (device call failed)");
        }
        if (pairs) addPairBlockGradientCell(se, do_mp, dEdcn, want_vir ? &Xi : nullptr);
        else if (!h0_device) {
        const int grad_threads = effectiveIntraThreads(nat);
        std::vector<Matrix> grad_parts(grad_threads, Matrix::Zero(nat, 3));
        std::vector<Vector> dEdcn_parts(grad_threads, Vector::Zero(nat));
        std::vector<Eigen::Matrix3d> vir_parts(grad_threads, Eigen::Matrix3d::Zero());
        parallelStripes(grad_threads, [&](int tid, int nth) {
        Matrix& g_loc = grad_parts[tid];
        Vector& dEdcn_loc = dEdcn_parts[tid];
        Eigen::Matrix3d& v_loc = vir_parts[tid];
        for (int iat = tid; iat < nat; iat += nth) {
            for (int jat = iat; jat < nat; ++jat) {
                const bool same = (iat == jat);
                const int zi = m_basis.z[iat], zj = m_basis.z[jat];
                const double rad_sum = atomic_rad_au(zi) + atomic_rad_au(zj);
                const double* xi = &xyz[3 * iat];
                PBCUtils::forEachImage(images, xi, &xyz[3 * jat], same,
                    [&](double dx_ij, double dy_ij, double dz_ij, double r2) {
                        // d = x_i - (x_j + T): image of j at x_i - d
                        const double xj[3] = { xi[0] - dx_ij, xi[1] - dy_ij, xi[2] - dz_ij };
                        const double r = std::sqrt(r2);
                        const double rr = std::sqrt(r / rad_sum);
                        for (int ia = 0; ia < m_basis.nsh_at[iat]; ++ia) {
                            const int ish_a = m_basis.ish_at[iat] + ia;
                            const int ia_start = m_basis.iao_sh[ish_a], ia_nao = m_basis.nao_sh[ish_a];
                            const double pi_a = 1.0 + m_h0.shpoly[ish_a] * rr;
                            const double zeta_a = m_basis.cgto[ish_a].slater_exp;
                            const CGTO::Shell& sh_a = shells[ish_a];
                            const int ang_a = m_basis.ang_sh[ish_a];
                            for (int ib = 0; ib < m_basis.nsh_at[jat]; ++ib) {
                                const int ish_b = m_basis.ish_at[jat] + ib;
                                const int jb_start = m_basis.iao_sh[ish_b], jb_nao = m_basis.nao_sh[ish_b];
                                const double pi_b = 1.0 + m_h0.shpoly[ish_b] * rr;
                                const double zeta_b = m_basis.cgto[ish_b].slater_exp;
                                const CGTO::Shell& sh_b = shells[ish_b];
                                const int ang_b = m_basis.ang_sh[ish_b];
                                double hs;
                                if (m_method == MethodType::GFN1) {
                                    const bool vi = valence[ish_a], vj = valence[ish_b];
                                    const double den = std::pow(pauling_en[zi - 1] - pauling_en[zj - 1], 2);
                                    if (vi && vj) hs = gfn1::kpair(zi, zj) * gfn1::kshell(ang_a, ang_b) * (1.0 + gfn1::enscale * den);
                                    else if (vi && !vj) hs = 0.5 * (gfn1::kshell(ang_a, ang_a) + gfn1::kdiff);
                                    else if (!vi && vj) hs = 0.5 * (gfn1::kshell(ang_b, ang_b) + gfn1::kdiff);
                                    else hs = gfn1::kdiff;
                                } else {
                                    const double den = std::pow(pauling_en[zi - 1] - pauling_en[zj - 1], 2);
                                    const double enp = 1.0 + gfn2::enscale * den;
                                    const double km = gfn2::kpair(zi, zj) * gfn2::kshell(ang_a, ang_b) * enp;
                                    const double zij = std::pow(2.0 * std::sqrt(zeta_a * zeta_b) / (zeta_a + zeta_b), gfn2::wexp);
                                    hs = zij * km;
                                }
                                const double h_factor = hs * (pi_a * pi_b);
                                const double avg_eps = 0.5 * (se(ish_a) + se(ish_b));
                                const double h_av = avg_eps * h_factor;
                                // image overlap block (the Gamma-point S is a sum; the shpoly and CN terms need S_T)
                                double blk_s[9];
                                CGTO::cgto_overlap_block(sh_a, ang_a, sh_b, ang_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], blk_s);
                                double cn_sum = 0.0;
                                // self image (iat == jat, T != 0): the loop visits both AO orderings and every T, so the
                                // pair formulas below (built for the half-visited iat < jat case) carry a weight 1/2 here;
                                // no Cartesian derivative (both centres move together), but the integrals depend on |T|
                                // and enter the virial (P4) and dE/dCN
                                const double wself = same ? 0.5 : 1.0;
                                if (same && !want_vir) {
                                    for (int iao = 0; iao < ia_nao; ++iao)
                                        for (int jao = 0; jao < jb_nao; ++jao)
                                            cn_sum += m_wfn.P(ia_start + iao, jb_start + jao) * blk_s[iao * jb_nao + jao];
                                    dEdcn_loc(iat) += wself * (-m_h0.kcn[ish_a]) * h_factor * cn_sum;
                                    dEdcn_loc(jat) += wself * (-m_h0.kcn[ish_b]) * h_factor * cn_sum;
                                    continue;
                                }
                                const double dlog_pi_dr_r = (m_h0.shpoly[ish_a] / pi_a + m_h0.shpoly[ish_b] / pi_b) * rr / (2.0 * r2);
                                const double v_a = m_pot.v_sh(ish_a) + m_pot.v_at(iat);
                                const double v_b = m_pot.v_sh(ish_b) + m_pot.v_at(jat);
                                CGTO::OverlapPrimPair pp[CGTO::kMaxPrimPairs];
                                const int npp = CGTO::buildOverlapPrimPairs(sh_a, sh_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], pp);
                                double G_sval[3] = { 0.0, 0.0, 0.0 };
                                double G_shpoly_scalar = 0.0;
                                for (int iao = 0; iao < ia_nao; ++iao) {
                                    const int mu = ia_start + iao;
                                    const int t_a = ao_to_type(ang_a, iao);
                                    if (t_a < 0) continue;
                                    for (int jao = 0; jao < jb_nao; ++jao) {
                                        const int nu = jb_start + jao;
                                        const int t_b = ao_to_type(ang_b, jao);
                                        if (t_b < 0) continue;
                                        const double Pmn = m_wfn.P(mu, nu);
                                        const double Wmn = W(mu, nu);
                                        const double S_T = blk_s[iao * jb_nao + jao];
                                        const double H0_T = h_av * S_T;
                                        double dS[3];
                                        if (npp >= 0) CGTO::cgto_overlap_grad_pre(pp, npp, t_a, t_b, dS);
                                        else CGTO::cgto_overlap_grad(sh_a, sh_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2], t_a, t_b, dS);
                                        const double sval = 2.0 * Pmn * h_av - 2.0 * Wmn - Pmn * (v_a + v_b);
                                        G_sval[0] += sval * dS[0]; G_sval[1] += sval * dS[1]; G_sval[2] += sval * dS[2];
                                        if (do_mp) {
                                            double S_mp, D_mp[3], Q_mp[6], dD_dA[3][3], dD_dB[3][3], dQ_dA[3][6], dQ_dB[3][6];
                                            MI::cgto_multipole_grad_transformed(sh_a, sh_b, xi[0], xi[1], xi[2], xj[0], xj[1], xj[2],
                                                                                t_a, t_b, S_mp, D_mp, Q_mp, dD_dA, dD_dB, dQ_dA, dQ_dB);
                                            const double dR[3] = { xj[0] - xi[0], xj[1] - xi[1], xj[2] - xi[2] };
                                            static const int qa6[6] = { 0, 0, 1, 0, 1, 2 };
                                            static const int qb6[6] = { 0, 1, 1, 2, 2, 2 };
                                            for (int l = 0; l < 3; ++l) {
                                                double term = 0.0;
                                                for (int k = 0; k < 3; ++k) {
                                                    term += dD_dA[l][k] * m_pot.v_dp(k, jat);
                                                    const double dDiat = dD_dA[l][k] + dR[k] * dS[l] - (k == l ? S_T : 0.0);
                                                    term += dDiat * m_pot.v_dp(k, iat);
                                                }
                                                double dq[6];
                                                for (int qq = 0; qq < 6; ++qq) {
                                                    const int a = qa6[qq], b = qb6[qq];
                                                    dq[qq] = -(b == l ? D_mp[a] : 0.0) + dR[b] * dD_dA[l][a]
                                                           - (a == l ? D_mp[b] : 0.0) + dR[a] * dD_dA[l][b]
                                                           + (-(a == l ? dR[b] : 0.0) - (b == l ? dR[a] : 0.0)) * S_T
                                                           + dR[a] * dR[b] * dS[l];
                                                }
                                                const double dtr_c = 0.5 * (dq[0] + dq[2] + dq[5]);
                                                for (int qq = 0; qq < 6; ++qq) {
                                                    const bool is_diag = (qa6[qq] == qb6[qq]);
                                                    term += dQ_dA[l][qq] * m_pot.v_qp(qq, jat);
                                                    const double dQiat = dQ_dA[l][qq] + 1.5 * dq[qq] - (is_diag ? dtr_c : 0.0);
                                                    term += dQiat * m_pot.v_qp(qq, iat);
                                                }
                                                G_sval[l] -= Pmn * term;
                                            }
                                        }
                                        G_shpoly_scalar += 2.0 * Pmn * H0_T * dlog_pi_dr_r;
                                        cn_sum += Pmn * S_T;
                                    }
                                }
                                const double Gx = wself * (G_sval[0] + G_shpoly_scalar * dx_ij);
                                const double Gy = wself * (G_sval[1] + G_shpoly_scalar * dy_ij);
                                const double Gz = wself * (G_sval[2] + G_shpoly_scalar * dz_ij);
                                if (!same) {
                                    g_loc(iat, 0) += Gx; g_loc(jat, 0) -= Gx;
                                    g_loc(iat, 1) += Gy; g_loc(jat, 1) -= Gy;
                                    g_loc(iat, 2) += Gz; g_loc(jat, 2) -= Gz;
                                }
                                if (want_vir) virPair(v_loc, Gx, Gy, Gz, dx_ij, dy_ij, dz_ij);
                                dEdcn_loc(iat) += wself * (-m_h0.kcn[ish_a]) * h_factor * cn_sum;
                                dEdcn_loc(jat) += wself * (-m_h0.kcn[ish_b]) * h_factor * cn_sum;
                            }
                        }
                    });
            }
        }
        });
        for (int t = 0; t < grad_threads; ++t) {
            m_gradient += grad_parts[t];
            dEdcn += dEdcn_parts[t];
            Xi += vir_parts[t];
        }
        }
    }

    const auto tg_h0 = gclk::now();
    auto tg_ew = tg_h0;
    // 3. isotropic Coulomb: point-charge Ewald gradient at q_at plus the Klopman-Ohno remainder over images
    if (!m_coulomb_grad_off) {
        Eigen::MatrixXd pos(nat, 3);
        for (int i = 0; i < nat; ++i)
            for (int k = 0; k < 3; ++k) pos(i, k) = xyz[3 * i + k];
        const bool over_images = m_gpu_scf && m_gpu_scf->ewaldOverImages();
        const curcuma::ewald::EwaldParameters par = over_images ? hostEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut)
            : curcuma::ewald::chooseEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut > 0.0 ? m_pbc_ewald_r_cut : -1.0);
        const curcuma::ewald::EwaldSum ewald = reciprocalEwald(m_cell_bohr, par);
        // H2 (Nov 2026): real and reciprocal parts on the CUDA device (host on failure or CURCUMA_PBC_GPU_HOST=ewgrad)
        bool ew_device = false;
        if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("ewgrad")) {
            const std::vector<double> ktab = ewald.kVectorTable();
            std::vector<double> g(3 * nat, 0.0), v9(9, 0.0);
            ew_device = !pbcGpuStageInjectFail("ewgrad") && m_gpu_scf->ewaldGradientPeriodic(nat, xyz.data(), m_wfn.q_at.data(), m_cell_bohr.L,
                ewald.parameters().alpha, par.r_cut, ewald.numberOfKVectors(), ktab.data(), want_vir,
                g.data(), v9.data());
            if (!ew_device) pbcGpuStageFallback("ewgrad", m_gpu_scf->lastError());
            if (ew_device) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) m_gradient(i, k) += g[3 * i + k];
                if (want_vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) Xi(a, b) += v9[3 * a + b];
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic Ewald gradient on the {}", ew_device ? "device" : "host (device call failed)");
        }
        if (!ew_device) {
            const curcuma::ewald::EwaldParameters split = hostEwaldParameters(m_cell_bohr, m_pbc_ewald_tolerance, m_pbc_ewald_r_cut);
            const curcuma::ewald::EwaldSum reciprocal = reciprocalEwald(m_cell_bohr, split);
            const curcuma::ewald::EwaldPhaseTable table = reciprocal.phaseTable(pos);
            curcuma::ewald::EwaldResult part;
            part.gradient = Eigen::MatrixXd::Zero(nat, 3);
            reciprocal.reciprocalRange(table, m_wfn.q_at, 0, reciprocal.numberOfKVectors(), true, false, part);
            m_gradient += part.gradient;
            const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, split.r_cut);
            const std::vector<double> charge = paddedValues(nat, [&](int i) { return m_wfn.q_at(i); });
            RowResults rows(nat);
            forRows([&](const std::function<void(int, int)>& w) { parallelStripes(effectiveIntraThreads(nat), w); }, rows, [&](int i, double* g, double* w) {
                cellsum::ewaldGradient(R, &xyz[3 * i], split.alpha, cellsum::ErfcSeries::get().c, charge[i], charge.data(), g, w);
                return 0.0;
            });
            rows.addGradient(m_gradient);
            if (want_vir) {
                rows.addVirial(Xi);
                reciprocal.reciprocalVirialRange(table, m_wfn.q_at, 0, reciprocal.numberOfKVectors(), Xi);
                curcuma::ewald::EwaldResult bg;
                reciprocal.selfAndBackground(m_wfn.q_at, nullptr, false, bg);
                Xi += curcuma::ewald::EwaldSum::backgroundVirial(bg.terms);
            }
        }
        else if (want_vir) {
            curcuma::ewald::EwaldResult bg;
            ewald.selfAndBackground(m_wfn.q_at, nullptr, false, bg);
            Xi += curcuma::ewald::EwaldSum::backgroundVirial(bg.terms);
        }
        tg_ew = gclk::now();

        const double gexp = (m_method == MethodType::GFN1) ? gfn1_params::gexp : gfn2_params::gexp;
        const coulomb::Method cm = (m_method == MethodType::GFN1) ? coulomb::Method::GFN1 : coulomb::Method::GFN2;
        std::vector<double> g_sh(nsh);
        for (int is = 0; is < nsh; ++is) g_sh[is] = coulomb::shell_hardness(cm, m_basis.z[m_basis.sh2at[is]], m_basis.ang_sh[is]);
        const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, m_pbc_coulomb_switch);
        const double rcut = m_pbc_coulomb_switch;
        // H2 (Nov 2026): the shell-pair loop on the CUDA device (host on failure or CURCUMA_PBC_GPU_HOST=kograd)
        bool ko_device = false;
        if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("kograd")) {
            std::vector<double> tr(3 * images.trans.size()), g(3 * nat, 0.0), v9(9, 0.0), qsh(nsh);
            for (size_t t = 0; t < images.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
            for (int is = 0; is < nsh; ++is) qsh[is] = m_wfn.q_sh(is);
            ko_device = !pbcGpuStageInjectFail("kograd") && m_gpu_scf->koGradientPeriodic(nat, xyz.data(), nsh, m_basis.sh2at.data(), g_sh.data(),
                cm == coulomb::Method::GFN1, gexp, qsh.data(), m_cell_bohr.L, static_cast<int>(images.trans.size()),
                tr.data(), images.cutoff2, rcut, want_vir, g.data(), v9.data());
            if (!ko_device) pbcGpuStageFallback("kograd", m_gpu_scf->lastError());
            if (ko_device) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) m_gradient(i, k) += g[3 * i + k];
                if (want_vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) Xi(a, b) += v9[3 * a + b];
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic KO gradient on the {}", ko_device ? "device" : "host (device call failed)");
        }
        if (!ko_device) {
            const cellsum::Rows R = cellRows(m_cell_bohr, nsh, xyz, rcut, m_basis.sh2at.data());
            const std::vector<double> charge = paddedValues(nsh, [&](int is) { return m_wfn.q_sh(is); });
            RowResults rows(nsh);
            forRows([&](const std::function<void(int, int)>& w) { parallelStripes(effectiveIntraThreads(nat), w); }, rows, [&](int is, double* g, double* w) {
                std::vector<double> a = paddedValues(nsh, [&](int js) {
                    const double gam = is == js ? g_sh[is] : coulomb::average(cm, g_sh[is], g_sh[js]);
                    return 1.0 / (gam * gam);
                });
                a.resize(R.padded());
                for (int k = nsh; k < R.padded(); ++k) a[k] = 1.0;
                cellsum::klopmanOhnoGradient(R, &xyz[3 * m_basis.sh2at[is]], rcut, a.data(), charge[is], charge.data(), g, w);
                return 0.0;
            });
            rows.addGradient(m_gradient, &m_basis.sh2at);
            if (want_vir) rows.addVirial(Xi);
        }
    }

    const auto tg_coul = gclk::now();
    // 5. GFN2 multipoles
    if (m_method == MethodType::GFN2 && m_mp_initialized && !m_mp_grad_off)
        addMultipoleGradientPeriodic(m_gradient, dEdcn, want_vir ? &Xi : nullptr);
    const auto tg_mp = gclk::now();

    // 3b. dispersion (periodic D3/D4, CN chain rule already folded; its virial was accumulated with it)
    if (m_disp_gradient_valid && !m_d4_grad_off && m_disp_gradient.rows() == nat && m_disp_gradient.cols() == 3) {
        m_gradient += m_disp_gradient;
        if (m_disp_dEdcn.size() == nat) dEdcn += m_disp_dEdcn;
        if (want_vir) Xi += m_disp_virial;
    }

    // 4. CN chain rule of the H0 coordination number over images (j < i)
    if (!m_cnchain_off) {
        const PBCUtils::LatticeImageList images = PBCUtils::makeLatticeImageList(m_cell_bohr, kPbcCnCutoffBohr);
        std::vector<double> rcov(nat);
        for (int i = 0; i < nat; ++i) rcov[i] = covalent_rad_d3_au(m_atoms[i]);
        // G5c (Nov 2026): the pair loop on the CUDA device when the periodic device SCF is on; the host loop below
        // runs on any failure or with CURCUMA_PBC_GPU_HOST=cnchain.
        bool cn_device = false;
        if (m_gpu_scf && m_pbc_device_scf && !pbcGpuStageOnHost("cnchain")) {
            std::vector<double> tr(3 * images.trans.size()), g(3 * nat, 0.0), v9(9, 0.0);
            for (size_t t = 0; t < images.trans.size(); ++t)
                for (int k = 0; k < 3; ++k) tr[3 * t + k] = images.trans[t][k];
            cn_device = !pbcGpuStageInjectFail("cnchain") && m_gpu_scf->cnChainGradientPeriodic(nat, xyz.data(), rcov.data(), dEdcn.data(), m_cell_bohr.L,
                static_cast<int>(images.trans.size()), tr.data(), images.cutoff2, m_method == MethodType::GFN1,
                want_vir, g.data(), v9.data());
            if (!cn_device) pbcGpuStageFallback("cnchain", m_gpu_scf->lastError());
            if (cn_device) {
                for (int i = 0; i < nat; ++i)
                    for (int k = 0; k < 3; ++k) m_gradient(i, k) += g[3 * i + k];
                if (want_vir)
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) Xi(a, b) += v9[3 * a + b];
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info_fmt("  periodic CN chain on the {}", cn_device ? "device" : "host (device call failed)");
        }
        if (!cn_device) {
            const cellsum::Rows R = cellRows(m_cell_bohr, nat, xyz, kPbcCnCutoffBohr);
            const std::vector<double> rc = paddedValues(nat, [&](int i) { return rcov[i]; }), on = paddedValues(nat, [](int) { return 1.0; });
            const std::vector<double> dE = paddedValues(nat, [&](int i) { return dEdcn(i); });
            RowResults rows(nat);
            forRows([&](const std::function<void(int, int)>& w) { parallelStripes(effectiveIntraThreads(nat), w); }, rows, [&](int i, double* g, double* w) {
                cellsum::coordinationGradient(m_method != MethodType::GFN1, R, &xyz[3 * i], rcov[i], rc.data(), on.data(), dE[i], dE.data(), g, w);
                return 0.0;
            });
            rows.addGradient(m_gradient);
            if (want_vir) rows.addVirial(Xi);
        }
    }
    if (want_vir) {
        m_virial = 0.5 * (Xi + Xi.transpose());
        m_virial_valid = true;
    }
    if (CurcumaLogger::get_verbosity() >= 3) {
        auto ms = [](gclk::time_point a, gclk::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        CurcumaLogger::info_fmt("  periodic gradient: W {:.1f}, repulsion+XB {:.1f}, H0/Pulay {:.1f}, Ewald {:.1f}, "
                                "KO remainder {:.1f}, multipole {:.1f}, CN chain {:.1f} ms (virial {})",
                                ms(tg0, tg_w), ms(tg_w, tg_rep), ms(tg_rep, tg_h0), ms(tg_h0, tg_ew), ms(tg_ew, tg_coul),
                                ms(tg_coul, tg_mp), ms(tg_mp, gclk::now()), want_vir ? "yes" : "no");
    }
}

/* ------------------------------------------------------------------ *
 *  Test hooks (P4): multipole energy / virial at given moments        *
 * ------------------------------------------------------------------ */
double XTB::multipoleEnergyProbe(const Eigen::Matrix3d& cell_angstrom, const Matrix& geometry_angstrom,
                                 const Vector& q, const Matrix& dp, const Matrix& qp)
{
    std::string err;
    if (!setPeriodicCell(cell_angstrom, err)) return 0.0;
    m_geometry = geometry_angstrom;
    m_wfn.q_at = q;
    m_wfn.dp_at = dp;
    m_wfn.qp_at = qp;
    buildMultipoleInteractionMatricesPeriodic();   // current m_mp_mrad, alpha/boxes from the cell (or the env overrides)
    return energyMultipole();
}

Eigen::Matrix3d XTB::multipoleVirialProbe(const Vector& q, const Matrix& dp, const Matrix& qp)
{
    m_wfn.q_at = q;
    m_wfn.dp_at = dp;
    m_wfn.qp_at = qp;
    Matrix g = Matrix::Zero(m_atomcount, 3);
    Vector dEdcn = Vector::Zero(m_atomcount);
    Eigen::Matrix3d V = Eigen::Matrix3d::Zero();
    addMultipoleGradientPeriodic(g, dEdcn, &V);
    return 0.5 * (V + V.transpose());
}

/* ------------------------------------------------------------------ *
 *  Test hook (P1): dispersion at given charges                        *
 * ------------------------------------------------------------------ */
double XTB::dispersionEnergyNow(const Vector& q_at, bool gradient)
{
    if (q_at.size() == m_atomcount) m_wfn.q_at = q_at;
    else m_wfn.q_at = Vector::Zero(m_atomcount);
    m_d4_prepared = false;
    m_d4_variational_qresp = true;   // no separate q-response in the probe
    m_want_virial = gradient;        // P4 probe: dispersionVirialNow() holds the D3/D4 part of Xi
    return calcDispersionEnergy(gradient);
}

} // namespace curcuma::xtb
