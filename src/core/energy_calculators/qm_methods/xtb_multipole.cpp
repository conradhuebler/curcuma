/*
 * <xTB GFN2 multipole interactions — setup, potential, energy>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Ported from test_xtb_scf_snapshot.cpp (tblite-validated kernels).
 *
 * Provides the three public methods declared in xtb_native.h:
 *   setupMultipole()       — one-time geometry setup
 *   addMultipolePotential()— per-SCF-iteration potential assembly
 *   energyMultipole()      — multipole contribution to total energy
 *
 * Reference: coulomb/multipole.f90 + scf/potential.f90 in tblite.
 *
 * Claude Generated. GPL-3.0.
 */

#include "xtb_native.h"
#include "xtb_multipole_ints.hpp"
#include "xtb_ao_utils.hpp"
#include "parameters/gfn2_params.hpp"
#include "parameters/xtb_params_extra.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__)
#define CURCUMA_MULTIPOLE_CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default"), optimize("O3", "no-math-errno")))
#else
#define CURCUMA_MULTIPOLE_CLONES
#endif

namespace {
/// Atom i with all atoms j < i, arrays with one column per quantity (stride n): charge and moments X = (q, d (3), Q (6)) and the
/// potentials Y = (v_at, v_dp (3), v_qp (6)). With v = R_i - R_j and r0 = (rad_i + rad_j) / 2 the damped kernels are
///   t3 = r^-3 / (1 + 6 (r0/r)^3) = 1 / (r^3 + 6 r0^3),   t5 = r^-5 / (1 + 6 (r0/r)^4) = 1 / (r (r^4 + 6 r0^4))
///   charge-dipole v t3,   dipole-dipole (r^2 1 - 3 v v^T) t5,   charge-quadrupole (xx, 2 xy, yy, 2 xz, 2 yz, zz) of v v^T t5
/// Making them costs less than reading them from memory. Claude Generated (Dec 2026).
CURCUMA_MULTIPOLE_CLONES void multipolePairs(int i, std::ptrdiff_t n, const double* __restrict__ R, const double* __restrict__ rad, const double* __restrict__ X, double* __restrict__ Y)
{
    const double xi = R[i], yi = R[i + n], zi = R[i + 2 * n], ri = rad[i], q = X[i], d0 = X[i + n], d1 = X[i + 2 * n], d2 = X[i + 3 * n];
    const double Q0 = X[i + 4 * n], Q1 = X[i + 5 * n], Q2 = X[i + 6 * n], Q3 = X[i + 7 * n], Q4 = X[i + 8 * n], Q5 = X[i + 9 * n];
    double a = 0, b0 = 0, b1 = 0, b2 = 0, c0 = 0, c1 = 0, c2 = 0, c3 = 0, c4 = 0, c5 = 0;
#ifdef _OPENMP
#pragma omp simd reduction(+ : a, b0, b1, b2, c0, c1, c2, c3, c4, c5)
#endif
    for (int j = 0; j < i; ++j) {
        const double x = xi - R[j], y = yi - R[j + n], z = zi - R[j + 2 * n], r2 = x * x + y * y + z * z, r = __builtin_sqrt(r2);
        const double r0 = 0.5 * (rad[j] + ri), r03 = r0 * r0 * r0;
        const double t3 = 1.0 / (r2 * r + 6.0 * r03), t5 = 1.0 / (r * (r2 * r2 + 6.0 * r03 * r0));
        const double qj = X[j], e0 = X[j + n], e1 = X[j + 2 * n], e2 = X[j + 3 * n];
        const double s0 = x * x * t5, s1 = 2.0 * x * y * t5, s2 = y * y * t5, s3 = 2.0 * x * z * t5, s4 = 2.0 * y * z * t5, s5 = z * z * t5;
        const double vi = x * d0 + y * d1 + z * d2, vj = x * e0 + y * e1 + z * e2;   // v . dipole
        const double iso = r2 * t5, fi = q * t3 - 3.0 * vi * t5, fj = qj * t3 + 3.0 * vj * t5;
        a += t3 * vj + s0 * X[j + 4 * n] + s1 * X[j + 5 * n] + s2 * X[j + 6 * n] + s3 * X[j + 7 * n] + s4 * X[j + 8 * n] + s5 * X[j + 9 * n];
        b0 += iso * e0 - x * fj; b1 += iso * e1 - y * fj; b2 += iso * e2 - z * fj;
        c0 += s0 * qj; c1 += s1 * qj; c2 += s2 * qj; c3 += s3 * qj; c4 += s4 * qj; c5 += s5 * qj;
        Y[j] += s0 * Q0 + s1 * Q1 + s2 * Q2 + s3 * Q3 + s4 * Q4 + s5 * Q5 - t3 * vi;
        Y[j + n] += iso * d0 + x * fi; Y[j + 2 * n] += iso * d1 + y * fi; Y[j + 3 * n] += iso * d2 + z * fi;
        Y[j + 4 * n] += s0 * q; Y[j + 5 * n] += s1 * q; Y[j + 6 * n] += s2 * q; Y[j + 7 * n] += s3 * q; Y[j + 8 * n] += s4 * q; Y[j + 9 * n] += s5 * q;
    }
    const double sum[10] = { a, b0, b1, b2, c0, c1, c2, c3, c4, c5 };
    for (int k = 0; k < 10; ++k) Y[i + k * n] += sum[k];
}

/// Gradient of the pair energies of atom i with all atoms j < i: G (stride n) = gradient (3) and -dE/d rad. Arrays, r0, t3 and t5 as in
/// multipolePairs(), here with v = R_j - R_i. With f5 = r^5 t5:
///   d(t3)/dr / r = -3 r t3^2,      d(t3)/d r0 = -18 r0^2 t3^2
///   d(t5)/dr / r = -t5 (1 + 4 f5) / r^2,   d(t5)/d r0 = -24 r r0^3 t5^2
/// Claude Generated (Dec 2026).
CURCUMA_MULTIPOLE_CLONES void multipoleGradientPairs(int i, std::ptrdiff_t n, const double* __restrict__ R, const double* __restrict__ rad, const double* __restrict__ X, double* __restrict__ G)
{
    const double xi = R[i], yi = R[i + n], zi = R[i + 2 * n], ri = rad[i], q = X[i], d0 = X[i + n], d1 = X[i + 2 * n], d2 = X[i + 3 * n];
    const double Q0 = X[i + 4 * n], Q1 = X[i + 5 * n], Q2 = X[i + 6 * n], Q3 = X[i + 7 * n], Q4 = X[i + 8 * n], Q5 = X[i + 9 * n];
    double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
#ifdef _OPENMP
#pragma omp simd reduction(+ : a0, a1, a2, a3)
#endif
    for (int j = 0; j < i; ++j) {
        const double x = R[j] - xi, y = R[j + n] - yi, z = R[j + 2 * n] - zi, r2 = x * x + y * y + z * z, r = __builtin_sqrt(r2);
        const double r0 = 0.5 * (rad[j] + ri), r02 = r0 * r0;
        const double t3 = 1.0 / (r2 * r + 6.0 * r02 * r0), t5 = 1.0 / (r * (r2 * r2 + 6.0 * r02 * r02));
        const double qj = X[j], e0 = X[j + n], e1 = X[j + 2 * n], e2 = X[j + 3 * n];
        const double P0 = X[j + 4 * n], P1 = X[j + 5 * n], P2 = X[j + 6 * n], P3 = X[j + 7 * n], P4 = X[j + 8 * n], P5 = X[j + 9 * n];
        const double vi = x * d0 + y * d1 + z * d2, vj = x * e0 + y * e1 + z * e2, dd = d0 * e0 + d1 * e1 + d2 * e2;   // v . dipole
        // (q_j Q_i + q_i Q_j) v
        const double m0 = qj * Q0 + q * P0, m1 = qj * Q1 + q * P1, m2 = qj * Q2 + q * P2, m3 = qj * Q3 + q * P3, m4 = qj * Q4 + q * P4, m5 = qj * Q5 + q * P5;
        const double w0 = m0 * x + m1 * y + m3 * z, w1 = m1 * x + m2 * y + m4 * z, w2 = m3 * x + m4 * y + m5 * z;
        const double sd = vi * qj - vj * q;                                        // charge-dipole energy sd t3
        const double e5 = dd * r2 - 3.0 * vi * vj + w0 * x + w1 * y + w2 * z;      // dipole-dipole and charge-quadrupole energy e5 t5
        const double along = 3.0 * r * t3 * t3 * sd + e5 * t5 * (1.0 + 4.0 * r2 * r2 * r * t5) / r2 - 2.0 * t5 * dd;
        const double ti = 3.0 * t5 * vj - t3 * qj, tj = 3.0 * t5 * vi + t3 * q;    // of the dipoles of i and j
        const double gx = along * x + ti * d0 + tj * e0 - 2.0 * t5 * w0;
        const double gy = along * y + ti * d1 + tj * e1 - 2.0 * t5 * w1;
        const double gz = along * z + ti * d2 + tj * e2 - 2.0 * t5 * w2;
        const double dr = 9.0 * sd * t3 * t3 * r02 + 12.0 * e5 * t5 * t5 * r02 * r0 * r;
        a0 += gx; a1 += gy; a2 += gz; a3 += dr;
        G[j] -= gx; G[j + n] -= gy; G[j + 2 * n] -= gz; G[j + 3 * n] += dr;
    }
    G[i] += a0; G[i + n] += a1; G[i + 2 * n] += a2; G[i + 3 * n] += a3;
}
}

namespace curcuma::xtb {
namespace MI = multipole_ints;

/* ao_to_type() and as_cgto_shell() now live in xtb_ao_utils.hpp (X-I5). */

/* ------------------------------------------------------------------ *
 *  setupMultipole()                                                  *
 *                                                                    *
 *  Builds all multipole integrals and interaction matrices that      *
 *  depend only on geometry (not on density). Called once after       *
 *  buildBasis()/buildH0Data() for GFN2.                              *
 *                                                                    *
 *  1. AO-level dipole + quadrupole integrals with origin shift       *
 *     and traceless transform (→ m_dp_int, m_qp_int)                 *
 *  2. CN-dependent damping radii mrad                                *
 *  3. Interaction matrices amat_sd, amat_dd, amat_sq                 *
 * ------------------------------------------------------------------ */
// Claude Generated (Dec 2026): after rotation steps the backend solves the last Fock matrices once more; energies and occupations have to be those of the
// orbitals it returns, otherwise W = sum f e C C^T of the host gradient mixes two sets.
bool XTB::downloadSpinWavefunction()
{
    if (!m_gpu_scf || !m_gpu_scf->finalizeSpin(m_wfn.P, m_wfn.Pm, m_wfn.C, m_gpu_spin_Cb)) return false;
    if (m_gpu_scf->finalSpinEnergies(m_wfn.eps, m_gpu_spin_eb)) {
        const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
        double unused = 0.0;
        fermiFillingChannel(m_wfn.eps, m_nalpha, kT, m_gpu_spin_fa, unused);
        fermiFillingChannel(m_gpu_spin_eb, m_nbeta, kT, m_gpu_spin_fb, unused);
        m_wfn.focc = m_gpu_spin_fa + m_gpu_spin_fb;
    }
    return true;
}

void XTB::ensureHostWavefunction()
{
    if (m_gpu_spin_lazy) {   // Claude Generated (Dec 2026)
        m_gpu_spin_lazy = false;
        if (!downloadSpinWavefunction())
            throw std::runtime_error("spin-polarised SCF on the GPU: download of density and orbitals failed");
        m_mo = m_wfn.C;
        return;
    }
    if (!m_wfn_on_device) return;
    m_wfn_on_device = false;
    if (m_gpu_scf) {
        m_gpu_scf->finalize(m_wfn.P, m_wfn.C);
        m_mo = m_wfn.C;
    }
}

void XTB::ensureHostMultipoleIntegrals()
{
    if (!m_mp_ints_deferred) return;
    m_mp_ints_deferred = false;
    setupMultipole(false);   // full host build (integrals + radii + interaction matrices)
}

/* ------------------------------------------------------------------ *
 *  Interaction matrices of the multipole electrostatics (step 5 of     *
 *  setupMultipole), as a separate member so that they can be built on  *
 *  demand: with the device-built matrices (CUDA resident loop) the     *
 *  host copies are only needed by the host fallbacks. Claude Generated *
 *  (Oct 2026).                                                         *
 * ------------------------------------------------------------------ */
void XTB::buildMultipoleInteractionMatrices() const
{
    if (m_pbc) { buildMultipoleInteractionMatricesPeriodic(); return; }   // WP-PERIODIC-XTB P2b (xtb_periodic.cpp)
    const int nat = m_atomcount;
    using namespace curcuma::xtb::gfn2_params;
    std::vector<double> xyz_bohr(3 * nat);
    for (int i = 0; i < nat; ++i) {
        xyz_bohr[3 * i + 0] = m_geometry(i, 0) * AA_TO_AU;
        xyz_bohr[3 * i + 1] = m_geometry(i, 1) * AA_TO_AU;
        xyz_bohr[3 * i + 2] = m_geometry(i, 2) * AA_TO_AU;
    }
    for (int k = 0; k < 3; ++k) m_mp_amat_sd[k] = Eigen::MatrixXd::Zero(nat, nat);
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) m_mp_amat_dd[a][b] = Eigen::MatrixXd::Zero(nat, nat);
    for (int k = 0; k < 6; ++k) m_mp_amat_sq[k] = Eigen::MatrixXd::Zero(nat, nat);

    // Parallel over the source atom i (Claude Generated): every amat_*(j, i) entry
    // is written for column i only, so striping over i touches disjoint columns.
    const int amat_threads = effectiveIntraThreads(nat);
    parallelStripes(amat_threads, [&](int tid, int nth) {
    for (int i = tid; i < nat; i += nth) {
        for (int j = 0; j < nat; ++j) {
            if (i == j) continue;
            const double vx = xyz_bohr[3*i+0] - xyz_bohr[3*j+0];
            const double vy = xyz_bohr[3*i+1] - xyz_bohr[3*j+1];
            const double vz = xyz_bohr[3*i+2] - xyz_bohr[3*j+2];
            const double r1  = std::sqrt(vx*vx + vy*vy + vz*vz);
            const double g1  = 1.0 / r1;
            const double g3  = g1 * g1 * g1;
            const double g5  = g3 * g1 * g1;
            const double rr  = 0.5 * (m_mp_mrad[j] + m_mp_mrad[i]) * g1;
            const double fdmp3 = 1.0 / (1.0 + 6.0 * std::pow(rr, mp_dmp3));
            const double fdmp5 = 1.0 / (1.0 + 6.0 * std::pow(rr, mp_dmp5));

            // amat_sd (charge-dipole): row=target(j), col=source(i)
            m_mp_amat_sd[0](j, i) += vx * g3 * fdmp3;
            m_mp_amat_sd[1](j, i) += vy * g3 * fdmp3;
            m_mp_amat_sd[2](j, i) += vz * g3 * fdmp3;

            // amat_dd (dipole-dipole)
            const double dd_iso  = g3 * fdmp5;
            const double dd_anis = 3.0 * g5 * fdmp5;
            for (int a = 0; a < 3; ++a) {
                const double va = (a == 0) ? vx : ((a == 1) ? vy : vz);
                for (int b = 0; b < 3; ++b) {
                    const double vb = (b == 0) ? vx : ((b == 1) ? vy : vz);
                    m_mp_amat_dd[a][b](j, i) +=
                        ((a == b) ? dd_iso : 0.0) - va * vb * dd_anis;
                }
            }

            // amat_sq (charge-quadrupole), packed (xx, xy, yy, xz, yz, zz)
            m_mp_amat_sq[0](j, i) += vx * vx * g5 * fdmp5;
            m_mp_amat_sq[1](j, i) += 2.0 * vx * vy * g5 * fdmp5;
            m_mp_amat_sq[2](j, i) += vy * vy * g5 * fdmp5;
            m_mp_amat_sq[3](j, i) += 2.0 * vx * vz * g5 * fdmp5;
            m_mp_amat_sq[4](j, i) += 2.0 * vy * vz * g5 * fdmp5;
            m_mp_amat_sq[5](j, i) += vz * vz * g5 * fdmp5;
        }
    }
    });  // parallelStripes over i

    m_mp_amat_deferred = false;
}

void XTB::ensureHostMultipoleMatrices() const
{
    if (m_mp_amat_deferred && m_mp_initialized) {
        if (m_pbc) buildMultipoleInteractionMatricesPeriodic(/*host_copy=*/true);   // R4: device-only matrices
        else buildMultipoleInteractionMatrices();
    }
}

void XTB::setupMultipole(bool integrals_on_device, bool defer_amat)
{
    const int nat = m_atomcount;
    const int nao = m_basis.nao;
    m_pair_blocks.valid = false;   // blocks of another geometry (xtb_pair_blocks.cpp)

    if (nat == 0 || nao == 0) return;
    if (m_pbc) { setupMultipolePeriodic(integrals_on_device); return; }   // G1b: true = AO ints on the device   // WP-PERIODIC-XTB P2b (xtb_periodic.cpp), CPU only

    // Geometry in bohr
    std::vector<double> xyz_bohr(3 * nat);
    for (int i = 0; i < nat; ++i) {
        xyz_bohr[3 * i + 0] = m_geometry(i, 0) * AA_TO_AU;
        xyz_bohr[3 * i + 1] = m_geometry(i, 1) * AA_TO_AU;
        xyz_bohr[3 * i + 2] = m_geometry(i, 2) * AA_TO_AU;
    }

    // Steps 1-2 (the O(nao²) AO dipole/quadrupole integral build → m_dp_int/m_qp_int)
    // are skipped when the GPU backend already filled them via downloadMultipoleInts
    // (Stage 3m). The CN-damping radii + atom-pair interaction matrices (step 3+) are
    // O(nat²) and always run on the host. Claude Generated.
    // B0 (Jul 2026): sub-phase timers so the "multipole setup" bucket can be
    // attributed. Reported by Calculation() at verbosity >= 3.
    using mp_clock = std::chrono::steady_clock;
    const auto tmp0 = mp_clock::now();
    auto tmp_ao = tmp0, tmp_d = tmp0, tmp_shift = tmp0, tmp_cn = tmp0;

    if (!integrals_on_device) {
    ensureHostIntegrals();   // origin shift below reads m_S
    // B1 (Jul 2026): as_cgto_shell() copies two std::vectors, and it used to be
    // called once per (mu,nu) AO pair -> ~nao^2 = 311k conversions (622k heap
    // allocations) on complex/231. The shells are geometry-independent, so build
    // them once here and index; the kernels see identical values.
    std::vector<CGTO::Shell> shells(m_basis.nsh);
    for (int ish = 0; ish < m_basis.nsh; ++ish)
        shells[ish] = as_cgto_shell(m_basis.cgto[ish]);

    // ---- 1. Global-origin raw dipole + raw-Cartesian quadrupole ----
    // Claude Generated (Nov 26, 2026): the nine nao x nao buffers are allocated without the serial zero fill
    // (1410 atoms: 9 x 83 MB written and page-faulted by one thread). Every element is written below: the
    // s/p loop covers each shell pair with both l < 2, the d block every pair with an l >= 2 shell, each
    // shell's full AO range. The first touch thus happens in the parallel stripes.
    std::array<Eigen::MatrixXd, 3> dp_global;
    std::array<Eigen::MatrixXd, 6> qp_global_raw;
    for (int k = 0; k < 3; ++k) dp_global[k].resize(nao, nao);
    for (int k = 0; k < 6; ++k) qp_global_raw[k].resize(nao, nao);
    // -xtb.fast_cpu lever icut (opt-in, Claude Generated Nov 27, 2026): pairs beyond the integral cutoff are not
    // written below, so the buffers are zero-filled first (column stripes); m_S is zero there as well, so the
    // origin shift of step 2 keeps them zero. Off: no fill, the default path is unchanged.
    const double icut2 = m_fast_icut ? molecularIntegralCutoffBohr() * molecularIntegralCutoffBohr() : 0.0;
    auto pairBeyond = [&](int a, int b) {
        const double ex = xyz_bohr[3 * a + 0] - xyz_bohr[3 * b + 0];
        const double ey = xyz_bohr[3 * a + 1] - xyz_bohr[3 * b + 1];
        const double ez = xyz_bohr[3 * a + 2] - xyz_bohr[3 * b + 2];
        return ex * ex + ey * ey + ez * ez > icut2;
    };
    if (m_fast_icut) {
        parallelStripes(effectiveIntraThreads(m_basis.nsh), [&](int tid, int nth) {
            for (int ish = tid; ish < m_basis.nsh; ish += nth) {
                for (int k = 0; k < 3; ++k) dp_global[k].middleCols(m_basis.iao_sh[ish], m_basis.nao_sh[ish]).setZero();
                for (int k = 0; k < 6; ++k) qp_global_raw[k].middleCols(m_basis.iao_sh[ish], m_basis.nao_sh[ish]).setZero();
            }
        });
    }
    // Claude Generated (Nov 2026): diagonal overlap <mu|mu> of the SAME CGTO evaluation as the
    // global-origin moments. m_S holds 1.0 on that diagonal (H0 builder forces orthonormal AOs),
    // while the contracted STO-nG functions give <mu|mu> = 1 - delta. Shifting with 1.0 left an
    // error R^2*delta in the on-site quadrupole and R*delta in the dipole (R = atom position from
    // the global origin): the GFN2 energy depended on where the molecule sits (PEO 1410 atoms,
    // -3.4e-6 Eh at 315 A offset, quadratic in the offset; tblite is invariant). The shift below
    // now uses this diagonal, so D(origin) - R*S and Q(origin) - ... + R R S cancel consistently.
    std::vector<double> s_diag_mp(nao, 1.0);

    // B3 (Jul 2026): iterate SHELL pairs, not AO pairs. The primitive-pair work
    // (gamma, product centre, K, PA/PB, 1-D moment table) is shared by every
    // component of the pair, so this runs it once instead of up to 9 times.
    // Striping moves from mu to ish_a: each ish_a owns the disjoint AO row range
    // [iao_sh, iao_sh + nao_sh), so writes stay disjoint and every element is
    // still written exactly once with a decomposition-independent value.
    const int nsh_ao = m_basis.nsh;
    const int mp_threads = effectiveIntraThreads(nsh_ao);
    // Nov 26, 2026: stripes over the column shell ish_b, ish_a inner, so the column-major outputs are written
    // down their columns (and first-touched by the stripe that owns them). Same block call per shell pair, so
    // the same values; each element still has exactly one writer.
    parallelStripes(mp_threads, [&](int tid, int nth) {
    for (int ish_b = tid; ish_b < nsh_ao; ish_b += nth) {
        const int ang_b = m_basis.ang_sh[ish_b];
        if (ang_b >= 2) continue;   // d-touching pairs: handled by the block below
        const int jat = m_basis.sh2at[ish_b];
        const int jb0 = m_basis.iao_sh[ish_b];
        const int ncb = m_basis.nao_sh[ish_b];
        const CGTO::Shell& sh_b = shells[ish_b];

        // -xtb.fast_cpu lever ints (Nov 27, 2026; default since Nov 30, 2026): ish_a <= ish_b only, the transposed block mirrored
        // (<mu|r|nu> = <nu|r|mu> at the global origin; every element still has exactly one writer).
        const int ish_a_end = m_fast_ints ? ish_b + 1 : nsh_ao;
        for (int ish_a = 0; ish_a < ish_a_end; ++ish_a) {
            const int ang_a = m_basis.ang_sh[ish_a];
            if (ang_a >= 2) continue;
            const int iat = m_basis.sh2at[ish_a];
            if (m_fast_icut && iat != jat && pairBeyond(iat, jat)) continue;   // lever icut: block stays zero
            const int ia0 = m_basis.iao_sh[ish_a];
            const int nca = m_basis.nao_sh[ish_a];
            const CGTO::Shell& sh_a = shells[ish_a];

            double bS[9], bD[9 * 3], bQ[9 * 6];
            MI::cgto_multipole_block(sh_a, ang_a, sh_b, ang_b,
                                     xyz_bohr[3*iat+0], xyz_bohr[3*iat+1], xyz_bohr[3*iat+2],
                                     xyz_bohr[3*jat+0], xyz_bohr[3*jat+1], xyz_bohr[3*jat+2],
                                     bS, bD, bQ);

            for (int ia = 0; ia < nca; ++ia) {
                const int mu = ia0 + ia;
                for (int jb = 0; jb < ncb; ++jb) {
                    const int nu = jb0 + jb;
                    const int c  = ia * ncb + jb;
                    for (int k = 0; k < 3; ++k) dp_global[k](mu, nu)     = bD[c * 3 + k];
                    for (int k = 0; k < 6; ++k) qp_global_raw[k](mu, nu) = bQ[c * 6 + k];
                    if (m_fast_ints && ish_a != ish_b) {
                        for (int k = 0; k < 3; ++k) dp_global[k](nu, mu)     = bD[c * 3 + k];
                        for (int k = 0; k < 6; ++k) qp_global_raw[k](nu, mu) = bQ[c * 6 + k];
                    }
                    if (mu == nu) s_diag_mp[mu] = bS[c];   // Nov 2026: consistent shift
                }
            }
        }
    }
    });  // parallelStripes over ish_b
    tmp_ao = mp_clock::now();


    // ---- 1b. X-I1: d-touching shell pairs (cartesian multipole block + dtrafo).
    // The per-AO loop above skips d (ao_to_type < 0); fill those AO cells here.
    // Origin shift + traceless transform (step 2 below) then run uniformly. ----
    const int nsh_mp = m_basis.nsh;
    for (int ish_a = 0; ish_a < nsh_mp; ++ish_a) {
        const int ang_a = m_basis.ang_sh[ish_a];
        const int iat   = m_basis.sh2at[ish_a];
        const int ia0   = m_basis.iao_sh[ish_a];
        const CGTO::Shell& sh_a = shells[ish_a];
        const int ish_b_end = m_fast_ints ? ish_a + 1 : nsh_mp;   // fast_cpu ints: unordered pairs, mirrored
        for (int ish_b = 0; ish_b < ish_b_end; ++ish_b) {
            const int ang_b = m_basis.ang_sh[ish_b];
            if (ang_a < 2 && ang_b < 2) continue;  // s/p handled by the loop above
            const int jat = m_basis.sh2at[ish_b];
            if (m_fast_icut && iat != jat && pairBeyond(iat, jat)) continue;   // lever icut: block stays zero
            const int jb0 = m_basis.iao_sh[ish_b];
            const CGTO::Shell& sh_b = shells[ish_b];
            double Db[5 * 5 * 3], Qb[5 * 5 * 6];
            sphericalMultipoleBlock(sh_a, ang_a, sh_b, ang_b,
                xyz_bohr[3*iat+0], xyz_bohr[3*iat+1], xyz_bohr[3*iat+2],
                xyz_bohr[3*jat+0], xyz_bohr[3*jat+1], xyz_bohr[3*jat+2],
                Db, Qb, 5);
            const int nsa = 2 * ang_a + 1, nsb = 2 * ang_b + 1;
            for (int ia = 0; ia < nsa; ++ia)
                for (int jb = 0; jb < nsb; ++jb) {
                    const int mu = ia0 + ia, nu = jb0 + jb;
                    const int o  = ia * 5 + jb;
                    for (int k = 0; k < 3; ++k) dp_global[k](mu, nu)     = Db[o*3+k];
                    for (int k = 0; k < 6; ++k) qp_global_raw[k](mu, nu) = Qb[o*6+k];
                    if (m_fast_ints && ish_a != ish_b) {
                        for (int k = 0; k < 3; ++k) dp_global[k](nu, mu)     = Db[o*3+k];
                        for (int k = 0; k < 6; ++k) qp_global_raw[k](nu, mu) = Qb[o*6+k];
                    }
                }
            if (ish_a == ish_b) {   // Nov 2026: <mu|mu> of the d shell, same CGTO evaluation
                double Sb[6 * 6];
                sphericalOverlapBlock(sh_a, ang_a, sh_b, ang_b,
                    xyz_bohr[3*iat+0], xyz_bohr[3*iat+1], xyz_bohr[3*iat+2],
                    xyz_bohr[3*jat+0], xyz_bohr[3*jat+1], xyz_bohr[3*jat+2], Sb, 6);
                for (int ia = 0; ia < nsa; ++ia) s_diag_mp[ia0 + ia] = Sb[ia * 6 + ia];
            }
        }
    }

    tmp_d = mp_clock::now();

    // ---- 2. Shift to "origin at atom(column)" (tblite convention) ----
    //       and traceless quadrupole transform.
    // Claude Generated (Nov 26, 2026): in place. The global-origin buffers become m_dp_int/m_qp_int (move, no
    // copy), and each element is read into locals before it is overwritten, so the arithmetic is the one of
    // the former separate output matrices, without nine more zero-filled nao x nao matrices.
    for (int k = 0; k < 3; ++k) m_dp_int[k] = std::move(dp_global[k]);
    for (int k = 0; k < 6; ++k) m_qp_int[k] = std::move(qp_global_raw[k]);

    // Nov 26, 2026: stripes over the column nu, mu inner: the nine column-major matrices are read and written
    // along their columns (was: across, stride nao); only m_S (row-major) is now read with a stride.
    parallelStripes(mp_threads, [&](int tid, int nth) {
    for (int nu = tid; nu < nao; nu += nth) {
        for (int mu = 0; mu < nao; ++mu) {
            const int iat = m_basis.ao2at[nu];   // column atom
            const double Rx = xyz_bohr[3*iat+0];
            const double Ry = xyz_bohr[3*iat+1];
            const double Rz = xyz_bohr[3*iat+2];
            const double Smn = (mu == nu) ? s_diag_mp[mu] : m_S(mu, nu);
            const double dx = m_dp_int[0](mu, nu);
            const double dy = m_dp_int[1](mu, nu);
            const double dz = m_dp_int[2](mu, nu);
            const double r_xx = m_qp_int[0](mu, nu), r_xy = m_qp_int[1](mu, nu), r_yy = m_qp_int[2](mu, nu);
            const double r_xz = m_qp_int[3](mu, nu), r_yz = m_qp_int[4](mu, nu), r_zz = m_qp_int[5](mu, nu);

            m_dp_int[0](mu, nu) = dx - Rx * Smn;
            m_dp_int[1](mu, nu) = dy - Ry * Smn;
            m_dp_int[2](mu, nu) = dz - Rz * Smn;

            // Raw shifted quadrupole ⟨μ|(r-R)(r-R)|ν⟩
            const double qxx = r_xx - 2*Rx*dx + Rx*Rx*Smn;
            const double qxy = r_xy - Rx*dy - Ry*dx + Rx*Ry*Smn;
            const double qyy = r_yy - 2*Ry*dy + Ry*Ry*Smn;
            const double qxz = r_xz - Rx*dz - Rz*dx + Rx*Rz*Smn;
            const double qyz = r_yz - Ry*dz - Rz*dy + Ry*Rz*Smn;
            const double qzz = r_zz - 2*Rz*dz + Rz*Rz*Smn;

            // Traceless transform (tblite convention): Q_ab = 1.5·Q_raw_ab - 0.5·tr·δ_ab
            const double tr = 0.5 * (qxx + qyy + qzz);
            m_qp_int[0](mu, nu) = 1.5 * qxx - tr;
            m_qp_int[1](mu, nu) = 1.5 * qxy;
            m_qp_int[2](mu, nu) = 1.5 * qyy - tr;
            m_qp_int[3](mu, nu) = 1.5 * qxz;
            m_qp_int[4](mu, nu) = 1.5 * qyz;
            m_qp_int[5](mu, nu) = 1.5 * qzz - tr;
        }
    }
    });  // parallelStripes over nu
    }  // if (!integrals_on_device) — steps 1-2 (AO multipole integral build)
    tmp_shift = mp_clock::now();

    // ---- 3. Coordination numbers (GFN2 double-exp form) ----
    const Vector cn = computeCoordinationNumbers();   // memoised for the geometry

    // ---- 4. Damping radii and kernel parameters ----
    m_mp_mrad.resize(nat);
    m_mp_dkernel.resize(nat);
    m_mp_qkernel.resize(nat);
    using namespace curcuma::xtb::gfn2_params;
    for (int i = 0; i < nat; ++i) {
        const int z = m_atoms[i];
        const double vcn = p_vcn[z - 1];
        const double rad = p_rad[z - 1];
        const double arg = cn(i) - vcn - mp_shift;
        const double t1  = std::exp(-mp_kexp * arg);
        const double t2  = (mp_rmax - rad) / (1.0 + t1);
        m_mp_mrad[i]     = rad + t2;
        m_mp_dkernel[i]  = p_dkernel[z - 1];
        m_mp_qkernel[i]  = p_qkernel[z - 1];
    }

    tmp_cn = mp_clock::now();

    // ---- 5. Interaction matrices ----
    if (defer_amat || !m_pbc) {
        m_mp_amat_deferred = true;   // multipoleSweep() does without them, a device path that wants them calls ensureHostMultipoleMatrices()
    } else {
        buildMultipoleInteractionMatrices();
    }

    // B0: publish the sub-phase split for the verbosity-3 setup report.
    {
        auto ms = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };
        const auto tmp_end = mp_clock::now();
        m_mp_t_ao_ints  = ms(tmp0, tmp_ao);
        m_mp_t_d_block  = ms(tmp_ao, tmp_d);
        m_mp_t_shift    = ms(tmp_d, tmp_shift);
        m_mp_t_cn_mrad  = ms(tmp_shift, tmp_cn);
        m_mp_t_amat     = ms(tmp_cn, tmp_end);
    }

    m_mp_initialized = true;
    ++m_mp_version;   // device copies of the matrices are stale (Claude Generated, Oct 2026)
}

/* ------------------------------------------------------------------ *
 *  addMultipolePotential()                                           *
 *                                                                    *
 *  Adds multipole contributions to the potential:                    *
 *    pot.v_at   += vat_extra  (scalar shift from dipole/quadrupole)  *
 *    pot.v_dp    = vdp        (dipole potential, 3 × nat)           *
 *    pot.v_qp    = vqp        (quadrupole potential, 6 × nat)        *
 *                                                                    *
 *  Must be called AFTER addCoulombShellPotential/addThirdOrder so    *
 *  those contributions are already in v_sh.                          *
 *                                                                    *
 *  Parametrized overload takes q_at, dp_at, qp_at explicitly so     *
 *  the CPSCF kernel can apply the same maps to δ-quantities.        *
 * ------------------------------------------------------------------ */
void XTB::addMultipolePotential(Potential& pot,
                                 const Vector& q_at,
                                 const Eigen::MatrixXd& dp_at,
                                 const Eigen::MatrixXd& qp_at) const
{
    if (!m_mp_initialized) return;
    const int nat = m_atomcount;
    static const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    Eigen::MatrixXd V;
    multipoleSweep(q_at, dp_at, qp_at, V);
    pot.v_dp.resize(3, nat);
    pot.v_qp.resize(6, nat);
    pot.v_at = V.col(0);
    for (int i = 0; i < nat; ++i) {
        for (int k = 0; k < 3; ++k) pot.v_dp(k, i) = V(i, 1 + k) + 2.0 * m_mp_dkernel[i] * dp_at(k, i);
        for (int k = 0; k < 6; ++k) pot.v_qp(k, i) = V(i, 4 + k) + 2.0 * m_mp_qkernel[i] * qp_at(k, i) * mpscale_q[k];
    }
}

/// Interaction matrices times charges and moments, without the on-site terms. V: nat x 10, columns v_at, v_dp (3), v_qp (6):
///   v_dp(k, i) = sum_j amat_sd[k](i, j) q(j) + sum_a amat_dd[k][a](i, j) d(a, j)
///   v_qp(k, i) = sum_j amat_sq[k](i, j) q(j)
///   v_at(i)    = sum_j,k amat_sd[k](j, i) d(k, j) + amat_sq[k](j, i) Q(k, j)
/// Without a cell the matrices are made on the fly (multipolePairs). With a cell they are lattice sums and stored:
/// buildMultipoleInteractionMatricesPeriodic() builds (i, j) and (j, i) from the same difference vector with its sign flipped: amat_sd is antisymmetric, amat_dd and
/// amat_sq are symmetric. Column i above the diagonal therefore serves both atoms, and half of the 15 matrices is read; the time is bound
/// by reading them. Sums over threads in the order of the threads (bit-identical at a fixed thread count). Claude Generated (Dec 2026).
void XTB::multipoleSweep(const Vector& q_at, const Eigen::MatrixXd& dp_at, const Eigen::MatrixXd& qp_at, Eigen::MatrixXd& V) const
{
    const int nat = m_atomcount, threads = effectiveIntraThreads(nat);
    Eigen::MatrixXd X(nat, 10);
    X.col(0) = q_at;
    X.middleCols(1, 3) = dp_at.transpose();
    X.rightCols(6) = qp_at.transpose();
    std::vector<Eigen::MatrixXd> parts(threads);
    const auto add = [&] {
        V = std::move(parts[0]);
        for (int t = 1; t < threads; ++t)
            if (parts[t].size() > 0) V += parts[t];
    };
    if (!m_pbc) {   // the matrices are not needed
        static_assert(gfn2_params::mp_dmp3 == 3.0 && gfn2_params::mp_dmp5 == 4.0, "multipolePairs() has these exponents built in");
        const Eigen::MatrixXd R = m_geometry.leftCols(3) * AA_TO_AU;
        parallelStripes(threads, [&](int tid, int nth) {
            parts[tid] = Eigen::MatrixXd::Zero(nat, 10);
            for (int i = tid; i < nat; i += nth) multipolePairs(i, nat, R.data(), m_mp_mrad.data(), X.data(), parts[tid].data());
        });
        add();
        return;
    }
    ensureHostMultipoleMatrices();
    parallelStripes(threads, [&](int tid, int nth) {
        Eigen::MatrixXd& Y = parts[tid];
        Y = Eigen::MatrixXd::Zero(nat, 10);
        for (int i = tid; i < nat; i += nth) {
            const auto q = X.col(0).head(i);
            for (int k = 0; k < 3; ++k) {
                const auto sd = m_mp_amat_sd[k].col(i).head(i);   // = -amat_sd[k](i, j)
                const double self = m_mp_amat_sd[k](i, i);
                Y(i, 1 + k) -= sd.dot(q) + self * X(i, 0);
                Y(i, 0) += sd.dot(X.col(1 + k).head(i)) + self * X(i, 1 + k);
                Y.col(0).head(i) -= X(i, 1 + k) * sd;
                Y.col(1 + k).head(i) += X(i, 0) * sd;
                for (int a = k; a < 3; ++a) {
                    const auto dd = m_mp_amat_dd[k][a].col(i).head(i);
                    const double on = m_mp_amat_dd[k][a](i, i);
                    Y(i, 1 + k) += dd.dot(X.col(1 + a).head(i)) + on * X(i, 1 + a);
                    Y.col(1 + k).head(i) += X(i, 1 + a) * dd;
                    if (a == k) continue;
                    Y(i, 1 + a) += dd.dot(X.col(1 + k).head(i)) + on * X(i, 1 + k);
                    Y.col(1 + a).head(i) += X(i, 1 + k) * dd;
                }
            }
            for (int k = 0; k < 6; ++k) {
                const auto sq = m_mp_amat_sq[k].col(i).head(i);
                const double self = m_mp_amat_sq[k](i, i);
                Y(i, 4 + k) += sq.dot(q) + self * X(i, 0);
                Y(i, 0) += sq.dot(X.col(4 + k).head(i)) + self * X(i, 4 + k);
                Y.col(0).head(i) += X(i, 4 + k) * sq;
                Y.col(4 + k).head(i) += X(i, 0) * sq;
            }
        }
    });
    add();
}

/// Gradient of the pair energies (Eh/Bohr) added to grad; their dependence on the damping radii, and so on CN, added to dEdcn.
/// Claude Generated (Dec 2026).
void XTB::addMultipoleDirectGradient(Matrix& grad, Vector& dEdcn) const
{
    const int nat = m_atomcount, threads = effectiveIntraThreads(nat);
    const Eigen::MatrixXd R = m_geometry.leftCols(3) * AA_TO_AU;
    Eigen::MatrixXd X(nat, 10);
    X.col(0) = m_wfn.q_at;
    X.middleCols(1, 3) = m_wfn.dp_at.transpose();
    X.rightCols(6) = m_wfn.qp_at.transpose();
    std::vector<Eigen::MatrixXd> parts(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        parts[tid] = Eigen::MatrixXd::Zero(nat, 4);
        for (int i = tid; i < nat; i += nth) multipoleGradientPairs(i, nat, R.data(), m_mp_mrad.data(), X.data(), parts[tid].data());
    });
    Vector dEdr = Vector::Zero(nat);
    for (const Eigen::MatrixXd& p : parts)
        if (p.size() > 0) { grad += p.leftCols(3); dEdr += p.col(3); }
    // rad = p_rad + (rmax - p_rad) / (1 + t1), t1 = exp(-kexp (CN - vcn - shift)): d rad/dCN = t2 kexp t1 / (1 + t1), minus sign as in
    // tblite get_mrad because dEdr above is -dE/d rad
    using namespace gfn2_params;
    for (int i = 0; i < nat; ++i) {
        const double base = p_rad[m_atoms[i] - 1];
        const double t1 = std::exp(-mp_kexp * (m_coordination_numbers(i) - p_vcn[m_atoms[i] - 1] - mp_shift)), t2 = (mp_rmax - base) / (1.0 + t1);
        dEdcn(i) -= dEdr(i) * t2 * mp_kexp * t1 / (1.0 + t1);
    }
}

void XTB::addMultipolePotential(Potential& pot) const
{
    addMultipolePotential(pot, m_wfn.q_at, m_wfn.dp_at, m_wfn.qp_at);
}

/* ------------------------------------------------------------------ *
 *  energyMultipole()                                                *
 *                                                                    *
 *  Multipole contribution to total SCC energy:                       *
 *    E_mp = Σ_i Σ_j [                                                *
 *      Σ_k dpat(k,i) · amat_sd[k](i,j) · qat(j)                     *
 *    + Σ_a Σ_b 0.5 · dpat(a,i) · amat_dd[a][b](i,j) · dpat(b,j)    *
 *    + Σ_k qpat(k,i) · amat_sq[k](i,j) · qat(j) ]                   *
 *    + Σ_i [                                                         *
 *      Σ_k dkernel[i] · dpat(k,i)²                                   *
 *    + Σ_k qkernel[i] · qpat(k,i)² · mpscale_q[k] ]                 *
 * ------------------------------------------------------------------ */
double XTB::energyMultipole() const
{
    if (!m_mp_initialized) return 0.0;
    static const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    // bilinear in charges and moments: half of sum x v (Claude Generated, Dec 2026)
    Eigen::MatrixXd V;
    multipoleSweep(m_wfn.q_at, m_wfn.dp_at, m_wfn.qp_at, V);
    double e = 0.0;
    for (int i = 0; i < m_atomcount; ++i) {
        double pair = m_wfn.q_at(i) * V(i, 0);
        for (int k = 0; k < 3; ++k) pair += m_wfn.dp_at(k, i) * V(i, 1 + k);
        for (int k = 0; k < 6; ++k) pair += m_wfn.qp_at(k, i) * V(i, 4 + k);
        e += 0.5 * pair;
        // on-site exchange-correlation kernels
        for (int k = 0; k < 3; ++k) e += m_mp_dkernel[i] * m_wfn.dp_at(k, i) * m_wfn.dp_at(k, i);
        for (int k = 0; k < 6; ++k) e += m_mp_qkernel[i] * m_wfn.qp_at(k, i) * m_wfn.qp_at(k, i) * mpscale_q[k];
    }
    return e;
}

} // namespace curcuma::xtb
