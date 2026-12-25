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

#include <cmath>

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
void XTB::ensureHostWavefunction()
{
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
    std::vector<double> cn = cn_gfn(std::vector<int>(m_atoms.begin(), m_atoms.end()), xyz_bohr);

    // ---- 4. Damping radii and kernel parameters ----
    m_mp_mrad.resize(nat);
    m_mp_dkernel.resize(nat);
    m_mp_qkernel.resize(nat);
    using namespace curcuma::xtb::gfn2_params;
    for (int i = 0; i < nat; ++i) {
        const int z = m_atoms[i];
        const double vcn = p_vcn[z - 1];
        const double rad = p_rad[z - 1];
        const double arg = cn[i] - vcn - mp_shift;
        const double t1  = std::exp(-mp_kexp * arg);
        const double t2  = (mp_rmax - rad) / (1.0 + t1);
        m_mp_mrad[i]     = rad + t2;
        m_mp_dkernel[i]  = p_dkernel[z - 1];
        m_mp_qkernel[i]  = p_qkernel[z - 1];
    }

    tmp_cn = mp_clock::now();

    // ---- 5. Interaction matrices ----
    if (defer_amat) {
        m_mp_amat_deferred = true;   // the device builds them; the host fallbacks call ensureHostMultipoleMatrices()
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
    ensureHostMultipoleMatrices();
    const int nat = m_atomcount;

    // --- vdp(k, iat) = Σ_jat amat_sd[k](iat,jat)·q_at(jat)
    //                 + Σ_a   amat_dd[k][a](iat,jat)·dpat(a,jat)
    //                 + 2·dkernel·dpat(k,iat)
    // --- vqp(k, iat) = Σ_jat amat_sq[k](iat,jat)·q_at(jat)
    //                 + 2·qkernel·qpat(k,iat)·mpscale_q[k]
    // --- vat_extra(iat) = Σ_jat Σ_k amat_sd[k](jat,iat)·dpat(k,jat)
    //                    + Σ_jat Σ_k amat_sq[k](jat,iat)·qpat(k,jat)
    //
    // Claude Generated (Oct 2026): one fused pass over contiguous columns. The interaction
    // matrices are column-major nat x nat; the former loops read amat(i, j) with j innermost,
    // i.e. with a stride of nat doubles, in three separate sweeps over 18 matrices. setupMultipole()
    // builds every pair (i, j) and (j, i) from the same difference vector with its sign flipped,
    // so amat_sd is exactly antisymmetric, amat_dd and amat_sq are exactly symmetric, and
    // amat_dd[a][b] == amat_dd[b][a] bit for bit (IEEE negation and commutative products are
    // exact). Hence amat_sd[k](i,j) == -amat_sd[k](j,i), amat_dd[a][b](i,j) == amat_dd[a][b](j,i)
    // and amat_sq[k](i,j) == amat_sq[k](j,i), and every term can be read from column i (contiguous
    // in j). Each accumulator keeps its former summation order over j, but the results are not
    // bit-identical to the strided loops: last-bit differences in v_qp only (v_dp, v_at stay bit
    // identical). Cause (GCC 16, -O3 -mavx2 -mfma, 10 geometries): the former strided v_qp loop was
    // auto-vectorized, so its products were rounded without FMA except a scalar FMA tail of nat%4
    // iterations, and its kernel term was fma(round(2*qk*qp), mpscale, v); the contiguous loops
    // contract every j and unroll k. With -ffp-contract=off old and new agree bit for bit. Converged energies of caffeine, water1002 and peo201 agree to 1e-10 Eh.
    // Threaded over the target atom i as before (disjoint output columns).
    const int mp_threads = effectiveIntraThreads(nat);
    pot.v_dp.resize(3, nat);
    pot.v_qp.resize(6, nat);
    pot.v_at.resize(nat);
    pot.v_at.setZero();
    Eigen::MatrixXd& vdp = pot.v_dp;
    Eigen::MatrixXd& vqp = pot.v_qp;
    static const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    parallelStripes(mp_threads, [&](int tid, int nth) {
    for (int i = tid; i < nat; i += nth) {
        const Eigen::Index off = static_cast<Eigen::Index>(i) * nat;   // column i
        const double* sd0 = m_mp_amat_sd[0].data() + off;   // = -amat_sd[0](i, j)
        const double* sd1 = m_mp_amat_sd[1].data() + off;
        const double* sd2 = m_mp_amat_sd[2].data() + off;
        const double* d00 = m_mp_amat_dd[0][0].data() + off;
        const double* d01 = m_mp_amat_dd[0][1].data() + off;   // also amat_dd[1][0]
        const double* d02 = m_mp_amat_dd[0][2].data() + off;   // also amat_dd[2][0]
        const double* d11 = m_mp_amat_dd[1][1].data() + off;
        const double* d12 = m_mp_amat_dd[1][2].data() + off;   // also amat_dd[2][1]
        const double* d22 = m_mp_amat_dd[2][2].data() + off;
        const double* sq[6];
        for (int k = 0; k < 6; ++k) sq[k] = m_mp_amat_sq[k].data() + off;

        double vd0 = 0.0, vd1 = 0.0, vd2 = 0.0;
        double vq[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double acc = 0.0;
        for (int j = 0; j < nat; ++j) {
            const double qj = q_at(j);
            const double p0 = dp_at(0, j), p1 = dp_at(1, j), p2 = dp_at(2, j);
            // amat_sd[k](i,j) = -sd_k[j]; a + (-x)·y == a - x·y exactly.
            vd0 -= sd0[j] * qj;
            vd1 -= sd1[j] * qj;
            vd2 -= sd2[j] * qj;
            vd0 += d00[j] * p0 + d01[j] * p1 + d02[j] * p2;
            vd1 += d01[j] * p0 + d11[j] * p1 + d12[j] * p2;
            vd2 += d02[j] * p0 + d12[j] * p1 + d22[j] * p2;
            for (int k = 0; k < 6; ++k)
                vq[k] += sq[k][j] * qj;
            acc += sd0[j] * p0 + sd1[j] * p1 + sd2[j] * p2;
            for (int k = 0; k < 6; ++k)
                acc += sq[k][j] * qp_at(k, j);
        }
        vdp(0, i) = vd0 + 2.0 * m_mp_dkernel[i] * dp_at(0, i);
        vdp(1, i) = vd1 + 2.0 * m_mp_dkernel[i] * dp_at(1, i);
        vdp(2, i) = vd2 + 2.0 * m_mp_dkernel[i] * dp_at(2, i);
        for (int k = 0; k < 6; ++k)
            vqp(k, i) = vq[k] + 2.0 * m_mp_qkernel[i] * qp_at(k, i) * mpscale_q[k];
        pot.v_at(i) += acc;
    }
    });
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
    ensureHostMultipoleMatrices();
    const int nat = m_atomcount;
    double e = 0.0;

    static const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};

    // Claude Generated (Sep 2026): threaded over i with per-thread partial sums, added in a fixed
    // thread order afterwards. Same memory-bound 18-matrix sweep as addMultipolePotential; at
    // nat = 1410 this was 158 of the 174 ms/it of the "energy/mix" phase, 44 ms/it after.
    // NOT bit-identical: the outer sum over i is reassociated (the inner j sums are unchanged).
    // Measured over polymer: the total energy agrees to 12 decimals and the gradient to 1e-14.
    const int e_threads = effectiveIntraThreads(nat);
    std::vector<double> e_part(e_threads > 1 ? e_threads : 0, 0.0);
    // Claude Generated (Oct 2026): column-i reads via the exact (anti)symmetry of the
    // interaction matrices (see addMultipolePotential), same summation order over j; last-bit
    // differences from the former strided loop are possible (see addMultipolePotential).
    parallelStripes(e_threads, [&](int tid, int nth) {
    double e_loc = 0.0;
    for (int i = tid; i < nat; i += nth) {
        double& e = e_loc;
        const Eigen::Index off = static_cast<Eigen::Index>(i) * nat;   // column i
        const double* sd[3];
        for (int k = 0; k < 3; ++k) sd[k] = m_mp_amat_sd[k].data() + off;   // = -amat_sd[k](i, j)
        const double* dd[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)   // amat_dd[a][b] == amat_dd[b][a]: 6 distinct columns
                dd[a][b] = m_mp_amat_dd[std::min(a, b)][std::max(a, b)].data() + off;
        const double* sq[6];
        for (int k = 0; k < 6; ++k) sq[k] = m_mp_amat_sq[k].data() + off;
        for (int j = 0; j < nat; ++j) {
            // SD: dpat(k,i) · amat_sd[k](i,j) · qat(j); (x·(-s))·y == -((x·s)·y) exactly
            for (int k = 0; k < 3; ++k)
                e -= m_wfn.dp_at(k, i) * sd[k][j] * m_wfn.q_at(j);

            // DD: 0.5 · dpat(a,i) · amat_dd[a][b](i,j) · dpat(b,j)
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    e += 0.5 * m_wfn.dp_at(a, i) * dd[a][b][j] * m_wfn.dp_at(b, j);

            // SQ: qpat(k,i) · amat_sq[k](i,j) · qat(j)
            for (int k = 0; k < 6; ++k)
                e += m_wfn.qp_at(k, i) * sq[k][j] * m_wfn.q_at(j);
        }
        // On-site dipole XC: dkernel · dpat(k,i)²
        for (int k = 0; k < 3; ++k)
            e += m_mp_dkernel[i] * m_wfn.dp_at(k, i) * m_wfn.dp_at(k, i);

        // On-site quadrupole XC: qkernel · qpat(k,i)² · mpscale_q[k]
        for (int k = 0; k < 6; ++k)
            e += m_mp_qkernel[i] * m_wfn.qp_at(k, i) * m_wfn.qp_at(k, i) * mpscale_q[k];
    }
    if (nth > 1) e_part[tid] = e_loc;
    else         e = e_loc;
    });
    for (double v : e_part) e += v;
    return e;
}

} // namespace curcuma::xtb
