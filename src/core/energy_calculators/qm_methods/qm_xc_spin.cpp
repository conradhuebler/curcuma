/*
 * <Native QM: spin-polarised exchange-correlation for open-shell Kohn-Sham (UKS), stage 5b>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Formulas and literature: qm_xc_spin.h. The point kernels (dual numbers, spin-polarised correlation, exchange by
 * spin scaling) are in qm_xc_spin_kernels.h since stage 6a (Nov 2026), shared with the device; this file keeps the
 * grid loops (V_xc, XC gradient) of the CPU path.
 *
 * Claude Generated (Nov 2026, stage 5b). AI-generated, machine-tested only.
 *
 * This program is free software under GPL-3.0
 */

#include "qm_xc_spin.h"
#include "qm_xc_spin_kernels.h"

#include <Eigen/Dense>
#include <fmt/format.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace qmxc {

XCResultSpin::XCResultSpin() = default;
XCResultSpin::XCResultSpin(const XCResultSpin&) = default;
XCResultSpin& XCResultSpin::operator=(const XCResultSpin&) = default;
XCResultSpin::~XCResultSpin() = default;

bool supportsSpinPolarised(const XCFunctional& f, std::string& why)
{
    for (const XCTerm& t : f.terms) {
        if (t.weight == 0.0) continue;
        switch (t.kernel) {
            case XCKernel::SlaterX:
            case XCKernel::PBE_X:
            case XCKernel::B88_X:
            case XCKernel::VWN5_C:
            case XCKernel::VWNRPA_C:
            case XCKernel::PW92_C:
            case XCKernel::PBE_C:
            case XCKernel::LYP_C:
            case XCKernel::GQC_X:
            case XCKernel::GQC_C:
                break;
            default:
                why = "no spin-polarised form of the kernel " + kernelName(t.kernel)
                    + " (open-shell Kohn-Sham: Slater, B88, PBE-X, VWN5, VWN-RPA, PW92, PBE-C, LYP, i.e. lda, pbe, b3lyp)";
                return false;
        }
    }
    return true;
}

bool evaluatePointSpin(const XCFunctional& f, bool gga, double rho_min, double ra, double rb, double saa, double sab,
                       double sbb, double& ex, double& ec, double v[5])
{
    // stage 6a (Nov 2026): the body lives in qm_xc_spin_kernels.h, shared with the device (cuda/qm_gpu_xc.cu)
    return kern::evaluatePointSpinTerms(f.terms.data(), static_cast<int>(f.terms.size()), gga, rho_min, ra, rb, saa, sab,
                                        sbb, ex, ec, v);
}


// ---------------------------------------------------------------------------------------------------------------
// GQC-Rxn-3c, spin-polarised (Claude Generated, Dec 2026; the form follows evaluate_b97m_rsh_xc_vxc of the repository
// jinzhezenggroup/gqc-rxn-3c, rxn3c_model.py, MIT licence). Per spin channel s with n = rho_s, S = sigma_ss, T = tau_s:
//   x2 = S / n^(8/3),  t = 2 T / n^(5/3),  w = (K - t)/(K + t),  u_c = g_c x2/(1 + g_c x2),
//   e_x,s  = C_x n^(4/3) F_erf(omega/(2 k_F)) g_x(w, u_x),     e_ss,s = rho_s eps_PW92(rho_s, zeta = 1) g_ss(w, u_ss);
// opposite spin: e_os = rho eps_PW92(rho, zeta) - sum_s rho_s eps_PW92(rho_s, 1), times g_os(w_os, u_os) with
//   x2_os = (x2_a + x2_b)/2,  w_os = (K (t_a + t_b) - 2 t_a t_b)/(K (t_a + t_b) + 2 t_a t_b).
// For rho_a = rho_b it equals the closed-shell kernel of qm_xc_kernels.h (ctest qm_gqc_uks_kernel). Host only.
// ---------------------------------------------------------------------------------------------------------------
namespace {

struct GQCChannel {
    double ex = 0.0, ss = 0.0;      ///< energy densities (exchange, same-spin correlation)
    double dex[3] = { 0, 0, 0 };    ///< d/d(n, S, T)
    double dss[3] = { 0, 0, 0 };
    double x2 = 0.0, t = 0.0;       ///< reduced variables and their derivatives
    double dx2[3] = { 0, 0, 0 };
    double dt[3] = { 0, 0, 0 };
    bool ok = false;
};

GQCChannel gqcChannel(double n, double S, double T, double rho_min)
{
    using namespace kern;
    GQCChannel c;
    if (!(n > rho_min)) return c;
    const double Tf = T > kMGGATauFloor ? T : kMGGATauFloor;
    double Sf = S > 0.0 ? S : 0.0;
    if (Sf > 8.0 * n * Tf) Sf = 8.0 * n * Tf;
    const Dual3 N = dvar(n, 0), SS = dvar(Sf, 1), TT = dvar(Tf, 2);
    const double K = 0.6 * ::cbrt(36.0 * kPi * kPi * kPi * kPi);
    const Dual3 n13 = dcbrt(N);
    const Dual3 n53 = N * n13 * n13;
    const Dual3 x2 = SS / (n53 * N);
    const Dual3 t = 2.0 * TT / n53;
    const Dual3 w = (K - t) / (K + t);
    const Dual3 ux = kGQC_gx * x2 / (1.0 + kGQC_gx * x2);
    const Dual3 uss = kGQC_gss * x2 / (1.0 + kGQC_gss * x2);
    const Dual3 kf = dcbrt(6.0 * kPi * kPi * N);
    const Dual3 a = kGQC_omega / (2.0 * kf);
    const double Cx = -0.75 * ::cbrt(6.0 / kPi);
    const Dual3 gx = 9.0 / 10.0 + (1944.0 / 961.0) * ux + (-3.0 / 19.0) * w + (1114.0 / 695.0) * w * ux
        + (210.0 / 649.0) * w * w + (57.0 / 23.0) * ux * ux;
    const Dual3 ex = Cx * N * n13 * gqcErfAttenuation(a) * gx;
    const Dual3 rs = dcbrt(3.0 / (4.0 * kPi) / N);
    const Dual3 eF = pw92GDual(rs, kPWF_A, kPWF_alpha1, kPWF_beta1, kPWF_beta2, kPWF_beta3, kPWF_beta4);
    const Dual3 gss = 57.0 / 839.0 + (157.0 / 53.0) * uss + (-1057.0 / 209.0) * w + (-4009.0 / 673.0) * w * w
        + (-1748.0 / 401.0) * uss * uss;
    const Dual3 ss = N * eF * gss;
    c.ex = ex.v;
    c.ss = ss.v;
    c.x2 = x2.v;
    c.t = t.v;
    for (int k = 0; k < 3; ++k) {
        c.dex[k] = ex.d[k];
        c.dss[k] = ss.d[k];
        c.dx2[k] = x2.d[k];
        c.dt[k] = t.d[k];
    }
    c.ok = true;
    return c;
}

}  // namespace

bool evaluatePointSpinMeta(const XCFunctional& f, double rho_min, double ra, double rb, double saa, double sbb, double ta,
                           double tb, double& ex, double& ec, double v[7])
{
    using namespace kern;
    ex = ec = 0.0;
    for (int k = 0; k < 7; ++k) v[k] = 0.0;
    if (!(ra + rb >= rho_min) || !(ra + rb > 0.0)) return false;
    double wx = 0.0, wc = 0.0;
    for (const XCTerm& t : f.terms) {
        if (t.kernel == XCKernel::GQC_X) wx += t.weight;
        if (t.kernel == XCKernel::GQC_C) wc += t.weight;
    }
    // reference threshold of the repository for a spin channel
    const double thr = 1.0e-13;
    const GQCChannel A = gqcChannel(ra, saa, ta, thr), B = gqcChannel(rb, sbb, tb, thr);
    // v layout: (ra, rb, saa, sab, sbb, ta, tb); channel index map (n, S, T) -> (0|1, 2|4, 5|6)
    const int idx[2][3] = { { 0, 2, 5 }, { 1, 4, 6 } };
    const GQCChannel* ch[2] = { &A, &B };
    for (int s = 0; s < 2; ++s) {
        if (!ch[s]->ok) continue;
        ex += wx * ch[s]->ex;
        ec += wc * ch[s]->ss;
        for (int k = 0; k < 3; ++k) v[idx[s][k]] += wx * ch[s]->dex[k] + wc * ch[s]->dss[k];
    }
    if (wc != 0.0 && A.ok && B.ok) {
        // opposite spin part
        using namespace kern::spin;
        const D5 RA = var(ra, 0), RB = var(rb, 1);
        const D5 rho = RA + RB;
        const D5 rs = dpow(3.0 / (4.0 * kPi * rho), 1.0 / 3.0);
        const D5 z = (RA - RB) / rho;
        const D5 one = cst(1.0);
        const D5 eTot = rho * pw92Spin(rs, z);
        const D5 eA = RA * pw92Spin(dpow(3.0 / (4.0 * kPi * RA), 1.0 / 3.0), one);
        const D5 eB = RB * pw92Spin(dpow(3.0 / (4.0 * kPi * RB), 1.0 / 3.0), one);
        const D5 eos = eTot - eA - eB;
        const double K = 0.6 * ::cbrt(36.0 * kPi * kPi * kPi * kPi);
        const double x2m = 0.5 * (A.x2 + B.x2);
        const double den = 1.0 + kGQC_gos * x2m;
        const double u = kGQC_gos * x2m / den, du_dx2m = kGQC_gos / (den * den);
        const double tsum = A.t + B.t, tprod = A.t * B.t;
        double wden = K * tsum + 2.0 * tprod;
        if (wden < 1.0e-30) wden = 1.0e-30;
        const double w = (K * tsum - 2.0 * tprod) / wden;
        const double dw_dta = -4.0 * K * B.t * B.t / (wden * wden), dw_dtb = -4.0 * K * A.t * A.t / (wden * wden);
        const double G = 1.0 + (-1037.0 / 492.0) * u + (2792.0 / 951.0) * w + (491.0 / 132.0) * w * w + (386.0 / 645.0) * u * u;
        const double dG_dw = 2792.0 / 951.0 + 2.0 * (491.0 / 132.0) * w;
        const double dG_du = -1037.0 / 492.0 + 2.0 * (386.0 / 645.0) * u;
        const double dG_dx2a = dG_du * du_dx2m * 0.5, dG_dx2b = dG_dx2a;
        const double dG_dta = dG_dw * dw_dta, dG_dtb = dG_dw * dw_dtb;
        ec += wc * eos.v * G;
        v[0] += wc * (eos.d[0] * G + eos.v * (dG_dx2a * A.dx2[0] + dG_dta * A.dt[0]));
        v[1] += wc * (eos.d[1] * G + eos.v * (dG_dx2b * B.dx2[0] + dG_dtb * B.dt[0]));
        v[2] += wc * eos.v * dG_dx2a * A.dx2[1];
        v[4] += wc * eos.v * dG_dx2b * B.dx2[1];
        v[5] += wc * eos.v * dG_dta * A.dt[2];
        v[6] += wc * eos.v * dG_dtb * B.dt[2];
    }
    return true;
}

void buildVxcSpin(const qmgrid::MolecularGrid& grid, const qmgrid::AOEvaluator& ao, const Matrix& Pa, const Matrix& Pb,
                  const XCFunctional& f, double rho_threshold, int threads, XCResultSpin& out, int block)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int n = ao.nbf();
    const int npts = grid.size();
    const bool gga = f.needsGradient();
    const bool meta = f.needsTau();  // GQC-Rxn-3c (Dec 2026): tau_a, tau_b and the v_tau term
    const Eigen::MatrixXd Pad_(Pa), Pbd_(Pb);
    const double rho_min = kern::effectiveThreshold(gga, rho_threshold);
    if (block < 1) block = 128;
    const int nblocks = (npts + block - 1) / block;
    // fixed chunk count (basis size only, two matrices per chunk): thread-count independent result
    const double mat_mb = 16.0 * double(n) * n / 1.0e6;
    const int nchunks = std::max(1, std::min({ 32, nblocks, static_cast<int>(128.0 / std::max(mat_mb, 1e-3)) }));
    std::vector<Eigen::MatrixXd> Vac(nchunks), Vbc(nchunks);
    std::vector<double> ex_c(nchunks, 0.0), ec_c(nchunks, 0.0), ne_c(nchunks, 0.0);
    std::vector<long> used_c(nchunks, 0);

#pragma omp parallel for schedule(dynamic, 1) num_threads(threads > 0 ? threads : 1)
    for (int c = 0; c < nchunks; ++c) {
        const int b0 = static_cast<int>((long long)nblocks * c / nchunks);
        const int b1 = static_cast<int>((long long)nblocks * (c + 1) / nchunks);
        Eigen::MatrixXd Va = Eigen::MatrixXd::Zero(n, n), Vb = Eigen::MatrixXd::Zero(n, n);
        double ex_sum = 0.0, ec_sum = 0.0, ne_sum = 0.0;
        long used = 0;
        qmgrid::AOBlock blk;
        Matrix ga, gb;
        for (int b = b0; b < b1; ++b) {
            const int begin = b * block;
            const int count = std::min(block, npts - begin);
            ao.evaluate(grid.points, begin, count, gga ? 1 : 0, blk);
            Vector ra, rb;
            qmgrid::densityOnBlock(blk, Pa, ra, gga ? &ga : nullptr);
            qmgrid::densityOnBlock(blk, Pb, rb, gga ? &gb : nullptr);
            Eigen::VectorXd wva = Eigen::VectorXd::Zero(count), wvb = Eigen::VectorXd::Zero(count);
            Eigen::VectorXd wta = Eigen::VectorXd::Zero(count), wtb = Eigen::VectorXd::Zero(count);
            Eigen::MatrixXd ua = Eigen::MatrixXd::Zero(count, 3), ub = Eigen::MatrixXd::Zero(count, 3);
            Vector taa = Vector::Zero(count), tbb = Vector::Zero(count);
            if (meta) {  // tau_s = 1/2 sum_k sum_mn P_s,mn d_k phi_m d_k phi_n
                const Eigen::MatrixXd dk[3] = { Eigen::MatrixXd(blk.dx), Eigen::MatrixXd(blk.dy), Eigen::MatrixXd(blk.dz) };
                for (int k = 0; k < 3; ++k) {
                    const Eigen::MatrixXd dPa = dk[k] * Pad_, dPb = dk[k] * Pbd_;
                    for (int q = 0; q < count; ++q) {
                        taa(q) += 0.5 * dk[k].row(q).dot(dPa.row(q));
                        tbb(q) += 0.5 * dk[k].row(q).dot(dPb.row(q));
                    }
                }
            }
            bool any = false;
            for (int q = 0; q < count; ++q) {
                const double w = grid.weights(begin + q);
                ne_sum += w * (ra(q) + rb(q));
                double saa = 0.0, sab = 0.0, sbb = 0.0;
                if (gga) {
                    saa = ga.row(q).squaredNorm();
                    sbb = gb.row(q).squaredNorm();
                    sab = ga.row(q).dot(gb.row(q));
                }
                double ex = 0.0, ec = 0.0, v[7] = { 0, 0, 0, 0, 0, 0, 0 };
                if (meta) {
                    if (!evaluatePointSpinMeta(f, rho_min, ra(q), rb(q), saa, sbb, taa(q), tbb(q), ex, ec, v)) continue;
                    wta(q) = 0.5 * w * v[5];
                    wtb(q) = 0.5 * w * v[6];
                } else if (!evaluatePointSpin(f, gga, rho_min, ra(q), rb(q), saa, sab, sbb, ex, ec, v))
                    continue;
                ex_sum += w * ex;
                ec_sum += w * ec;
                ++used;
                any = true;
                wva(q) = w * v[0];
                wvb(q) = w * v[1];
                if (gga)
                    for (int k = 0; k < 3; ++k) {
                        ua(q, k) = w * (2.0 * v[2] * ga(q, k) + v[3] * gb(q, k));
                        ub(q, k) = w * (2.0 * v[4] * gb(q, k) + v[3] * ga(q, k));
                    }
            }
            if (!any) continue;
            const Eigen::MatrixXd phi(blk.phi);
            if (!gga) {
                Va.noalias() += phi.transpose() * (wva.asDiagonal() * phi);
                Vb.noalias() += phi.transpose() * (wvb.asDiagonal() * phi);
                continue;
            }
            const Eigen::MatrixXd dx(blk.dx), dy(blk.dy), dz(blk.dz);
            // Y_s = (w v_rho_s / 2) phi + u_s . grad phi;  V_s += phi^T Y_s + Y_s^T phi
            Eigen::MatrixXd Ya = (0.5 * wva).asDiagonal() * phi;
            Ya.noalias() += ua.col(0).asDiagonal() * dx;
            Ya.noalias() += ua.col(1).asDiagonal() * dy;
            Ya.noalias() += ua.col(2).asDiagonal() * dz;
            Eigen::MatrixXd Yb = (0.5 * wvb).asDiagonal() * phi;
            Yb.noalias() += ub.col(0).asDiagonal() * dx;
            Yb.noalias() += ub.col(1).asDiagonal() * dy;
            Yb.noalias() += ub.col(2).asDiagonal() * dz;
            const Eigen::MatrixXd Xa = phi.transpose() * Ya, Xb = phi.transpose() * Yb;
            Va.noalias() += Xa;
            Va.noalias() += Xa.transpose();
            Vb.noalias() += Xb;
            Vb.noalias() += Xb.transpose();
            if (meta) {
                const Eigen::MatrixXd dk[3] = { dx, dy, dz };
                for (int k = 0; k < 3; ++k) {
                    Va.noalias() += dk[k].transpose() * (wta.asDiagonal() * dk[k]);
                    Vb.noalias() += dk[k].transpose() * (wtb.asDiagonal() * dk[k]);
                }
            }
        }
        Vac[c] = std::move(Va);
        Vbc[c] = std::move(Vb);
        ex_c[c] = ex_sum;
        ec_c[c] = ec_sum;
        ne_c[c] = ne_sum;
        used_c[c] = used;
    }
    Eigen::MatrixXd Va = Eigen::MatrixXd::Zero(n, n), Vb = Eigen::MatrixXd::Zero(n, n);
    out.ex = out.ec = out.nelec = 0.0;
    out.points_used = 0;
    for (int c = 0; c < nchunks; ++c) {  // chunk order: fixed summation order
        Va += Vac[c];
        Vb += Vbc[c];
        out.ex += ex_c[c];
        out.ec += ec_c[c];
        out.nelec += ne_c[c];
        out.points_used += used_c[c];
    }
    out.exc = out.ex + out.ec;
    out.Va = Matrix(0.5 * (Va + Va.transpose()));
    out.Vb = Matrix(0.5 * (Vb + Vb.transpose()));
    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

void buildXCGradientSpin(const qmgrid::MolecularGrid& grid, const qmgrid::AOEvaluator& ao, const Matrix& Pa,
                         const Matrix& Pb, const XCFunctional& f, double rho_threshold, int threads,
                         const std::vector<int>& bf_atom, int natoms, XCGradient& out, int block)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int n = ao.nbf();
    const int npts = grid.size();
    const bool gga = f.needsGradient();
    const bool meta = f.needsTau();
    const double rho_min = kern::effectiveThreshold(gga, rho_threshold);
    if (block < 1) block = 128;
    const int nblocks = (npts + block - 1) / block;
    const int nchunks = std::max(1, std::min(32, nblocks));
    const Eigen::MatrixXd Pad(Pa), Pbd(Pb);
    std::vector<Matrix> gbc(nchunks);
    std::vector<long> used_c(nchunks, 0);
    out.edens = Vector::Zero(npts);
    Matrix spoint = Matrix::Zero(npts, 3);

#pragma omp parallel for schedule(dynamic, 1) num_threads(threads > 0 ? threads : 1)
    for (int c = 0; c < nchunks; ++c) {
        const int b0 = static_cast<int>((long long)nblocks * c / nchunks);
        const int b1 = static_cast<int>((long long)nblocks * (c + 1) / nchunks);
        Matrix g = Matrix::Zero(natoms, 3);
        long used = 0;
        qmgrid::AOBlock blk;
        Matrix ga, gb;
        for (int b = b0; b < b1; ++b) {
            const int begin = b * block;
            const int count = std::min(block, npts - begin);
            ao.evaluate(grid.points, begin, count, gga ? 2 : 1, blk);
            Vector ra, rb;
            qmgrid::densityOnBlock(blk, Pa, ra, gga ? &ga : nullptr);
            qmgrid::densityOnBlock(blk, Pb, rb, gga ? &gb : nullptr);
            Eigen::VectorXd wv[2] = { Eigen::VectorXd::Zero(count), Eigen::VectorXd::Zero(count) };
            Eigen::VectorXd wt[2] = { Eigen::VectorXd::Zero(count), Eigen::VectorXd::Zero(count) };
            Eigen::MatrixXd u[2] = { Eigen::MatrixXd::Zero(count, 3), Eigen::MatrixXd::Zero(count, 3) };
            Eigen::MatrixXd dPs[2][3];  // (d_j phi) P_s, meta only
            Vector tau_s[2] = { Vector::Zero(count), Vector::Zero(count) };
            if (meta) {
                const Eigen::MatrixXd dk[3] = { Eigen::MatrixXd(blk.dx), Eigen::MatrixXd(blk.dy), Eigen::MatrixXd(blk.dz) };
                for (int s = 0; s < 2; ++s)
                    for (int k = 0; k < 3; ++k) {
                        dPs[s][k] = dk[k] * (s == 0 ? Pad : Pbd);
                        for (int q = 0; q < count; ++q) tau_s[s](q) += 0.5 * dk[k].row(q).dot(dPs[s][k].row(q));
                    }
            }
            bool any = false;
            for (int q = 0; q < count; ++q) {
                const double w = grid.weights(begin + q);
                double saa = 0.0, sab = 0.0, sbb = 0.0;
                if (gga) {
                    saa = ga.row(q).squaredNorm();
                    sbb = gb.row(q).squaredNorm();
                    sab = ga.row(q).dot(gb.row(q));
                }
                double ex = 0.0, ec = 0.0, v[7] = { 0, 0, 0, 0, 0, 0, 0 };
                if (meta) {
                    if (!evaluatePointSpinMeta(f, rho_min, ra(q), rb(q), saa, sbb, tau_s[0](q), tau_s[1](q), ex, ec, v)) continue;
                    wt[0](q) = 0.5 * w * v[5];
                    wt[1](q) = 0.5 * w * v[6];
                } else if (!evaluatePointSpin(f, gga, rho_min, ra(q), rb(q), saa, sab, sbb, ex, ec, v))
                    continue;
                out.edens(begin + q) = ex + ec;
                ++used;
                any = true;
                wv[0](q) = w * v[0];
                wv[1](q) = w * v[1];
                if (gga)
                    for (int k = 0; k < 3; ++k) {
                        u[0](q, k) = w * (2.0 * v[2] * ga(q, k) + v[3] * gb(q, k));
                        u[1](q, k) = w * (2.0 * v[4] * gb(q, k) + v[3] * ga(q, k));
                    }
            }
            if (!any) continue;
            const Eigen::MatrixXd phi(blk.phi), dx(blk.dx), dy(blk.dy), dz(blk.dz);
            Eigen::MatrixXd xx, xy, xz, yy, yz, zz;
            if (gga) {
                xx = blk.dxx;
                xy = blk.dxy;
                xz = blk.dxz;
                yy = blk.dyy;
                yz = blk.dyz;
                zz = blk.dzz;
            }
            Eigen::MatrixXd rowsum_all = Eigen::MatrixXd::Zero(count, 3);
            for (int s = 0; s < 2; ++s) {
                const Eigen::MatrixXd& Ps = s == 0 ? Pad : Pbd;
                Eigen::MatrixXd Zm = wv[s].asDiagonal() * phi;
                if (gga) {
                    Zm.noalias() += u[s].col(0).asDiagonal() * dx;
                    Zm.noalias() += u[s].col(1).asDiagonal() * dy;
                    Zm.noalias() += u[s].col(2).asDiagonal() * dz;
                }
                const Eigen::MatrixXd ZP = Zm * Ps;
                Eigen::MatrixXd T[3] = { dx.cwiseProduct(ZP), dy.cwiseProduct(ZP), dz.cwiseProduct(ZP) };
                if (gga) {
                    const Eigen::MatrixXd PhiP = phi * Ps;
                    const auto ux = u[s].col(0).asDiagonal(), uy = u[s].col(1).asDiagonal(), uz = u[s].col(2).asDiagonal();
                    T[0].noalias() += ((ux * xx) + (uy * xy) + (uz * xz)).cwiseProduct(PhiP);
                    T[1].noalias() += ((ux * xy) + (uy * yy) + (uz * yz)).cwiseProduct(PhiP);
                    T[2].noalias() += ((ux * xz) + (uy * yz) + (uz * zz)).cwiseProduct(PhiP);
                }
                if (meta) {  // tau: sum_j (w v_tau/2) d_k d_j phi_m (P_s d_j phi)_m
                    const auto wtd = wt[s].asDiagonal();
                    T[0].noalias() += wtd * (xx.cwiseProduct(dPs[s][0]) + xy.cwiseProduct(dPs[s][1]) + xz.cwiseProduct(dPs[s][2]));
                    T[1].noalias() += wtd * (xy.cwiseProduct(dPs[s][0]) + yy.cwiseProduct(dPs[s][1]) + yz.cwiseProduct(dPs[s][2]));
                    T[2].noalias() += wtd * (xz.cwiseProduct(dPs[s][0]) + yz.cwiseProduct(dPs[s][1]) + zz.cwiseProduct(dPs[s][2]));
                }
                for (int k = 0; k < 3; ++k) {
                    const Eigen::VectorXd colsum = T[k].colwise().sum().transpose();
                    for (int m = 0; m < n; ++m) g(bf_atom[m], k) += -2.0 * colsum(m);
                    rowsum_all.col(k) += T[k].rowwise().sum();
                }
            }
            for (int q = 0; q < count; ++q)
                for (int k = 0; k < 3; ++k) spoint(begin + q, k) = -2.0 * rowsum_all(q, k);
        }
        gbc[c] = std::move(g);
        used_c[c] = used;
    }
    out.basis = Matrix::Zero(natoms, 3);
    out.points_used = 0;
    for (int c = 0; c < nchunks; ++c) {
        out.basis += gbc[c];
        out.points_used += used_c[c];
    }
    out.points = Matrix::Zero(natoms, 3);
    for (int p = 0; p < npts; ++p)
        for (int k = 0; k < 3; ++k) out.points(grid.atom[p], k) -= spoint(p, k);
    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace qmxc
