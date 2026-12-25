/*
 * <Native GFN1/GFN2: orbitals of the previous geometry instead of eigensolves on the CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). CPU counterpart of carryOrbitals, solveAngles and pseudoDiagStepOcc64 in cuda/xtb_gpu_context.cu.
 *
 * Between two MD steps, and between two SCF iterations, the Fock matrix changes little. The density needs the occupied
 * orbitals C_o only (FP64); the virtual ones C_v (FP32) just span the space into which C_o can rotate. One step:
 *
 *   G_oo  = C_o^T F C_o,  R = F C_o - S C_o G_oo                      residual, removes any overlap of C_v and C_o as well
 *   G_vv theta - theta G_oo = - C_v^T R                               rotation angles, conjugate gradients, FP32
 *   C_v <- C_v - C_o theta^T,  C_v <- C_v - 1/2 C_v theta theta^T     orthonormal to second order
 *   C_o <- (C_o + C_v theta) U^-1,  U^T U = C_o^T S C_o + theta^T theta
 *
 * At the fixed point theta = 0 means R = 0 in FP64: the density is that of the full eigensolve. The orbitals are not
 * eigenvectors (G_oo is not diagonal), the energy-weighted density is therefore W = 2 C_o G_oo C_o^T. carryEigenvectors()
 * diagonalises G_oo and G_vv when somebody asks for orbitals or orbital energies.
 *
 * Without a gap (30 kT, tested on the diagonals), after a failed step and every m_carry_max_age geometries the eigensolver runs.
 */

#include "xtb_native.h"

#include "host_lapack.h"

#include "src/core/units.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <type_traits>

namespace curcuma::xtb {

using Eigen::MatrixXd;
using Eigen::MatrixXf;

namespace {
struct LapClock {   // CURCUMA_CARRY_TRACE=1: time of each part of a step
    bool on = std::getenv("CURCUMA_CARRY_TRACE") != nullptr;
    std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
    void lap(const char* what)
    {
        if (!on) return;
        const auto now = std::chrono::steady_clock::now();
        std::fprintf(stderr, "CARRY %-12s %7.1f ms\n", what, std::chrono::duration<double, std::milli>(now - t).count());
        t = now;
    }
};

// Upper triangle of A^T B for a symmetric product, by block columns
template <typename Mat>
void upperProduct(const Mat& A, const Mat& B, Mat& out)
{
    const int m = static_cast<int>(A.cols()), nb = 256;
    out.resize(m, m);
    for (int j = 0; j < m; j += nb) {
        const int w = std::min(nb, m - j);
        out.block(0, j, j + w, w).noalias() = A.leftCols(j + w).transpose() * B.middleCols(j, w);
    }
}
}

bool XTB::carryWanted() const
{
    const int n = m_basis.nao, no = static_cast<int>(m_carry_co.cols());
    return m_carry_cpu && m_carry_state != 0 && m_carry_age < m_carry_max_age && n >= m_carry_min_nao && !openShell() && !spinPolActive()
        && !m_pbc && !m_gpu_scf && !m_external_eigensolver && m_eigensolver == "mkl" && m_scf_mode == ScfMode::Broyden && !m_force_h0_guess
        && no > 0 && no < n && 2 * no == std::lround(m_wfn.nocc) && m_carry_co.rows() == n && m_carry_cv.rows() == n && m_carry_cv.cols() == n - no;
}

bool XTB::carryBegin()
{
    m_carry_used = m_carry_active = false;
    m_carry_steps = 0;
    m_carry_x.resize(0, 0);
    if (!carryWanted()) { m_carry_state = 0; return false; }
    const int n = m_basis.nao, no = static_cast<int>(m_carry_co.cols());
    LapClock clk;
    // M = C^T S C = U^T U, C <- C U^-1; in this order the occupied orbitals mix among themselves only
    MatrixXf C(n, n), SC(n, n), M = MatrixXf::Zero(n, n);
    C.leftCols(no) = m_carry_co.cast<float>();
    C.rightCols(n - no) = m_carry_cv;
    m_carry_sf = Eigen::Map<const MatrixXd>(m_S.data(), n, n).cast<float>();
    SC.noalias() = m_carry_sf * C;
    upperProduct(C, SC, M);
    Eigen::LLT<Eigen::Ref<MatrixXf>, Eigen::Upper> llt(M);
    if (llt.info() != Eigen::Success) { m_carry_state = 0; return false; }
    M.triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(C);
    m_carry_co = C.leftCols(no).cast<double>();
    m_carry_cv = C.rightCols(n - no);
    m_carry_active = true;
    ++m_carry_age;
    clk.lap("new S");
    return true;
}

// Full symmetric row-major matrix from the upper triangle of a column-major one, in tiles.
template <typename Real>
void XTB::carrySymmetric(const Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>& U, Matrix& out)
{
    const int n = static_cast<int>(U.rows()), nb = 64, blocks = (n + nb - 1) / nb;
    out.resize(n, n);
    parallelStripes(effectiveIntraThreads(m_atomcount), [&](int tid, int nth) {
        for (int bj = tid; bj < blocks; bj += nth)
            for (int bi = 0; bi <= bj; ++bi)
                for (int j = bj * nb; j < std::min(n, (bj + 1) * nb); ++j)
                    for (int i = bi * nb; i < std::min(j + 1, (bi + 1) * nb); ++i) {
                        const double v = U(i, j);
                        out(i, j) = v;
                        out(j, i) = v;
                    }
    });
}

// Early iterations (Real = float): everything in FP32, never the last step. Late ones (Real = double): F C_o, G_oo, the residual
// and the density in FP64; after the first late step S C_o is updated instead of computed and G_vv is kept, because both change
// with theta and the change of F, which are small there.
template <typename Real>
bool XTB::carryStepT(const Matrix& F, const Matrix& S)
{
    using Mat = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
    constexpr bool late = std::is_same_v<Real, double>;
    const int n = m_basis.nao, no = static_cast<int>(m_carry_co.cols()), nv = n - no;
    LapClock clk;
    // F and S are symmetric: the row-major storage read as column-major is the matrix itself
    const Eigen::Map<const MatrixXd> Fm(F.data(), n, n), Sm(S.data(), n, n);
    MatrixXd& Co = m_carry_co;
    MatrixXf& Cv = m_carry_cv;
    const bool kept = late && m_carry_x.rows() == n;   // S C_o and G_vv of the previous late step
    if (!kept && m_carry_sf.rows() != n) m_carry_sf = Sm.cast<float>();
    MatrixXf Cof = Co.cast<float>(), Ff;
    if (!kept) Ff = Fm.cast<float>();
    clk.lap("to FP32");
    Mat T(n, no), X, Goo(no, no), M;
    if constexpr (late) T.noalias() = Fm * Co; else T.noalias() = Ff * Cof;
    clk.lap("F C_o");
    if constexpr (late) {
        if (kept) X.swap(m_carry_x);
        else X.noalias() = Sm * Co;
        upperProduct(Co, T, Goo);
        if (!kept) upperProduct(Co, X, M);
    } else {
        X.noalias() = m_carry_sf * Cof;
        upperProduct(Cof, T, Goo);
        upperProduct(Cof, X, M);
    }
    Goo.template triangularView<Eigen::StrictlyLower>() = Goo.transpose();
    clk.lap("S C_o, G_oo");
    if (!kept) {
        MatrixXf Tv(n, nv);
        Tv.noalias() = Ff * Cv;
        m_carry_gvv.resize(nv, nv);
        m_carry_gvv.noalias() = Cv.transpose() * Tv;
        clk.lap("G_vv");
    }
    const MatrixXf& Gvv = m_carry_gvv;
    const Eigen::VectorXf go = Goo.diagonal().template cast<float>(), gv = Gvv.diagonal();
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (!(gv.minCoeff() - go.maxCoeff() > std::max(30.0 * kT, 1.0e-3))) return false;
    T.noalias() -= X * Goo;
    MatrixXf A(nv, no);
    if constexpr (late) {
        const MatrixXf R = T.template cast<float>();
        A.noalias() = Cv.transpose() * R;
    } else {
        A.noalias() = Cv.transpose() * T;
    }
    clk.lap("residual");

    // Angles: conjugate gradients on G_vv theta - theta G_oo = -A with the diagonal as preconditioner
    const MatrixXf Goof = Goo.template cast<float>();
    MatrixXf r(nv, no), p(nv, no), Ap(nv, no), th(nv, no);
    // z = r / D is not stored
    double start = 0.0, rz = 0.0;
    for (int i = 0; i < no; ++i) {
        const auto d = gv.array() - go(i);
        th.col(i) = -(A.col(i).array() / d).matrix();
        start -= A.col(i).dot(th.col(i));
    }
    const auto apply = [&](const MatrixXf& v) { Ap.noalias() = Gvv * v; Ap.noalias() -= v * Goof; };
    apply(th);
    for (int i = 0; i < no; ++i) {
        const auto d = gv.array() - go(i);
        r.col(i) = -A.col(i) - Ap.col(i);
        p.col(i) = (r.col(i).array() / d).matrix();
        rz += r.col(i).dot(p.col(i));
    }
    int it = 0;
    for (; it < 12 && rz > m_carry_cg_tol * m_carry_cg_tol * start && rz > 0.0; ++it) {
        apply(p);
        double pA = 0.0, next = 0.0;
        for (int i = 0; i < no; ++i) pA += p.col(i).dot(Ap.col(i));
        if (!(pA > 0.0)) return false;   // no gap in this direction
        const float alpha = static_cast<float>(rz / pA);
        for (int i = 0; i < no; ++i) {
            const auto d = gv.array() - go(i);
            th.col(i) += alpha * p.col(i);
            r.col(i) -= alpha * Ap.col(i);
            next += (r.col(i).array().square() / d).sum();
        }
        const float beta = static_cast<float>(next / rz);
        for (int i = 0; i < no; ++i) p.col(i) = (r.col(i).array() / (gv.array() - go(i))).matrix() + beta * p.col(i);
        rz = next;
    }
    const double max_theta = th.cwiseAbs().maxCoeff(), norm2 = th.squaredNorm();
    clk.lap("angles");
    if (clk.on) std::fprintf(stderr, "CARRY %s angles: %d products, max %.3g, sum of squares %.3g\n", late ? "late" : "early", it + 1, max_theta, norm2);
    if (!(max_theta < 0.3)) return false;

    // Rotation
    MatrixXf Dc(n, no);
    Dc.noalias() = Cv * th;
    Cv.noalias() -= Cof * th.transpose();
    if (max_theta > 1.0e-3) Cv.noalias() -= (0.5f * Dc) * th.transpose();   // C_v theta theta^T / 2 with the old C_v
    clk.lap("rotation");
    MatrixXf E;                    // C_o^T S C_o - 1 after the rotation
    if (!kept || norm2 > 1.0e-11) {
        E = MatrixXf::Zero(no, no);
        E.selfadjointView<Eigen::Upper>().rankUpdate(th.transpose());
        if (!kept) {
            M.diagonal().array() -= Real(1);
            E.triangularView<Eigen::Upper>() += M.template cast<float>();
        }
        E.triangularView<Eigen::StrictlyLower>() = E.transpose();
    }
    MatrixXf Q;                    // C_o (1 + E)^(-1/2) = C_o - C_o Q
    if (E.size() > 0) {
        const float bound = E.cwiseAbs().colwise().sum().maxCoeff();
        if (clk.on) std::fprintf(stderr, "CARRY |E| <= %.3g\n", static_cast<double>(bound));
        if (bound < (late ? 1.0e-3f : 3.0e-2f)) {
            Q = 0.5f * E;
            if (bound > 1.0e-5f) Q.noalias() -= (0.375f * E) * E;
            Cof += Dc;
            Dc.noalias() -= Cof * Q;
            if (late && bound > 1.0e-9f) {
                MatrixXf QG(no, no);
                QG.noalias() = Q * Goof;
                Goo -= (QG + QG.transpose()).template cast<Real>();
            }
        } else {
            Co += Dc.cast<double>();
            MatrixXd Md = E.cast<double>();
            Md.diagonal().array() += 1.0;
            Eigen::LLT<Eigen::Ref<MatrixXd>, Eigen::Upper> llt(Md);
            if (llt.info() != Eigen::Success) return false;
            Md.triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(Co);
            Dc.resize(0, 0);
        }
    }
    if (Dc.size() > 0) Co += Dc.cast<double>();
    clk.lap("orthonormal");

    m_wfn.eps.resize(n);
    m_wfn.eps.head(no) = Goo.diagonal().template cast<double>();
    m_wfn.eps.tail(nv) = gv.cast<double>();
    m_wfn.focc = Eigen::VectorXd::Zero(n);
    m_wfn.focc.head(no).setConstant(2.0);
    Mat P = Mat::Zero(n, n);
    if constexpr (late) P.template selfadjointView<Eigen::Upper>().rankUpdate(Co, 2.0);
    else { Cof = Co.cast<float>(); P.template selfadjointView<Eigen::Upper>().rankUpdate(Cof, 2.0f); }
    carrySymmetric(P, m_wfn.P);
    clk.lap("density");
    m_carry_exact = late && max_theta < 1.0e-3 && Dc.size() > 0;
    if constexpr (late) {
        m_carry_goo = std::move(Goo);
        if (Dc.size() > 0 && max_theta < 1.0e-3) {   // S C_o follows the change of C_o
            MatrixXf SD(n, no);
            SD.noalias() = m_carry_sf * Dc;
            X += SD.cast<double>();
            m_carry_x = std::move(X);
        } else {
            m_carry_x.resize(0, 0);
        }
        clk.lap("S C_o update");
    } else {
        m_carry_x.resize(0, 0);
    }
    m_carry_used = true;
    ++m_carry_steps;
    return true;
}

bool XTB::carryStep(const Matrix& F, const Matrix& S)
{
    m_carry_used = false;
    if (!m_carry_active) return false;
    return m_eig_fp32 ? carryStepT<float>(F, S) : carryStepT<double>(F, S);
}

void XTB::carryEnd(bool converged)
{
    if (!m_carry_cpu) return;
    const int n = m_basis.nao;
    const long nel = std::lround(m_wfn.nocc);
    const bool used = m_carry_used;
    m_carry_active = m_carry_used = false;
    m_carry_x.resize(0, 0);
    m_carry_sf.resize(0, 0);
    if (!converged || n < m_carry_min_nao || openShell() || m_pbc || nel % 2 != 0) { m_carry_state = 0; return; }
    const int no = static_cast<int>(nel / 2);
    if (used) {
        const MatrixXd CG = m_carry_co * m_carry_goo;
        MatrixXd W(n, n);
        W.noalias() = 2.0 * CG * m_carry_co.transpose();
        m_wfn.W = W;
        m_wfn.W_valid = true;
        m_wfn.C.resize(0, 0);   // made on demand by carryEigenvectors()
        m_carry_pending = true;
        return;
    }
    m_carry_pending = false;
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (m_wfn.C.rows() != n || m_wfn.C.cols() != n || no <= 0 || no >= n
        || !(m_wfn.eps(no) - m_wfn.eps(no - 1) > std::max(30.0 * kT, 1.0e-3))) { m_carry_state = 0; return; }   // no gap: no attempt next time
    m_carry_co = m_wfn.C.leftCols(no);
    m_carry_cv = m_wfn.C.rightCols(n - no).cast<float>();
    m_carry_state = 1;
    m_carry_age = 0;
}

void XTB::carryEigenvectors()
{
    if (!m_carry_pending) return;
    m_carry_pending = false;
    const int n = static_cast<int>(m_carry_co.rows()), no = static_cast<int>(m_carry_co.cols()), nv = n - no;
    const int threads = effectiveIntraThreads(m_atomcount);
    MklThreadScope blas(threads);
    MatrixXd Uo = m_carry_goo;
    MatrixXf Uv = m_carry_gvv;     // one of an earlier iteration: LUMO about 1e-5 Eh off
    if (m_F.rows() == n) {
        const Eigen::Map<const MatrixXd> Fm(m_F.data(), n, n);
        MatrixXd T(n, no);
        T.noalias() = Fm * m_carry_co;
        Uo.noalias() = m_carry_co.transpose() * T;
        const MatrixXf Ff = Fm.cast<float>();
        MatrixXf Tv(n, nv);
        Tv.noalias() = Ff * m_carry_cv;
        Uv.noalias() = m_carry_cv.transpose() * Tv;
    }
    const MatrixXd Go = Uo;
    const MatrixXf Gv = Uv;
    Eigen::VectorXd eo(no);
    Eigen::VectorXf ev(nv);
    if (!curcuma::hostlapack::available() || !curcuma::hostlapack::syevd(no, Uo.data(), eo.data(), threads)
        || !curcuma::hostlapack::syevd(nv, Uv.data(), ev.data(), threads)) {
        Eigen::SelfAdjointEigenSolver<MatrixXd> o(Go);
        Eigen::SelfAdjointEigenSolver<MatrixXf> v(Gv);
        Uo = o.eigenvectors(); eo = o.eigenvalues();
        Uv = v.eigenvectors(); ev = v.eigenvalues();
    }
    MatrixXd C(n, n);
    C.leftCols(no).noalias() = m_carry_co * Uo;
    const MatrixXf Cv = m_carry_cv * Uv;
    C.rightCols(nv) = Cv.cast<double>();
    m_wfn.C = C;
    m_wfn.eps.resize(n);
    m_wfn.eps << eo, ev.cast<double>();
    m_mo = m_wfn.C;
    m_energies = m_wfn.eps;
}

} // namespace
