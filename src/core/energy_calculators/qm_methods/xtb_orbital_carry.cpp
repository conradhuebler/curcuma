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
 * Without a gap (30 kT, tested once per geometry with eigenvalues, then on the diagonals), after a failed step and every m_carry_max_age geometries the eigensolver runs.
 */

#include "xtb_native.h"

#include "avx512_product.h"
#include "host_lapack.h"

#include "src/core/units.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <new>
#include <numeric>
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

constexpr bool TR = true, NT = false;   // transposed or not
}

// C = alpha op(A) op(B); add: C += ..; upper: C symmetric or triangular, only its upper triangle is needed. K = avx512::BF16 allows factors
// with 8 bits. Own kernels where they beat MKL (avx512_product.h), else the BLAS behind Eigen.
template <class K, class MA, class MB, class MC>
void XTB::carryProduct(const MA& A, bool ta, const MB& B, bool tb, MC& C, bool upper, typename MC::Scalar alpha, bool add) const
{
    const int m = static_cast<int>(ta ? A.cols() : A.rows()), n = static_cast<int>(tb ? B.rows() : B.cols()), k = static_cast<int>(ta ? A.rows() : A.cols());
    if (!add) C.resize(m, n);
    if (avx512::available<K>()) {
        const auto run = [&](const std::function<void(int, int)>& f) { parallelStripes(effectiveIntraThreads(m_atomcount), f); };
        avx512::Packed<K> p;
        if (p.set(A.data(), A.outerStride(), ta, m, k, run) && p.multiply(B.data(), B.outerStride(), tb, n, C.data(), C.outerStride(), run, upper, alpha, add)) return;
        if (add) throw std::bad_alloc();
    }
    if (!add && upper) C.setZero();
    const int nb = upper ? 256 : n;
    for (int j = 0; j < n; j += nb) {
        const int w = std::min(nb, n - j), h = upper ? std::min(m, j + w) : m;
        auto c = C.block(0, j, h, w);
        const auto go = [&](const auto& a, const auto& b) { if (add) c.noalias() += alpha * a * b; else c.noalias() = alpha * a * b; };
        if (ta && tb) go(A.leftCols(h).transpose(), B.middleRows(j, w).transpose());
        else if (ta) go(A.leftCols(h).transpose(), B.middleCols(j, w));
        else if (tb) go(A.topRows(h), B.middleRows(j, w).transpose());
        else go(A.topRows(h), B.middleCols(j, w));
    }
}

// Largest (sign = 1) or smallest (-1) eigenvalue of the symmetric matrix G: block Krylov space of 32 columns, started from the unit
// vectors at the outermost diagonal elements. G needs only the products with blocks of vectors; error below 1 meV with 6 blocks
// for the highest and 9 for the lowest, measured on the GPU twin (edgeEigenvalue in cuda/xtb_gpu_context.cu).
template <class Mat>
double XTB::carryEdge(const Mat& G, int sign, int blocks) const
{
    const int m = static_cast<int>(G.rows()), k = std::min(32, m);
    blocks = std::min(blocks, m / k);
    std::vector<int> order(m);
    std::iota(order.begin(), order.end(), 0);
    std::partial_sort(order.begin(), order.begin() + k, order.end(), [&](int a, int b) { return sign * (G(a, a) - G(b, b)) > 0; });
    const MatrixXf Gf = G.template cast<float>();
    MatrixXf V = MatrixXf::Zero(m, k * blocks), W(m, k * blocks), Y;
    for (int i = 0; i < k; ++i) V(order[i], i) = 1.0f;
    for (int b = 0; b < blocks; ++b) {
        if (b > 0) {
            MatrixXf X = W.middleCols((b - 1) * k, k);
            for (int pass = 0; pass < 2; ++pass) X -= V.leftCols(b * k) * (V.leftCols(b * k).transpose() * X).eval();
            Eigen::HouseholderQR<MatrixXf> qr(X);
            V.middleCols(b * k, k) = qr.householderQ() * MatrixXf::Identity(m, k);
        }
        const MatrixXf X = V.middleCols(b * k, k);
        carryProduct<float>(Gf, NT, X, NT, Y);
        W.middleCols(b * k, k) = Y;
    }
    const MatrixXd H = (V.transpose() * W).template cast<double>();
    const Eigen::VectorXd e = Eigen::SelfAdjointEigenSolver<MatrixXd>(0.5 * (H + H.transpose()), Eigen::EigenvaluesOnly).eigenvalues();
    return sign > 0 ? e(e.size() - 1) : e(0);
}

/// The same with the blocks of atom pairs, cheaper steps: only where splitEigensolve() can run and every shell is s or p.
bool XTB::carryBySplit() const
{
    return m_carry_cpu && m_refine_max_angle > 0.0 && !openShell() && !m_gpu_scf && !m_external_eigensolver && m_scf_mode == ScfMode::Broyden && splitEigensolveAllowed()
        && std::all_of(m_basis.ang_sh.begin(), m_basis.ang_sh.end(), [](int l) { return l <= 1; });
}

bool XTB::carryWanted() const
{
    if (carryBySplit()) return false;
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
    m_carry_rest = 0.0;
    if (!carryWanted()) { m_carry_state = 0; return false; }
    const int n = m_basis.nao, no = static_cast<int>(m_carry_co.cols());
    LapClock clk;
    // M = C^T S C = U^T U, C <- C U^-1; in this order the occupied orbitals mix among themselves only
    MatrixXf C(n, n), SC(n, n), M = MatrixXf::Zero(n, n);
    C.leftCols(no) = m_carry_co.cast<float>();
    C.rightCols(n - no) = m_carry_cv;
    m_carry_sf = Eigen::Map<const MatrixXd>(m_S.data(), n, n).cast<float>();
    carryProduct<float>(m_carry_sf, NT, C, NT, SC);
    carryProduct<float>(C, TR, SC, NT, M, true);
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
// and the density in FP64; after the first late step S C_o is updated instead of computed. G_vv = C_v^T F C_v of the first step
// serves all of them: it only decides how fast the angles converge.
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
    const bool new_gvv = m_carry_steps == 0;           // C_v^T F C_v of the first step serves the whole SCF
    MatrixXf Cof = Co.cast<float>(), Ff;
    if (!late || new_gvv) Ff = Fm.cast<float>();
    clk.lap("to FP32");
    Mat T(n, no), X, Goo(no, no), M;
    if constexpr (late) carryProduct<double>(Fm, NT, Co, NT, T); else carryProduct<float>(Ff, NT, Cof, NT, T);
    clk.lap("F C_o");
    if constexpr (late) {
        if (kept) X.swap(m_carry_x);
        else carryProduct<double>(Sm, NT, Co, NT, X);
        carryProduct<double>(Co, TR, T, NT, Goo, true);
        if (!kept) carryProduct<double>(Co, TR, X, NT, M, true);
    } else {
        carryProduct<float>(m_carry_sf, NT, Cof, NT, X);
        carryProduct<float>(Cof, TR, T, NT, Goo, true);
        carryProduct<float>(Cof, TR, X, NT, M, true);
    }
    Goo.template triangularView<Eigen::StrictlyLower>() = Goo.transpose();
    clk.lap("S C_o, G_oo");
    if (new_gvv) {
        MatrixXf Tv(n, nv);
        carryProduct<float>(Ff, NT, Cv, NT, Tv);
        carryProduct<float>(Cv, TR, Tv, NT, m_carry_gvv, true);
        m_carry_gvv.triangularView<Eigen::StrictlyLower>() = m_carry_gvv.transpose();
        clk.lap("G_vv");
    }
    const MatrixXf& Gvv = m_carry_gvv;
    const Eigen::VectorXf go = Goo.diagonal().template cast<float>(), gv = Gvv.diagonal();
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    const double min_gap = std::max(30.0 * kT, 1.0e-3);
    if (!(gv.minCoeff() - go.maxCoeff() > min_gap)) return false;
    if (new_gvv) {   // the diagonal elements overestimate the gap: once per geometry the eigenvalues
        const double homo = carryEdge(Goo, 1, 5), lumo = carryEdge(Gvv, -1, 5);
        if (clk.on) std::fprintf(stderr, "CARRY gap %.5f Eh, from the diagonals %.5f\n", lumo - homo, static_cast<double>(gv.minCoeff() - go.maxCoeff()));
        clk.lap("gap");
        if (!(lumo - homo > min_gap)) return false;
    }
    carryProduct<Real>(X, NT, Goo, NT, T, false, Real(-1), true);
    MatrixXf A(nv, no);
    if constexpr (late) {
        const MatrixXf R = T.template cast<float>();
        carryProduct<float>(Cv, TR, R, NT, A);
    } else {
        carryProduct<float>(Cv, TR, T, NT, A);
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
    // two digits are enough here: bf16 factors, G_vv packed once
    using Half = avx512::BF16;
    static const bool half_ok = [] { const char* e = std::getenv("CURCUMA_CARRY_BF16"); return avx512::available<Half>() && !(e && *e == '0'); }();
    const auto run = [&](const std::function<void(int, int)>& f) { parallelStripes(effectiveIntraThreads(m_atomcount), f); };
    avx512::Packed<Half> Gp;
    const bool half = half_ok && Gp.set(Gvv.data(), nv, false, nv, nv, run);
    const auto apply = [&](const MatrixXf& v) {
        if (half && Gp.multiply(v.data(), nv, false, no, Ap.data(), nv, run)) {
            carryProduct<Half>(v, NT, Goof, NT, Ap, false, -1.0f, true);
            return;
        }
        carryProduct<float>(Gvv, NT, v, NT, Ap);
        carryProduct<float>(v, NT, Goof, NT, Ap, false, -1.0f, true);
    };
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
    carryProduct<float>(Cv, NT, th, NT, Dc);
    if (max_theta > 1.0e-3) {       // C_v theta theta^T / 2 with the old C_v
        const MatrixXf B = Cof + 0.5f * Dc;
        carryProduct<float>(B, NT, th, TR, Cv, false, -1.0f, true);
    } else {
        carryProduct<float>(Cof, NT, th, TR, Cv, false, -1.0f, true);
    }
    clk.lap("rotation");
    // Small rotation of orthonormal orbitals: C_o^T S C_o - 1 = theta^T theta. Restore the norms only, C_i (1 - t_i / 2); the elements
    // between different orbitals are at most max t. Allowed while their sum over the steps is below 1e-4 max|dq|.
    MatrixXf E;                    // C_o^T S C_o - 1 after the rotation
    bool norms_only = false;
    if (kept && norm2 > 1.0e-11) {
        const Eigen::VectorXf t = th.colwise().squaredNorm();
        norms_only = m_carry_rest + t.maxCoeff() < 1.0e-4 * m_carry_dq;
        if (clk.on) std::fprintf(stderr, "CARRY norms: max|dq| %.3g t %.3g rest %.3g %d\n", m_carry_dq, static_cast<double>(t.maxCoeff()), m_carry_rest, norms_only);
        if (norms_only) {
            m_carry_rest += t.maxCoeff();
            for (int i = 0; i < no; ++i) Dc.col(i) -= 0.5f * t(i) * (Cof.col(i) + Dc.col(i));
        }
    }
    if (!kept || (norm2 > 1.0e-11 && !norms_only)) {
        carryProduct<float>(th, TR, th, NT, E, true);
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
            if (bound > 1.0e-5f) carryProduct<float>(E, NT, E, NT, Q, false, -0.375f, true);
            Cof += Dc;
            carryProduct<float>(Cof, NT, Q, NT, Dc, false, -1.0f, true);
            if (late && bound > 1.0e-9f) {
                MatrixXf QG(no, no);
                carryProduct<float>(Q, NT, Goof, NT, QG);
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
    Mat P(n, n);
    if constexpr (late) carryProduct<double>(Co, NT, Co, TR, P, true, 2.0);
    else { Cof = Co.cast<float>(); carryProduct<float>(Cof, NT, Cof, TR, P, true, 2.0f); }
    carrySymmetric(P, m_wfn.P);
    clk.lap("density");
    m_carry_exact = late && max_theta < 1.0e-3 && Dc.size() > 0;
    if constexpr (late) {
        m_carry_goo = std::move(Goo);
        if (Dc.size() > 0 && max_theta < 1.0e-3) {   // S C_o follows the change of C_o
            MatrixXf SD(n, no);
            carryProduct<float>(m_carry_sf, NT, Dc, NT, SD);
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
    if (carryBySplit()) { m_carry_state = 0; m_carry_steps = m_refine_age > 0 ? m_refine_steps : 0; return; }
    const int n = m_basis.nao;
    const long nel = std::lround(m_wfn.nocc);
    const bool used = m_carry_used;
    m_carry_active = m_carry_used = false;
    m_carry_x.resize(0, 0);
    m_carry_sf.resize(0, 0);
    if (!converged || n < m_carry_min_nao || openShell() || m_pbc || nel % 2 != 0) { m_carry_state = 0; return; }
    const int no = static_cast<int>(nel / 2);
    if (used) {
        MatrixXd CG, W;
        carryProduct<double>(m_carry_co, NT, m_carry_goo, NT, CG);
        carryProduct<double>(CG, NT, m_carry_co, TR, W, true, 2.0);
        carrySymmetric(W, m_wfn.W);
        m_wfn.W_valid = true;
        m_wfn.C.resize(0, 0);   // made on demand by carryEigenvectors()
        m_carry_pending = true;
        return;
    }
    carryEigenvectors();   // after refineStep() the orbitals are not made yet
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (m_wfn.C.rows() != n || m_wfn.C.cols() != n || no <= 0 || no >= n
        || !(m_wfn.eps(no) - m_wfn.eps(no - 1) > std::max(30.0 * kT, 1.0e-3))) { m_carry_state = 0; return; }   // no gap: no attempt next time
    m_carry_co = m_wfn.C.leftCols(no);
    m_carry_cv = m_wfn.C.rightCols(n - no).cast<float>();
    m_carry_state = 1;
    m_carry_age = 0;
}

void XTB::carryEigenvectors(bool orbitals)
{
    completeOrbitals();
    if (!m_carry_pending) return;
    if (refineEigenvectors(orbitals)) { if (orbitals) m_carry_pending = false; return; }   // xtb_eigen_split.cpp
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
