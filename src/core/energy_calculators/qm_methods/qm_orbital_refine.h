/*
 * <Native QM: SCF iteration by a rotation of the occupied orbitals instead of a full diagonalisation>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 *
 * Claude Generated (Dec 2026). -qm.scf_refine, closed-shell host loop (qm_scf.cpp). Same idea as XTB::refineStep(), dense and in the
 * orthonormal basis: near convergence the orbitals C_o, C_v of the last iteration nearly diagonalise the new Fock matrix, so with U = X^-1 C
 *     H_oo = U_o^T F' U_o   (FP64, diagonalised: m x m, m occupied orbitals; core and valence levels are therefore treated exactly)
 *     R = F' U_o - U_o H_oo,  T = U_v^T R,  theta_ki = -T_ki / (e_k - e_i),  U_o <- orth(U_o + U_v theta)
 * One rotation per SCF iteration: up to four on the same F' gave the same iteration counts and energies for twice the time. F' U_o is formed as X^T (F (X U_o)), so X^T F X
 * and the virtual orbitals of the new matrix are never made. U_v is FP32: it only sets the direction, R is FP64 and zero at the solution.
 */
#pragma once

#include "src/core/curcuma_logger.h"

#include <Eigen/Dense>
#include <fmt/core.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <type_traits>
#include <vector>

namespace {

/// C (+)= op(A) B for column blocks on `threads` OpenMP threads (gemmThreaded for any scalar).
template <typename M> M productThreaded(const M& A, bool transA, const M& B, int threads)
{
    const int n = static_cast<int>(B.cols());
    M C(transA ? A.cols() : A.rows(), n);
    const int nb = std::max(1, std::min(threads, n / 8));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nb)
#endif
    for (int t = 0; t < nb; ++t) {
        const int c0 = static_cast<int>((long)n * t / nb), nc = static_cast<int>((long)n * (t + 1) / nb) - c0;
        if (nc <= 0) continue;
        if (transA) C.middleCols(c0, nc).noalias() = A.transpose() * B.middleCols(c0, nc);
        else C.middleCols(c0, nc).noalias() = A * B.middleCols(c0, nc);
    }
    return C;
}

struct OrbitalRefine {
    bool enabled = false;
    bool ready = false;            // Uo, Uv, ev belong to the last iteration
    bool last = false;             // the last iteration was a rotation: C has occupied columns only
    int steps = 0, refused = 0;
    double max_angle = 0.003;      // largest |theta_ki| accepted. The virtual orbitals and energies stay those of the last diagonalisation:
                                   // from 0.1 on, iodomethane needed 27 instead of 17 iterations, from 0.01 and 0.003 on 17
    double min_gap = 0.02;         // Eh
    double angle = 0.0;            // of the last call
    Eigen::MatrixXd X, Uo;
    Eigen::MatrixXf Uv;
    Eigen::VectorXd ev;

    explicit OrbitalRefine(bool on) : enabled(on) {}

    void report() const
    {
        if (enabled && CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM: {} iterations by rotation of the orbitals; {} refused", steps, refused));
    }

    /// Orbitals of a full diagonalisation, C = X U; U = X^T S C.
    void take(const Eigen::MatrixXd& SX, const Eigen::MatrixXd& C, const Eigen::VectorXd& eps, int m, int threads)
    {
        last = false;
        ready = enabled && m > 0 && m < C.cols();
        if (!ready) return;
        const Eigen::MatrixXd U = productThreaded<Eigen::MatrixXd>(SX, true, C, threads);
        Uo = U.leftCols(m);
        Uv = U.rightCols(U.cols() - m).cast<float>();
        ev = eps.tail(U.cols() - m);
    }

    /// The angles follow the last density change: near 0.003 at dP / sqrt(m) = 0.011 (caffeine, Br2). Above 0.015 the step would be refused.
    bool worthTrying(double last_dP) const { return ready && last_dP <= 0.015 * std::sqrt(static_cast<double>(Uo.cols())); }

    /// One iteration with the Fock matrix F (AO basis). Co: occupied orbitals (AO), eo: their energies. false: diagonalise.
    bool step(const Eigen::MatrixXd& F, Eigen::MatrixXd& Co, Eigen::VectorXd& eo, int threads)
    {
        if (!enabled || !ready) return false;
        const int m = static_cast<int>(Uo.cols()), nv = static_cast<int>(Uv.cols());
        const auto mul = [threads](const auto& A, bool transA, const auto& B) {
            return productThreaded<Eigen::Matrix<typename std::decay_t<decltype(A)>::Scalar, Eigen::Dynamic, Eigen::Dynamic>>(A, transA, B, threads);
        };
        Eigen::MatrixXd FU = mul(X, true, mul(F, false, mul(X, false, Uo)));
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(mul(Uo, true, FU));
        if (es.info() != Eigen::Success) return refuse();
        eo = es.eigenvalues();
        if (!(ev(0) - eo(m - 1) > min_gap)) return refuse();
        Eigen::MatrixXd U = mul(Uo, false, es.eigenvectors());
        FU = mul(FU, false, es.eigenvectors());
        const Eigen::MatrixXf R = (FU - U * eo.asDiagonal()).cast<float>();
        Eigen::MatrixXf theta = mul(Uv, true, R);
        for (int i = 0; i < m; ++i)
            for (int k = 0; k < nv; ++k) theta(k, i) /= static_cast<float>(eo(i) - ev(k));
        angle = theta.cwiseAbs().maxCoeff();
        if (!(angle <= max_angle) || !theta.allFinite()) return refuse();
        U += mul(Uv, false, theta).template cast<double>();
        // orthonormal in FP64: U^T U = L L^T, U <- U L^-T
        const Eigen::LLT<Eigen::MatrixXd> llt(mul(U, true, U));
        if (llt.info() != Eigen::Success) return refuse();
        const Eigen::MatrixXd inv = llt.matrixU().solve(Eigen::MatrixXd::Identity(m, m));
        U = mul(U, false, inv);
        // the virtual orbitals follow: orthogonal to U
        const Eigen::MatrixXf Uf = U.cast<float>();
        Uv -= mul(Uf, false, mul(Uf, true, Uv));
        Co = mul(X, false, U);
        Uo = std::move(U);
        ++steps;
        last = true;
        return true;
    }

private:
    bool refuse()
    {
        ready = false;
        ++refused;
        return false;
    }
};

} // namespace
