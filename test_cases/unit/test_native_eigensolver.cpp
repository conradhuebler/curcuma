/*
 * test_native_eigensolver — validate the self-contained symmetric eigensolver
 * (curcuma::eigsolver::solveSymmetric, the `-eigensolver native` backend = Householder
 * tridiagonalization + Cuppen divide-and-conquer) against Eigen's SelfAdjointEigenSolver.
 *
 * Covers the cases the divide-and-conquer must get right:
 *   - random well-separated spectra (deep recursion, secular accuracy)
 *   - exact eigenvalue multiplicities and identity-like spectra (deflation)
 *   - tight clusters (deflation + Löwner/Gu-Eisenstat orthogonality)
 * Checks eigenvalues, reconstruction V·Λ·Vᵀ ≈ A, and orthonormality Vᵀ·V ≈ I.
 *
 * Exit code 0 = pass, 1 = fail (ctest).
 * Copyright (C) 2019 - 2026 Conrad Hübler. Claude Generated. GPL-3.0.
 */

#include <Eigen/Dense>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "src/core/energy_calculators/qm_methods/native_eigensolver.h"
#include "src/core/energy_calculators/qm_methods/avx512_product.h"

using Eigen::MatrixXd;
using Eigen::VectorXd;

static std::mt19937 rng(12345);

static MatrixXd randOrth(int n)
{
    MatrixXd M(n, n);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) M(i, j) = nd(rng);
    return Eigen::HouseholderQR<MatrixXd>(M).householderQ();
}

static MatrixXd fromSpectrum(const VectorXd& lam)
{
    const MatrixXd Q = randOrth(static_cast<int>(lam.size()));
    return Q * lam.asDiagonal() * Q.transpose();
}

static bool check(const char* name, const MatrixXd& A)
{
    const int n = static_cast<int>(A.rows());
    VectorXd ev;
    MatrixXd vc;
    if (!curcuma::eigsolver::solveSymmetric(A, ev, vc)) {
        std::printf("%-20s n=%4d  FAILED (solve)\n", name, n);
        return false;
    }
    Eigen::SelfAdjointEigenSolver<MatrixXd> es(A);
    const double scale = std::max(1.0, A.cwiseAbs().maxCoeff());
    const double de    = (ev - es.eigenvalues()).cwiseAbs().maxCoeff() / scale;
    const double recon = (vc * ev.asDiagonal() * vc.transpose() - A).cwiseAbs().maxCoeff() / scale;
    const double orth  = (vc.transpose() * vc - MatrixXd::Identity(n, n)).cwiseAbs().maxCoeff();

    const bool ok = (de < 1e-10) && (recon < 1e-11) && (orth < 1e-10);
    std::printf("%-20s n=%4d  d(eval)=%.2e recon=%.2e orth=%.2e  %s\n",
                name, n, de, recon, orth, ok ? "PASS" : "FAIL");
    return ok;
}

/// The solver with own kernels gives the same bits for every number of threads (the thread tests of the native QM gradients rely on it).
static bool checkThreads(int n)
{
#ifdef CURCUMA_AVX512_KERNEL
    if (std::getenv("CURCUMA_EIG_TRED2") || !curcuma::avx512::available<double>()) return true;
    const MatrixXd M = MatrixXd::Random(n, n), A = 0.5 * (M + M.transpose());
    VectorXd e1, e;
    MatrixXd v1, v;
    bool ok = curcuma::eigsolver::solveSymmetric(A, e1, v1, 1);
    for (int threads : { 2, 3, 4, 8 }) ok = ok && curcuma::eigsolver::solveSymmetric(A, e, v, threads) && e == e1 && v == v1;
    std::printf("%-20s n=%4d  1, 2, 3, 4, 8 threads bitwise  %s\n", "threads", n, ok ? "PASS" : "FAIL");
    return ok;
#else
    return n > 0;
#endif
}

int main()
{
    bool ok = true;
    std::normal_distribution<double> nd(0.0, 1.0);

    for (int n : {1, 2, 3, 5, 13, 40, 137, 300, 558}) {
        MatrixXd M(n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) M(i, j) = nd(rng);
        ok &= check("random", 0.5 * (M + M.transpose()));
    }
    { VectorXd l(8);  l << 1, 1, 1, 2, 2, 5, 5, 9;                 ok &= check("degenerate-mult", fromSpectrum(l)); }
    { VectorXd l(50); for (int i = 0; i < 50; ++i) l(i) = (i < 25) ? 3.0 : 7.0;
                                                                   ok &= check("two-clusters", fromSpectrum(l)); }
    { VectorXd l = VectorXd::Ones(60);                             ok &= check("identity-like", fromSpectrum(l)); }
    { VectorXd l(40); for (int i = 0; i < 40; ++i) l(i) = (i < 20) ? 1.0 + i * 1e-11 : 5.0 + (i - 20) * 1e-10;
                                                                   ok &= check("tight-clusters", fromSpectrum(l)); }
    { VectorXd l(200); for (int i = 0; i < 200; ++i) l(i) = double(i / 20);
                                                                   ok &= check("blocky-200", fromSpectrum(l)); }

    // above the size from which the solver in parts runs (100): clusters, and the levels of an ab-initio Fock matrix
    { VectorXd l(400); for (int i = 0; i < 400; ++i) l(i) = (i < 150) ? 1.0 + i * 1e-12 : 5.0 + (i - 150) * 1e-11;
                                                                   ok &= check("tight-clusters-400", fromSpectrum(l)); }
    { VectorXd l = VectorXd::Constant(250, -2.0);                  ok &= check("one-value-250", fromSpectrum(l)); }
    { VectorXd l(300); for (int i = 0; i < 300; ++i) l(i) = (i < 20) ? -2000.0 + i * 1e-7 : (i < 60) ? -11.0 + i * 1e-4 : -1.0 + 0.1 * (i - 60);
                                                                   ok &= check("core-levels-300", fromSpectrum(l)); }

    for (int n : { 114, 222, 450, 900 }) ok &= checkThreads(n);

    std::printf("\nOverall: %s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
