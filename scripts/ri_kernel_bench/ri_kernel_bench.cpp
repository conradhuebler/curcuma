/*
 * Copyright (C) 2026 Conrad Huebler <Conrad.Huebler@gmx.net>
 *
 * ri_kernel_bench.cpp - standalone micro-benchmark of the CPU RI-JK J/K build (RIJK::build, stored packed FP64
 * tensor). Claude Generated (Nov 2026), not part of the CMake build.
 *
 * Mathematics (identical in every kernel, only the order of operations differs):
 *   B: naux rows, each the packed lower triangle of a symmetric n x n matrix B^q, column p(m,k) = m(m+1)/2 + k.
 *   V: n x r density factor (P = V V^T).
 *   X^q = B^q V,  g_q = sum_k v_k . X^q_k = Tr(B^q P),  J = sum_q g_q B^q,  K = sum_q X^q X^q^T.
 *
 * Kernels:
 *   classic   the loop of RIJK::build (memcpy of the packed row into the upper triangle of a full n x n F,
 *             Eigen selfadjointView * V = dsymm, J += g row per fit row, SYRK per batch of nq rows)
 *   classic+Jend  classic with the J accumulation removed from the row loop and done afterwards as J = B^T g
 *             (column chunks, every chunk sums q in order)
 *   classic+Jbat  J accumulated once per batch over the nq rows of the batch (p-chunked)
 *   full-gemm per row: full symmetric unpack (both triangles) + dgemm instead of dsymm
 *   stacked   per batch: full unpack of all nq rows into one n x (nq n) buffer, one dgemm (V packed once)
 *   tiled mb  per row: row block [m0, m0+mb) of the packed triangle staged into an mb x m1 buffer (L2), then
 *             X[m0:m1] = A^T V[0:m1] and X[0:m0] += A[0:m0] V[m0:m1] (two dgemm per block), J per row or at end
 *
 * Build (MKL sequential, OpenMP):
 *   g++ -O3 -march=native -fopenmp -DEIGEN_USE_BLAS -I external/eigen-3.4.0 -I $MKLROOT/include \
 *       scripts/ri_kernel_bench/ri_kernel_bench.cpp -o ri_kernel_bench \
 *       -L $MKLROOT/lib -Wl,-rpath,$MKLROOT/lib -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lm -ldl
 * Run: OMP_NUM_THREADS=24 ./ri_kernel_bench n naux r [reps] [kernel-filter]
 */

#include <Eigen/Dense>
#include <mkl_cblas.h>
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <vector>

using Mat = Eigen::MatrixXd;
using Index = Eigen::Index;

struct Problem {
    int n, naux, r;
    Index np;
    std::vector<double> B;  // naux x np, row-major
    Mat V;                  // n x r
};

struct Result {
    std::vector<double> J;  // packed
    Mat K;                  // lower triangle valid
    std::vector<double> g;
};

static double now_ms()
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static int nqDefault(int r) { return std::clamp(512 / std::max(1, r) + 1, 1, 64); }

// Sum thread-private K (lower) and J in thread order, as RIJK::build.
static void reduce(int threads, const std::vector<Mat>& Kt, const std::vector<std::vector<double>>& Jt, int n, Index np, Result& out)
{
    out.K = Mat::Zero(n, n);
    out.J.assign((size_t)np, 0.0);
    for (int t = 0; t < threads; ++t) {
        if (Kt[t].size())
            for (int q = 0; q < n; ++q)
                for (int m = q; m < n; ++m) out.K(m, q) += Kt[t](m, q);
        if (!Jt[t].empty())
            for (Index p = 0; p < np; ++p) out.J[p] += Jt[t][p];
    }
}

// J = B^T g, column chunks in parallel, q summed in order (as RIJK::coulomb).
static void jFromG(const Problem& pr, const std::vector<double>& g, std::vector<double>& J, int threads)
{
    const Index np = pr.np, chunk = 1024, nchunks = (np + chunk - 1) / chunk;
    J.assign((size_t)np, 0.0);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (Index b = 0; b < nchunks; ++b) {
        const Index c0 = b * chunk, w = std::min(chunk, np - c0);
        double* out = J.data() + c0;
        for (int Q = 0; Q < pr.naux; ++Q) {
            const double cq = g[Q];
            const double* t = pr.B.data() + (size_t)Q * np + c0;
            for (Index k = 0; k < w; ++k) out[k] += cq * t[k];
        }
    }
}

// jmode: 0 = per row (classic), 1 = at the end (J = B^T g), 2 = per batch
static void kernelClassic(const Problem& pr, Result& out, int threads, int nq, int jmode)
{
    const int n = pr.n, r = pr.r;
    const Index np = pr.np;
    const Mat& V = pr.V;
    const int nbatch = (pr.naux + nq - 1) / nq;
    std::vector<Mat> Kt(threads);
    std::vector<std::vector<double>> Jt(threads);
    out.g.assign(pr.naux, 0.0);
#pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        Mat& Kl = Kt[tid];
        std::vector<double>& Jl = Jt[tid];
        Kl = Mat::Zero(n, n);
        if (jmode != 1) Jl.assign((size_t)np, 0.0);
        Mat Y, F = Mat::Zero(n, n);
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            const int Q0 = b * nq, cnt = std::min(nq, pr.naux - Q0);
            Y.resize((Index)cnt * n, r);
            for (int q = 0; q < cnt; ++q) {
                const double* tq = pr.B.data() + (size_t)(Q0 + q) * np;
                for (int m = 0; m < n; ++m) std::memcpy(F.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                Y.middleRows((Index)q * n, n).noalias() = F.selfadjointView<Eigen::Upper>() * V;
                double g = 0.0;
                for (int k = 0; k < r; ++k) g += V.col(k).dot(Y.col(k).segment((Index)q * n, n));
                out.g[Q0 + q] = g;
                if (jmode == 0) {
                    double* jl = Jl.data();
                    for (Index p = 0; p < np; ++p) jl[p] += g * tq[p];
                }
            }
            if (jmode == 2) {
                const Index chunk = 2048;
                for (Index c0 = 0; c0 < np; c0 += chunk) {
                    const Index w = std::min(chunk, np - c0);
                    double* jl = Jl.data() + c0;
                    for (int q = 0; q < cnt; ++q) {
                        const double gq = out.g[Q0 + q];
                        const double* t = pr.B.data() + (size_t)(Q0 + q) * np + c0;
                        for (Index p = 0; p < w; ++p) jl[p] += gq * t[p];
                    }
                }
            }
            Eigen::Map<const Mat> Yp(Y.data(), n, (Index)cnt * r);
            Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
        }
    }
    reduce(threads, Kt, Jt, n, np, out);
    if (jmode == 1) jFromG(pr, out.g, out.J, threads);
}

// Full symmetric unpack + dgemm per row (fullRow) or one dgemm per batch on a stacked buffer (stacked).
static void kernelFull(const Problem& pr, Result& out, int threads, int nq, bool stacked, int jmode)
{
    const int n = pr.n, r = pr.r;
    const Index np = pr.np;
    const Mat& V = pr.V;
    const int nbatch = (pr.naux + nq - 1) / nq;
    std::vector<Mat> Kt(threads);
    std::vector<std::vector<double>> Jt(threads);
    out.g.assign(pr.naux, 0.0);
#pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        Mat& Kl = Kt[tid];
        std::vector<double>& Jl = Jt[tid];
        Kl = Mat::Zero(n, n);
        if (jmode != 1) Jl.assign((size_t)np, 0.0);
        Mat Y;
        std::vector<double> G((size_t)n * n * (stacked ? nq : 1));
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            const int Q0 = b * nq, cnt = std::min(nq, pr.naux - Q0);
            Y.resize((Index)cnt * n, r);
            for (int q = 0; q < cnt; ++q) {
                const double* tq = pr.B.data() + (size_t)(Q0 + q) * np;
                double* F = G.data() + (stacked ? (size_t)q * n * n : 0);
                for (int m = 0; m < n; ++m) {
                    const double* row = tq + (size_t)m * (m + 1) / 2;
                    std::memcpy(F + (size_t)m * n, row, sizeof(double) * (size_t)(m + 1));
                    for (int k = 0; k < m; ++k) F[(size_t)k * n + m] = row[k];
                }
                if (!stacked)
                    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, r, n, 1.0, F, n, V.data(), n, 0.0, Y.data() + (size_t)q * n,
                                cnt * n);
            }
            if (stacked)  // G = [F^1 .. F^cnt] (n x cnt n); G^T V = [F^1 V; ...] since F^q is symmetric
                cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, cnt * n, r, n, 1.0, G.data(), n, V.data(), n, 0.0, Y.data(), cnt * n);
            for (int q = 0; q < cnt; ++q) {
                double g = 0.0;
                for (int k = 0; k < r; ++k) g += V.col(k).dot(Y.col(k).segment((Index)q * n, n));
                out.g[Q0 + q] = g;
                if (jmode == 0) {
                    const double* tq = pr.B.data() + (size_t)(Q0 + q) * np;
                    double* jl = Jl.data();
                    for (Index p = 0; p < np; ++p) jl[p] += g * tq[p];
                }
            }
            Eigen::Map<const Mat> Yp(Y.data(), n, (Index)cnt * r);
            Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
        }
    }
    reduce(threads, Kt, Jt, n, np, out);
    if (jmode == 1) jFromG(pr, out.g, out.J, threads);
}

// Row-block tiled kernel: no full n x n buffer.
// For the row block I = [m0, m1) of B^q (rows m of the lower triangle, B(m, 0..m) contiguous in the packed row):
//   A (col-major, m1 x mb, lda m1): A(k, i) = B(m0 + i, k), k < m1 (the upper part of the diagonal block filled
//   from its lower part).  X[m0:m1] = A^T V[0:m1]   (first write of these rows)
//                          X[0:m0] += A[0:m0, :] V[m0:m1]   (the k < m0 transposed contributions)
// jmode 0: J per row from the staged stream (jl += g t after the row), 1: at the end, 3: J per row fused into the
// staging of the NEXT row is not possible (g unknown), so only 0/1.
static void kernelTiled(const Problem& pr, Result& out, int threads, int nq, int mb, int jmode)
{
    const int n = pr.n, r = pr.r;
    const Index np = pr.np;
    const Mat& V = pr.V;
    const int nbatch = (pr.naux + nq - 1) / nq;
    std::vector<Mat> Kt(threads);
    std::vector<std::vector<double>> Jt(threads);
    out.g.assign(pr.naux, 0.0);
#pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        Mat& Kl = Kt[tid];
        std::vector<double>& Jl = Jt[tid];
        Kl = Mat::Zero(n, n);
        if (jmode != 1) Jl.assign((size_t)np, 0.0);
        Mat Y;
        std::vector<double> A((size_t)mb * n);
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            const int Q0 = b * nq, cnt = std::min(nq, pr.naux - Q0);
            const int ldy = cnt * n;
            Y.resize((Index)cnt * n, r);
            for (int q = 0; q < cnt; ++q) {
                const double* tq = pr.B.data() + (size_t)(Q0 + q) * np;
                double* X = Y.data() + (size_t)q * n;
                for (int m0 = 0; m0 < n; m0 += mb) {
                    const int m1 = std::min(n, m0 + mb), w = m1 - m0;
                    for (int i = 0; i < w; ++i) {
                        const int m = m0 + i;
                        std::memcpy(A.data() + (size_t)i * m1, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                    }
                    for (int i = 0; i < w; ++i)  // upper part of the diagonal block
                        for (int j = i + 1; j < w; ++j) A[(size_t)i * m1 + m0 + j] = A[(size_t)j * m1 + m0 + i];
                    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, w, r, m1, 1.0, A.data(), m1, V.data(), n, 0.0, X + m0, ldy);
                    if (m0 > 0)
                        cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m0, r, w, 1.0, A.data(), m1, V.data() + m0, n, 1.0, X, ldy);
                }
                double g = 0.0;
                for (int k = 0; k < r; ++k) g += V.col(k).dot(Y.col(k).segment((Index)q * n, n));
                out.g[Q0 + q] = g;
                if (jmode == 0) {
                    double* jl = Jl.data();
                    for (Index p = 0; p < np; ++p) jl[p] += g * tq[p];
                }
            }
            Eigen::Map<const Mat> Yp(Y.data(), n, (Index)cnt * r);
            Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
        }
    }
    reduce(threads, Kt, Jt, n, np, out);
    if (jmode == 1) jFromG(pr, out.g, out.J, threads);
}

// Only the X part (no J, no SYRK) and only SYRK, to split the classic cost.
static void kernelPartsClassic(const Problem& pr, int threads, int nq, int part)
{
    const int n = pr.n, r = pr.r;
    const Index np = pr.np;
    const Mat& V = pr.V;
    const int nbatch = (pr.naux + nq - 1) / nq;
#pragma omp parallel num_threads(threads)
    {
        Mat Kl = Mat::Zero(n, n);
        Mat Y((Index)nq * n, r), F = Mat::Zero(n, n);
        Y.setConstant(1e-3);  // not setRandom: rand() is serialised across threads
        volatile double sink = 0;
#pragma omp for schedule(static)
        for (int b = 0; b < nbatch; ++b) {
            const int Q0 = b * nq, cnt = std::min(nq, pr.naux - Q0);
            for (int q = 0; q < cnt; ++q) {
                const double* tq = pr.B.data() + (size_t)(Q0 + q) * np;
                if (part == 0 || part == 1)
                    for (int m = 0; m < n; ++m) std::memcpy(F.data() + (size_t)m * n, tq + (size_t)m * (m + 1) / 2, sizeof(double) * (size_t)(m + 1));
                if (part == 1) Y.middleRows((Index)q * n, n).noalias() = F.selfadjointView<Eigen::Upper>() * V;
                if (part == 0) sink = sink + F(n - 1, n - 1);
            }
            if (part == 2) {
                Eigen::Map<const Mat> Yp(Y.data(), n, (Index)cnt * r);
                Kl.selfadjointView<Eigen::Lower>().rankUpdate(Yp, 1.0);
            }
        }
        sink = sink + Kl(0, 0);
    }
}

static double maxDiff(const Result& a, const Result& b, int n, double& dj)
{
    double dk = 0.0;
    for (int q = 0; q < n; ++q)
        for (int m = q; m < n; ++m) dk = std::max(dk, std::abs(a.K(m, q) - b.K(m, q)));
    dj = 0.0;
    for (size_t p = 0; p < a.J.size(); ++p) dj = std::max(dj, std::abs(a.J[p] - b.J[p]));
    return dk;
}

int main(int argc, char** argv)
{
    if (argc < 4) {
        std::printf("usage: %s n naux r [reps] [filter]\n", argv[0]);
        return 1;
    }
    Problem pr;
    pr.n = std::atoi(argv[1]);
    pr.naux = std::atoi(argv[2]);
    pr.r = std::atoi(argv[3]);
    const int reps = argc > 4 ? std::atoi(argv[4]) : 5;
    const std::string filter = argc > 5 ? argv[5] : "";
    const int threads = omp_get_max_threads();
    pr.np = (Index)pr.n * (pr.n + 1) / 2;
    std::printf("n %d naux %d r %d np %ld threads %d, tensor %.2f GB\n", pr.n, pr.naux, pr.r, (long)pr.np, threads,
                8.0 * pr.naux * pr.np / 1e9);
    pr.B.resize((size_t)pr.naux * pr.np);
#pragma omp parallel
    {
        std::mt19937_64 rng(1234 + omp_get_thread_num());
        std::uniform_real_distribution<double> u(-1.0, 1.0);
#pragma omp for schedule(static)
        for (int q = 0; q < pr.naux; ++q)
            for (Index p = 0; p < pr.np; ++p) pr.B[(size_t)q * pr.np + p] = u(rng) * 1e-2;
    }
    pr.V = Mat::Random(pr.n, pr.r) * 0.3;

    struct K {
        std::string name;
        std::function<void(Result&)> f;
    };
    const int nq0 = nqDefault(pr.r);
    Result ref;
    std::vector<K> ks;
    ks.push_back({"classic", [&](Result& o) { kernelClassic(pr, o, threads, nq0, 0); }});
    ks.push_back({"classic+Jend", [&](Result& o) { kernelClassic(pr, o, threads, nq0, 1); }});
    ks.push_back({"classic+Jbat", [&](Result& o) { kernelClassic(pr, o, threads, nq0, 2); }});
    ks.push_back({"classic-nq32", [&](Result& o) { kernelClassic(pr, o, threads, 32, 0); }});
    ks.push_back({"fullgemm-row", [&](Result& o) { kernelFull(pr, o, threads, nq0, false, 0); }});
    ks.push_back({"stacked", [&](Result& o) { kernelFull(pr, o, threads, nq0, true, 0); }});
    for (int mb : {32, 64, 128, 256}) {
        ks.push_back({"tiled" + std::to_string(mb), [&, mb](Result& o) { kernelTiled(pr, o, threads, nq0, mb, 0); }});
        ks.push_back({"tiled" + std::to_string(mb) + "+Jend", [&, mb](Result& o) { kernelTiled(pr, o, threads, nq0, mb, 1); }});
    }
    ks.push_back({"tiled64+Jend-nq32", [&](Result& o) { kernelTiled(pr, o, threads, 32, 64, 1); }});
    ks.push_back({"tiled64+Jend-nq4", [&](Result& o) { kernelTiled(pr, o, threads, 4, 64, 1); }});
    ks.push_back({"tiled32+Jend-nq4", [&](Result& o) { kernelTiled(pr, o, threads, 4, 32, 1); }});
    ks.push_back({"tiled48+Jend-nq4", [&](Result& o) { kernelTiled(pr, o, threads, 4, 48, 1); }});
    ks.push_back({"tiled64+Jend-nq2", [&](Result& o) { kernelTiled(pr, o, threads, 2, 64, 1); }});
    ks.push_back({"tiled64+Jend-nq8", [&](Result& o) { kernelTiled(pr, o, threads, 8, 64, 1); }});
    ks.push_back({"Jend-pass-only", [&](Result& o) { o = ref; jFromG(pr, ref.g, o.J, threads); }});

    kernelClassic(pr, ref, threads, nq0, 0);
    double jnorm = 0, knorm = 0;
    for (double v : ref.J) jnorm = std::max(jnorm, std::abs(v));
    knorm = ref.K.triangularView<Eigen::Lower>().toDenseMatrix().cwiseAbs().maxCoeff();
    std::printf("max|J| %.3e max|K| %.3e\n", jnorm, knorm);
    std::printf("%-22s %9s %9s %9s %10s %10s\n", "kernel", "best ms", "median", "vs class", "max dK", "max dJ");
    double tclassic = 0.0;
    for (auto& k : ks) {
        if (!filter.empty() && k.name.find(filter) == std::string::npos && k.name != "classic") continue;
        std::vector<double> t;
        Result o;
        for (int i = 0; i < reps; ++i) {
            const double t0 = now_ms();
            k.f(o);
            t.push_back(now_ms() - t0);
        }
        std::sort(t.begin(), t.end());
        if (k.name == "classic") tclassic = t[0];
        double dj = 0.0;
        const double dk = maxDiff(o, ref, pr.n, dj);
        std::printf("%-22s %9.1f %9.1f %9.2f %10.2e %10.2e\n", k.name.c_str(), t[0], t[t.size() / 2], tclassic / t[0], dk, dj);
        std::fflush(stdout);
    }
    if (filter.empty() || filter == "parts") {
        const char* nm[3] = {"part: memcpy only", "part: memcpy+dsymm", "part: SYRK only"};
        for (int part = 0; part < 3; ++part) {
            std::vector<double> t;
            for (int i = 0; i < reps; ++i) {
                const double t0 = now_ms();
                kernelPartsClassic(pr, threads, nq0, part);
                t.push_back(now_ms() - t0);
            }
            std::sort(t.begin(), t.end());
            std::printf("%-22s %9.1f %9.1f\n", nm[part], t[0], t[t.size() / 2]);
        }
    }
    return 0;
}
