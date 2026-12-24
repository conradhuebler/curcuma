/*
 * < Background creation of the oneMKL kernels for gfn1/gfn2 >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): A Z = Z diag(w) for a dense symmetric matrix, in three steps:
 *
 * Claude Generated (Dec 2026): oneMKL creates its GPU kernels when a routine is called for the first time in a process, 4 to 70 ms per
 * routine and size class (oneAPI 2026.2, Arc Pro B70), and keeps them in no cache on disk. gfn2 with 1410 atoms spent 0.6 s of
 * 2.6 s on that. The kernels belong to the context, so a few threads call the routines of the SCF with the real sizes on scratch
 * matrices, on queues of low priority, while the host still prepares the calculation. The results are thrown away; which kernel a
 * routine takes depends on its sizes only, so the results of the calculation keep their bits.
 */
#include "syclrt.h"
#include "syclrt_mkl.h"

#include <oneapi/mkl.hpp>

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <functional>
#include <memory>
#include <thread>
#include <vector>

namespace {
namespace mkl = oneapi::mkl;
namespace bl = oneapi::mkl::blas::column_major;
constexpr auto N = mkl::transpose::nontrans, T = mkl::transpose::trans;
constexpr auto LO = mkl::uplo::lower, UP = mkl::uplo::upper;
constexpr auto LE = mkl::side::left, RI = mkl::side::right;
constexpr auto NU = mkl::diag::nonunit;

struct Job {
    sycl::context ctx;
    sycl::device dev;
    std::int64_t n, no;     // basis functions, occupied orbitals
    std::int64_t nd, nod;   // the same for FP64
    bool device_solver;     // n above the limit of the host LAPACK
    std::vector<std::function<void(sycl::queue&, const float*, const double*, float*, double*)>> tasks;
    std::atomic<std::size_t> next { 0 };
};

template <class R> void factor(sycl::queue& q, mkl::uplo u, std::int64_t n, const R* A, R* X)
{
    q.memcpy(X, A, sizeof(R) * n * n);
    const std::int64_t s = mkl::lapack::potrf_scratchpad_size<R>(q, u, n, n);
    R* w = sycl::malloc_device<R>(s, q);
    if (!w) return;
    try {
        mkl::lapack::potrf(q, u, n, X, n, w, s).wait_and_throw();
    } catch (...) {
    }
    q.wait();
    sycl::free(w, q);
}

/// The calls of one SCF (xtb_gpu_context.cu, syclrt_eig.h) in the order of their first use. F, D: sources, n x n and nd x nd.
void collect(Job& j)
{
    const std::int64_t n = j.n, no = j.no, nv = n - no, nd = j.nd, nod = j.nod;
    auto& t = j.tasks;
    if (j.device_solver) {
        t.push_back([=](auto& q, auto, auto D, auto, auto Y) { factor<double>(q, LO, nd, D, Y); });
        t.push_back([=](auto& q, auto F, auto, auto X, auto) {   // reduce(): updates with 2 NB = 64 columns
            for (std::int64_t m = n - 32; m > 0; m -= 64) {
                if (m > 2000) {
                    bl::gemm(q, N, T, m, 1024, 64, 1.f, F, n, F, n, 0.f, X, n);
                    const std::int64_t r = m % 1024;
                    if (r > 0) bl::gemm(q, N, T, r, r, 64, 1.f, F, n, F, n, 0.f, X, n);
                } else
                    bl::gemm(q, N, T, m, m, 64, 1.f, F, n, F, n, 0.f, X, n);
            }
        });
        t.push_back([=](auto& q, auto F, auto, auto X, auto) {   // backTransform() and the last merge
            for (std::int64_t c = 0; c < n; c += 128) {
                const std::int64_t m = n - c, k = std::min<std::int64_t>(128, m);
                bl::gemm(q, T, N, k, k, m, 1.f, F, n, F, n, 0.f, X, 128);
                bl::gemm(q, T, N, k, n, m, 1.f, F, n, F, n, 0.f, X, 128);
                bl::gemm(q, N, N, k, n, k, 1.f, F, 128, F, 128, 0.f, X, 128);
                bl::gemm(q, N, N, m, n, k, -1.f, F, n, F, 128, 1.f, X, n);
            }
            bl::gemm(q, N, N, n / 2, n, n / 2, 1.f, F, n, F, n, 0.f, X, n);
        });
    }
    t.push_back([=](auto& q, auto F, auto, auto X, auto) {
        bl::trsm(q, LE, LO, N, NU, n, n, 1.f, F, n, X, n);
        bl::trsm(q, LE, LO, T, NU, n, n, 1.f, F, n, X, n);
        bl::trsm(q, RI, UP, N, NU, n, n, 1.f, F, n, X, n);
    });
    t.push_back([=](auto& q, auto F, auto, auto X, auto) {
        bl::syrk(q, LO, N, n, no, 1.f, F, n, 0.f, X, n);
        bl::syrk(q, UP, T, no, n, 1.f, F, n, 0.f, X, no);
        bl::syrk(q, UP, T, n, n, 1.f, F, n, 0.f, X, n);
        bl::trmm(q, LE, LO, T, NU, n, no, 1.f, F, n, F, n, 0.f, X, n);
        bl::trmm(q, LE, LO, T, NU, n, n, 1.f, F, n, F, n, 0.f, X, n);
    });
    t.push_back([=](auto& q, auto F, auto, auto X, auto) {
        bl::gemm(q, N, N, n, n, n, 1.f, F, n, F, n, 0.f, X, n);
        bl::gemm(q, T, N, nv, no, n, 1.f, F, n, F, n, 0.f, X, nv);
        bl::gemm(q, N, T, n, nv, no, -1.f, F, n, F, nv, 1.f, X, n);
    });
    if (j.device_solver) t.push_back([=](auto& q, auto F, auto, auto X, auto) { factor<float>(q, UP, n, F, X); });
    t.push_back([=](auto& q, auto F, auto, auto X, auto) {
        bl::gemm(q, N, N, n, no, nv, 1.f, F, n, F, nv, 0.f, X, n);
        bl::gemm(q, N, N, no, no, no, 1.f, F, no, F, no, 1.f, X, no);
        bl::gemm(q, N, N, n, no, no, -1.f, F, n, F, no, 0.f, X, n);
        if (n >= 2 * 1024) {   // densityPatternBlocks
            bl::gemm(q, N, T, n, 1024, no, 1.f, F, n, F, n, 0.f, X, n);
            if (n % 1024) bl::gemm(q, N, T, n % 1024, n % 1024, no, 1.f, F, n, F, n, 0.f, X, n);
        }
    });
    t.push_back([=](auto& q, auto, auto D, auto, auto Y) {
        bl::trsm(q, LE, LO, N, NU, nd, nd, 1., D, nd, Y, nd);
        bl::trsm(q, LE, LO, T, NU, nd, nd, 1., D, nd, Y, nd);
        bl::trsm(q, RI, LO, T, NU, nd, nd, 1., D, nd, Y, nd);
        bl::trmm(q, LE, LO, T, NU, nd, nod, 1., D, nd, D, nd, 0., Y, nd);
        bl::trmm(q, LE, LO, N, NU, nd, nod, 1., D, nd, D, nd, 0., Y, nd);
    });
    t.push_back([=](auto& q, auto, auto D, auto, auto Y) {
        bl::syrk(q, LO, N, nd, nod, 1., D, nd, 0., Y, nd);
        bl::syrk(q, UP, T, nod, nd, 1., D, nd, 0., Y, nod);
        bl::gemm(q, N, N, nd, nod, nd, 1., D, nd, D, nd, 0., Y, nd);
        bl::gemm(q, T, N, nod, nod, nd, 1., D, nd, D, nd, 0., Y, nod);
        bl::gemm(q, N, T, nd, nd, nod, 1., D, nd, D, nd, 0., Y, nd);
    });
}

/// Joined at program end; constructed after the runtime of syclrt.cpp and so destroyed before it.
struct Pool {
    std::vector<std::thread> th;
    ~Pool()
    {
        for (auto& t : th) t.join();
    }
};
} // namespace

void syclrtWarmUp(int nao, int nocc, int host_limit)
{
    static std::atomic<bool> done { false };
    // below 300 the matrices are done on the host; above 12000 the scratch matrices are too large for the gain
    if (nao < 300 || nao > 12000 || nocc < 1 || nocc >= nao || done.exchange(true)) return;
    if (const char* e = std::getenv("CURCUMA_SYCL_WARMUP"); e && *e == '0') return;
    try {
        sycl::queue& mq = syclrt::queue_for(nullptr);
        // Few other kernels above these sizes; larger matrices keep the card busy while the calculation needs it.
        const auto cap = [&](double lim, int k) { return std::max<std::int64_t>(1, static_cast<std::int64_t>(k * std::min(1.0, lim / nao))); };
        const std::int64_t n = cap(4096, nao), no = cap(4096, nocc), nd = cap(2100, nao), nod = cap(2100, nocc);
        std::shared_ptr<Job> job(new Job { mq.get_context(), mq.get_device(), n, no, nd, nod, nao > host_limit, {} });
        collect(*job);
        static Pool pool;
        for (int k = 0; k < 4; ++k)
            pool.th.emplace_back([job] {
                float *F = nullptr, *X = nullptr;
                double *D = nullptr, *Y = nullptr;
                try {
                    sycl::queue q(job->ctx, job->dev, [](sycl::exception_list) {},
                        { sycl::property::queue::in_order(), sycl::ext::oneapi::property::queue::priority_low() });
                    const std::int64_t n = job->n, nn = n * n, nd = job->nd, dd = nd * nd;
                    F = sycl::malloc_device<float>(nn, q);
                    X = sycl::malloc_device<float>(nn, q);
                    D = sycl::malloc_device<double>(dd, q);
                    Y = sycl::malloc_device<double>(dd, q);
                    if (F && X && D && Y) {
                        // positive definite
                        q.parallel_for(sycl::range<1>(nn), [=](sycl::id<1> i) { F[i] = i[0] % (n + 1) ? 1e-6f : 2.f; });
                        q.parallel_for(sycl::range<1>(dd), [=](sycl::id<1> i) { D[i] = i[0] % (nd + 1) ? 1e-6 : 2.; });
                        for (std::size_t i; (i = job->next++) < job->tasks.size();) {
                            job->tasks[i](q, F, D, X, Y);
                            q.wait();
                        }
                    }
                    q.wait();
                    for (void* p : { static_cast<void*>(F), static_cast<void*>(X), static_cast<void*>(D), static_cast<void*>(Y) })
                        if (p) sycl::free(p, q);
                } catch (...) {   // only time is lost
                }
            });
    } catch (...) {
    }
}
