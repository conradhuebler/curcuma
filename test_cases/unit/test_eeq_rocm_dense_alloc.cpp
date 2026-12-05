/*
 * <ROCm EEQ solver: lazy dense matrix and size limit (F9/F10)>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026, docs/ROCM_EEQ_DENSE_2026-12-02.md).
 *   1. CudaBuffer::alloc with more than INT_MAX elements throws before any allocation (F10; before, the count was
 *      narrowed to int, alloc returned without memory and without an error for N > 46340).
 *   2. EEQSolverHip(20000) does not allocate the N^2 FP64 matrix in the constructor (F9; it was 3.2 GB).
 *   3. EEQSolverHip(46341): constructs without the 17 GB matrix, and a dense solve returns false without allocating.
 * Device memory is read with hipMemGetInfo; tolerance 64 MB for the small buffers. Exit 77 without a HIP device.
 */

#include "src/core/energy_calculators/ff_methods/rocm/eeq_solver_hip.h"
#include "src/core/energy_calculators/ff_methods/rocm/gfnff_soa_hip.h"

#include <hip/hip_runtime_api.h>

#include <cstdio>
#include <stdexcept>
#include <vector>

namespace {
size_t freeBytes()
{
    size_t f = 0, t = 0;
    if (hipMemGetInfo(&f, &t) != hipSuccess) return 0;
    return f;
}
constexpr double kMB = 1024.0 * 1024.0;
constexpr size_t kTolerance = 64u * 1024u * 1024u;
} // namespace

int main()
{
    int ndev = 0;
    if (hipGetDeviceCount(&ndev) != hipSuccess || ndev < 1) {
        std::printf("no HIP device, skipped\n");
        return 77;
    }
    (void)hipSetDevice(0);
    (void)hipFree(nullptr);   // context
    int fails = 0;

    {   // 1. CudaBuffer size limit
        const size_t f0 = freeBytes();
        CudaBuffer<double> b;
        bool threw = false;
        try {
            b.alloc(static_cast<size_t>(46341) * 46341);
        } catch (const std::runtime_error& e) {
            threw = true;
            std::printf("alloc(46341^2) threw: %s\n", e.what());
        }
        const size_t f1 = freeBytes();
        const bool ok = threw && b.empty() && f0 - f1 < kTolerance;
        std::printf("[%s] CudaBuffer alloc above INT_MAX throws, nothing allocated (free %.0f -> %.0f MB)\n",
                    ok ? "PASS" : "FAIL", f0 / kMB, f1 / kMB);
        fails += ok ? 0 : 1;
    }
    {   // 2. no N^2 matrix in the constructor
        // The first rocBLAS handle of the process loads the kernel library (about 180 MB on gfx1200): done here first.
        { EEQSolverHip warm(16); }
        const size_t f0 = freeBytes();
        bool ok = true;
        size_t f1 = f0;
        try {
            EEQSolverHip s(20000);
            f1 = freeBytes();
        } catch (const std::exception& e) {
            std::printf("EEQSolverHip(20000) threw: %s\n", e.what());
            ok = false;
        }
        ok = ok && (f0 > f1 ? f0 - f1 : 0) < kTolerance;
        std::printf("[%s] EEQSolverHip(20000) allocates no dense matrix (free %.0f -> %.0f MB, matrix would be %.0f MB)\n",
                    ok ? "PASS" : "FAIL", f0 / kMB, f1 / kMB, 20000.0 * 20000.0 * 8.0 / kMB);
        fails += ok ? 0 : 1;
    }
    {   // 3. N = 46341: constructor and refused dense solve
        const int N = 46341;
        const size_t f0 = freeBytes();
        bool ok = true;
        size_t f1 = f0, f2 = f0;
        bool solved = true;
        try {
            EEQSolverHip s(N);
            f1 = freeBytes();
            std::vector<double> alpha(N, 1.0), gam(N, 1.0), rhs(N, 0.0), z1(N), Z2(N);
            std::vector<int> fraglist;
            // Coordinates are not read: the solve returns before the matrix build.
            solved = s.solve(N, 1, nullptr, nullptr, nullptr, alpha.data(), gam.data(), fraglist, rhs.data(), nullptr,
                             z1.data(), Z2.data(), 0.0, true);
            f2 = freeBytes();
        } catch (const std::exception& e) {
            std::printf("EEQSolverHip(46341) threw: %s\n", e.what());
            ok = false;
        }
        ok = ok && !solved && (f0 > f2 ? f0 - f2 : 0) < kTolerance;
        std::printf("[%s] EEQSolverHip(46341): no 17 GB matrix, dense solve refused (solve=%d, free %.0f -> %.0f -> %.0f MB)\n",
                    ok ? "PASS" : "FAIL", solved ? 1 : 0, f0 / kMB, f1 / kMB, f2 / kMB);
        fails += ok ? 0 : 1;
    }
    std::printf("%s (%d failed)\n", fails ? "FAILED" : "ALL PASSED", fails);
    return fails ? 1 : 0;
}
