/*
 * < Native QM engine on ROCm/HIP: smoke translation unit of the QM HIP build rule >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (Nov 2026, QM ROCm WP0): compiles qm_hip_common.hiph with hipcc and exports
 * curcuma_rocm_qm_probe, so the CMake rule for QM HIP sources (QM_HIP_SOURCES) is exercised before
 * any kernel is ported. Nothing in the core calls the probe; it is a diagnostic entry point
 * (nm -D libcurcuma_rocm.so | grep qm_probe, or dlsym from a test program).
 */

#include "qm_hip_common.hiph"

#include <cstdio>
#include <string>

namespace {

// One trivial kernel, so the object carries a device code object for every --offload-arch.
__global__ void qmProbeKernel(double* x) { x[threadIdx.x] = 2.0 * threadIdx.x; }

} // namespace

extern "C" {

/// Runs the smoke kernel and one rocBLAS call (dgemv through qmhip::gemv) on `device`.
/// Returns 0 on success, a negative step number on failure; writes a one-line report into buf.
int curcuma_rocm_qm_probe(int device, char* buf, int buflen)
{
    auto report = [&](int rc, const std::string& msg) {
        if (buf && buflen > 0) std::snprintf(buf, (size_t)buflen, "%s", msg.c_str());
        return rc;
    };
    if (hipSetDevice(device >= 0 ? device : 0) != hipSuccess) return report(-1, "hipSetDevice failed");
    const int n = 32;
    double* d = nullptr;
    if (hipMalloc(&d, sizeof(double) * (n + n * n + n)) != hipSuccess) return report(-2, "hipMalloc failed");
    double* A = d + n;   // n x n identity
    double* y = A + n * n;
    double host[n];
    qmProbeKernel<<<1, n>>>(d);
    bool ok = hipGetLastError() == hipSuccess;
    double hA[n * n];
    for (int i = 0; i < n * n; ++i) hA[i] = (i % (n + 1) == 0) ? 1.0 : 0.0;
    ok = ok && hipMemcpy(A, hA, sizeof hA, hipMemcpyHostToDevice) == hipSuccess;
    rocblas_handle h = nullptr;
    ok = ok && qmhip::createBlas(h) == rocblas_status_success;
    const double one = 1.0, zero = 0.0;
    ok = ok && qmhip::gemv(h, qmhip::OP_N, n, n, &one, A, n, d, 1, &zero, y, 1) == rocblas_status_success;
    ok = ok && hipMemcpy(host, y, sizeof host, hipMemcpyDeviceToHost) == hipSuccess;
    qmhip::destroyBlas(h);
    (void)hipFree(d);
    if (!ok) return report(-3, "kernel or rocBLAS call failed");
    for (int i = 0; i < n; ++i)
        if (host[i] != 2.0 * i) return report(-4, "wrong result");  // exact: identity times small integers
    size_t fr = 0, tot = 0;
    qmhip::memInfo(fr, tot);
    return report(0, qmhip::deviceName(device) + ", " + std::to_string(qmhip::computeUnits(device)) + " multiprocessors, "
            + std::to_string(fr >> 20) + "/" + std::to_string(tot >> 20) + " MiB free");
}

} // extern "C"
