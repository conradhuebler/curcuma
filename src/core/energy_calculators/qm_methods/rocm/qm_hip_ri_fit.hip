/*
 * < HIP metric solve B = L^-1 T of the native RI-JK setup (WP10) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Nov 2026, QM ROCm WP6, docs/QM_ROCM_WP.md): HIP mirror of cuda/qm_gpu_ri_fit.cu.
// Chunking, the two streams with pinned staging buffers and the trsm call are the CUDA ones. Changed: hip*
// runtime names (cudaMallocHost -> hipHostMalloc), cublasDtrsm -> qmhip::trsm on one rocBLAS handle
// (qmhip::createBlas: default math mode, atomics off). The handle's stream is switched per chunk as on CUDA, but the
// trsm calls are ordered by an event (Claude Generated, Dec 2026): each trsm waits for the previous one, because two
// trsm in flight on one handle share its device workspace and give a wrong B (PEO8, naux 2428, 10 chunks: SCF did not
// converge in 100 iterations). Uploads and downloads of the chunks still overlap. Against one handle per stream the
// event order gave the same energy (PEO8, aaa-host) and a shorter solve on one RX 9060 XT (PEO8 2.07 s vs 2.70 s, n = 4;
// aaa-host naux 4026, 42 chunks: 14.1 s vs 17.3 s, n = 3) and needs one handle workspace instead of two. The host pack/unpack loops keep
// their `#pragma omp parallel for`: the hipcc rule of CMakeLists.txt passes no -fopenmp, so in this TU they run
// serially (same result, the host part is slower than in the CUDA build only if nvcc compiles it with OpenMP).
// Namespace qmhip. File names in the original description below refer to the CUDA originals.
//
// Original (CUDA) description, Claude Generated (Oct 2026, WP10 scaling). AI-generated, machine-tested.
//
// qmri::RIJK::setup (mode jk, Cholesky metric) turns the Coulomb-normalised 3-index tensor T
// (N x ncol, row-major on the host, ncol = n(n+1)/2 packed pairs since Oct 2026, n^2 before) into B = L^-1 T with J_n = L L^T. That solve costs
// N^2 ncol flops and was half of the GPU RI-JK wall time when it ran on the host. Here it runs as
// Dtrsm on column chunks of T: the column-major view of columns c0..c0+w is X = T(:, c0:c0+w)^T
// (w x N), and T := L^-1 T is X := X L^-T (side right, lower, transposed). Two streams, each with a
// pinned staging buffer: while the device solves chunk i, the host packs chunk i+1 and unpacks
// chunk i-1 (OpenMP memcpy of the strided rows). T is overwritten with B; nothing stays on the device.
// FP64 only. The result differs from the host solve only in the summation order (last bits).

#include "qm_hip_common.hiph"

#include <hip/hip_runtime.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace qmhip {
namespace {

void setWhyFit(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

struct FitResources {
    rocblas_handle h = nullptr;            ///< one handle, stream switched per chunk (see the file header)
    hipStream_t s[2] = { nullptr, nullptr };
    hipEvent_t trsm_done = nullptr;        ///< recorded after each trsm, awaited before the next one
    double* dL = nullptr;
    double* dX[2] = { nullptr, nullptr };
    double* hX[2] = { nullptr, nullptr };  // pinned staging
    ~FitResources()
    {
        for (int k = 0; k < 2; ++k) {
            if (s[k]) (void)hipStreamSynchronize(s[k]);
            if (dX[k]) (void)hipFree(dX[k]);
            if (hX[k]) (void)hipHostFree(hX[k]);
        }
        // the handle may still reference a stream: destroy it before the streams
        destroyBlas(h);
        if (trsm_done) (void)hipEventDestroy(trsm_done);
        for (int k = 0; k < 2; ++k)
            if (s[k]) (void)hipStreamDestroy(s[k]);
        if (dL) (void)hipFree(dL);
    }
};

// X (w x N, column-major, ld w) <-> columns c0..c0+w of the row-major host T (N x ncol)
void packChunk(const double* T, long ncol, int N, long c0, long w, double* X, int threads)
{
    (void)threads;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int P = 0; P < N; ++P) std::memcpy(X + (size_t)P * w, T + (size_t)P * ncol + c0, sizeof(double) * (size_t)w);
}
void unpackChunk(double* T, long ncol, int N, long c0, long w, const double* X, int threads)
{
    (void)threads;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int P = 0; P < N; ++P) std::memcpy(T + (size_t)P * ncol + c0, X + (size_t)P * w, sizeof(double) * (size_t)w);
}

} // namespace
} // namespace qmhip

// In place T := L^-1 T (T: N x ncol row-major host array, L: N x N lower triangular, COLUMN-major).
// Returns 1 on success; 0 with a reason. On failure *touched says whether part of T was already
// overwritten (then T is lost and the caller must rebuild it; otherwise it can solve on the host).
// Claude Generated (Oct 2026). HIP (Nov 2026, WP6): same signature as curcuma_cuda_qm_ri_lower_solve.
extern "C" int curcuma_rocm_qm_ri_lower_solve(double* T, int N, long ncol, const double* L, int device, int host_threads,
                                              int* touched, char* why, int whylen)
{
    using namespace qmhip;
    if (touched) *touched = 0;
    if (!T || !L || N <= 0 || ncol <= 0) { setWhyFit(why, whylen, "empty RI tensor"); return 0; }
    if (device >= 0 && hipSetDevice(device) != hipSuccess) { setWhyFit(why, whylen, "hipSetDevice failed"); return 0; }
    const int threads = std::max(1, host_threads);
    FitResources r;
    size_t free_b = 0, total_b = 0;
    if (!memInfo(free_b, total_b)) { setWhyFit(why, whylen, "hipMemGetInfo failed"); return 0; }
    const size_t l_b = (size_t)N * N * sizeof(double);
    // chunk: about 256 MB per buffer (two device and two pinned buffers), at least 32 columns
    long w = (long)std::min<size_t>((size_t)ncol, std::max<size_t>(32, ((size_t)256 << 20) / ((size_t)N * sizeof(double))));
    size_t x_b = (size_t)w * N * sizeof(double);
    if (l_b + 2 * x_b + ((size_t)64 << 20) > free_b) {
        char b[256];
        std::snprintf(b, sizeof b, "metric solve needs %.1f MB, %.1f MB free on the device", (l_b + 2 * x_b) / 1e6, free_b / 1e6);
        setWhyFit(why, whylen, b);
        return 0;
    }
    if (hipMalloc(&r.dL, l_b) != hipSuccess) { setWhyFit(why, whylen, "device allocation failed"); return 0; }
    for (int k = 0; k < 2; ++k) {
        if (!createStream(r.s[k]) || hipMalloc(&r.dX[k], x_b) != hipSuccess
            || hipHostMalloc(reinterpret_cast<void**>(&r.hX[k]), x_b, hipHostMallocDefault) != hipSuccess) {
            setWhyFit(why, whylen, "device/pinned allocation failed");
            return 0;
        }
    }
    if (createBlas(r.h, r.s[0]) != rocblas_status_success) { setWhyFit(why, whylen, "rocblas_create_handle failed"); return 0; }
    if (hipEventCreateWithFlags(&r.trsm_done, hipEventDisableTiming) != hipSuccess) {
        setWhyFit(why, whylen, "hipEventCreate failed");
        return 0;
    }
    if (hipMemcpy(r.dL, L, l_b, hipMemcpyHostToDevice) != hipSuccess) { setWhyFit(why, whylen, "metric upload failed"); return 0; }
    const double one = 1.0;
    const long nchunks = (ncol + w - 1) / w;
    long pending_c0[2] = { -1, -1 }, pending_w[2] = { 0, 0 };
    auto drain = [&](int k) -> bool {
        if (pending_c0[k] < 0) return true;
        if (hipStreamSynchronize(r.s[k]) != hipSuccess) return false;
        unpackChunk(T, ncol, N, pending_c0[k], pending_w[k], r.hX[k], threads);
        if (touched) *touched = 1;
        pending_c0[k] = -1;
        return true;
    };
    for (long b = 0; b < nchunks; ++b) {
        const int k = (int)(b & 1);
        if (!drain(k)) { setWhyFit(why, whylen, "device metric solve failed (stream)"); return 0; }
        const long c0 = b * w, wb = std::min(w, ncol - c0);
        packChunk(T, ncol, N, c0, wb, r.hX[k], threads);
        const size_t bytes = (size_t)wb * N * sizeof(double);
        if (hipMemcpyAsync(r.dX[k], r.hX[k], bytes, hipMemcpyHostToDevice, r.s[k]) != hipSuccess) {
            setWhyFit(why, whylen, "chunk upload failed");
            return 0;
        }
        // one handle workspace: this chunk's trsm waits for the previous chunk's trsm (on the other stream)
        if (setStream(r.h, r.s[k]) != rocblas_status_success || (b > 0 && hipStreamWaitEvent(r.s[k], r.trsm_done, 0) != hipSuccess)) {
            setWhyFit(why, whylen, "trsm ordering failed");
            return 0;
        }
        if (trsm(r.h, SIDE_RIGHT, FILL_LOWER, OP_T, DIAG_NON_UNIT, (int)wb, N, &one, r.dL, N, r.dX[k], (int)wb)
                != rocblas_status_success) {
            setWhyFit(why, whylen, "rocblas_dtrsm failed");
            return 0;
        }
        if (hipEventRecord(r.trsm_done, r.s[k]) != hipSuccess) {
            setWhyFit(why, whylen, "trsm ordering failed");
            return 0;
        }
        if (hipMemcpyAsync(r.hX[k], r.dX[k], bytes, hipMemcpyDeviceToHost, r.s[k]) != hipSuccess) {
            setWhyFit(why, whylen, "chunk download failed");
            return 0;
        }
        pending_c0[k] = c0;
        pending_w[k] = wb;
    }
    if (!drain(0) || !drain(1)) { setWhyFit(why, whylen, "device metric solve failed (stream)"); return 0; }
    if (hipGetLastError() != hipSuccess) { setWhyFit(why, whylen, "HIP error after the metric solve"); return 0; }
    return 1;
}

// The same solve with -qm.gpu_ri_emulation (0 off, 1 on, 2 auto), signature of curcuma_cuda_qm_ri_lower_solve_v2.
// Claude Generated (Dec 2026): rocBLAS has no FP64 emulation, so every request runs the native DTRSM above.
extern "C" int curcuma_rocm_qm_ri_lower_solve_v2(double* T, int N, long ncol, const double* L, int device, int host_threads,
                                                 int emulation, int* touched, char* why, int whylen)
{
    (void)emulation;
    return curcuma_rocm_qm_ri_lower_solve(T, N, ncol, L, device, host_threads, touched, why, whylen);
}
