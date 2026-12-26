/*
 * < CUDA metric solve B = L^-1 T of the native RI-JK setup (WP10) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Oct 2026, WP10 scaling). AI-generated, machine-tested.
//
// qmri::RIJK::setup (mode jk, Cholesky metric) turns the Coulomb-normalised 3-index tensor T
// (N x ncol, row-major on the host, ncol = n(n+1)/2 packed pairs since Oct 2026, n^2 before) into B = L^-1 T with J_n = L L^T. That solve costs
// N^2 ncol flops and was half of the GPU RI-JK wall time when it ran on the host. Here it runs as
// cublasDtrsm on column chunks of T: the column-major view of columns c0..c0+w is X = T(:, c0:c0+w)^T
// (w x N), and T := L^-1 T is X := X L^-T (side right, lower, transposed). Two streams, each with a
// pinned staging buffer: while the device solves chunk i, the host packs chunk i+1 and unpacks
// chunk i-1 (OpenMP memcpy of the strided rows). T is overwritten with B; nothing stays on the device.
// FP64 only. The result differs from the host solve only in the summation order (last bits).
//
// -qm.gpu_ri_emulation (Claude Generated, Nov 2026; docs/QM_RI_GPU_2026-11.md): cuBLAS 13 does not emulate TRSM, so the
// emulated solve is blocked, right-looking, by blocks of kSolveBlock aux rows J:
//   X_J := X_J L_JJ^-T                (native DTRSM, w x b)
//   X_R -= X_J L_RJ^T, R = rows > J   (one emulated DGEMM, w x |R| x b)
// The same solve; measured 3.1-4.0x the DTRSM rate on an RTX 5090 (bench in the doc), max|d| 2.7e-15 of 4.7.

#include "qm_gpu_emulation.cuh"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

void setWhyFit(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

struct FitResources {
    cublasHandle_t h = nullptr;
    cudaStream_t s[2] = { nullptr, nullptr };
    double* dL = nullptr;
    double* dX[2] = { nullptr, nullptr };
    double* hX[2] = { nullptr, nullptr };  // pinned staging
    ~FitResources()
    {
        for (int k = 0; k < 2; ++k) {
            if (s[k]) cudaStreamSynchronize(s[k]);
            if (dX[k]) cudaFree(dX[k]);
            if (hX[k]) cudaFreeHost(hX[k]);
            if (s[k]) cudaStreamDestroy(s[k]);
        }
        if (dL) cudaFree(dL);
        if (h) cublasDestroy(h);
    }
};

// X (w x N, column-major, ld w) <-> columns c0..c0+w of the row-major host T (N x ncol)
void packChunk(const double* T, long ncol, int N, long c0, long w, double* X, int threads)
{
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int P = 0; P < N; ++P) std::memcpy(X + (size_t)P * w, T + (size_t)P * ncol + c0, sizeof(double) * (size_t)w);
}
void unpackChunk(double* T, long ncol, int N, long c0, long w, const double* X, int threads)
{
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int P = 0; P < N; ++P) std::memcpy(T + (size_t)P * ncol + c0, X + (size_t)P * w, sizeof(double) * (size_t)w);
}

/// Rows per block of the emulated solve (Claude Generated, Nov 2026; 512 measured faster than 1024, doc).
constexpr int kSolveBlock = 512;

/// X (w x N, column-major) := X L^-T. emu false: one DTRSM (the Oct 2026 call); true: blocked, see the file header.
bool solveChunk(cublasHandle_t h, bool emu, int w, int N, const double* L, double* X)
{
    const double one = 1.0, mone = -1.0;
    if (!emu)
        return cublasDtrsm(h, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, w, N, &one, L, N, X, w)
            == CUBLAS_STATUS_SUCCESS;
    bool ok = true;
    for (int J0 = 0; ok && J0 < N; J0 += kSolveBlock) {
        const int b = std::min(kSolveBlock, N - J0), rest = N - J0 - b;
        ok = cublasSetMathMode(h, CUBLAS_DEFAULT_MATH) == CUBLAS_STATUS_SUCCESS
            && cublasDtrsm(h, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, w, b, &one,
                           L + (size_t)J0 * N + J0, N, X + (size_t)J0 * w, w) == CUBLAS_STATUS_SUCCESS;
        if (ok && rest > 0)
            ok = qmgpu_emu::setEmulation(h)
                && cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, w, rest, b, &mone, X + (size_t)J0 * w, w, L + (size_t)J0 * N + J0 + b, N, &one,
                               X + (size_t)(J0 + b) * w, w) == CUBLAS_STATUS_SUCCESS;
    }
    cublasSetMathMode(h, CUBLAS_DEFAULT_MATH);
    return ok;
}

} // namespace

// In place T := L^-1 T (T: N x ncol row-major host array, L: N x N lower triangular, COLUMN-major).
// Returns 1 on success; 0 with a reason. On failure *touched says whether part of T was already
// overwritten (then T is lost and the caller must rebuild it; otherwise it can solve on the host).
// Claude Generated (Oct 2026).
static int lowerSolveImpl(double* T, int N, long ncol, const double* L, int device, int host_threads, int emulation, int* touched,
                          char* why, int whylen)
{
    if (touched) *touched = 0;
    if (!T || !L || N <= 0 || ncol <= 0) { setWhyFit(why, whylen, "empty RI tensor"); return 0; }
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) { setWhyFit(why, whylen, "cudaSetDevice failed"); return 0; }
    const int threads = std::max(1, host_threads);
    FitResources r;
    size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) { setWhyFit(why, whylen, "cudaMemGetInfo failed"); return 0; }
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
    if (cublasCreate(&r.h) != CUBLAS_STATUS_SUCCESS) { setWhyFit(why, whylen, "cublasCreate failed"); return 0; }
    if (cudaMalloc(&r.dL, l_b) != cudaSuccess) { setWhyFit(why, whylen, "device allocation failed"); return 0; }
    for (int k = 0; k < 2; ++k) {
        if (cudaStreamCreateWithFlags(&r.s[k], cudaStreamNonBlocking) != cudaSuccess || cudaMalloc(&r.dX[k], x_b) != cudaSuccess
            || cudaMallocHost(&r.hX[k], x_b) != cudaSuccess) {
            setWhyFit(why, whylen, "device/pinned allocation failed");
            return 0;
        }
    }
    if (cudaMemcpy(r.dL, L, l_b, cudaMemcpyHostToDevice) != cudaSuccess) { setWhyFit(why, whylen, "metric upload failed"); return 0; }
    std::string emu_note;
    const bool emu = qmgpu_emu::decideEmulation(emulation, device, r.h, emu_note);
    const double one = 1.0;
    const long nchunks = (ncol + w - 1) / w;
    long pending_c0[2] = { -1, -1 }, pending_w[2] = { 0, 0 };
    auto drain = [&](int k) -> bool {
        if (pending_c0[k] < 0) return true;
        if (cudaStreamSynchronize(r.s[k]) != cudaSuccess) return false;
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
        if (cudaMemcpyAsync(r.dX[k], r.hX[k], bytes, cudaMemcpyHostToDevice, r.s[k]) != cudaSuccess) {
            setWhyFit(why, whylen, "chunk upload failed");
            return 0;
        }
        if (cublasSetStream(r.h, r.s[k]) != CUBLAS_STATUS_SUCCESS || !solveChunk(r.h, emu, (int)wb, N, r.dL, r.dX[k])) {
            setWhyFit(why, whylen, emu ? "blocked emulated metric solve failed" : "cublasDtrsm failed");
            return 0;
        }
        if (cudaMemcpyAsync(r.hX[k], r.dX[k], bytes, cudaMemcpyDeviceToHost, r.s[k]) != cudaSuccess) {
            setWhyFit(why, whylen, "chunk download failed");
            return 0;
        }
        pending_c0[k] = c0;
        pending_w[k] = wb;
    }
    if (!drain(0) || !drain(1)) { setWhyFit(why, whylen, "device metric solve failed (stream)"); return 0; }
    if (cudaGetLastError() != cudaSuccess) { setWhyFit(why, whylen, "CUDA error after the metric solve"); return 0; }
    return 1;
}

extern "C" int curcuma_cuda_qm_ri_lower_solve(double* T, int N, long ncol, const double* L, int device, int host_threads,
                                              int* touched, char* why, int whylen)
{
    return lowerSolveImpl(T, N, ncol, L, device, host_threads, 0, touched, why, whylen);
}

// The same solve with -qm.gpu_ri_emulation (0 off, 1 on, 2 auto). Claude Generated (Nov 2026).
extern "C" int curcuma_cuda_qm_ri_lower_solve_v2(double* T, int N, long ncol, const double* L, int device, int host_threads,
                                                 int emulation, int* touched, char* why, int whylen)
{
    return lowerSolveImpl(T, N, ncol, L, device, host_threads, emulation, touched, why, whylen);
}
