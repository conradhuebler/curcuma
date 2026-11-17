/*
 * < HIP RI-MP2 pair energies of the native QM engine >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Nov 2026, QM ROCm WP7, docs/QM_ROCM_WP.md): HIP mirror of cuda/qm_gpu_rimp2.cu.
// Kernel, launch shape, memory estimate, batching and the order of the library calls are the CUDA ones.
// Changed: hip* runtime names, cuBLAS -> rocBLAS through qmhip::gemm (qm_hip_common.hiph; createBlas:
// default math mode, atomics off), namespace qmhip. As on CUDA the fitted factors B come from the host
// (qm_rimp2.cpp, built with the RI fitting of WP6) and are uploaded per call. No __d*_rn, shuffles or
// atomics in the CUDA file: default contraction as on nvcc. Text below: CUDA original.
//
// Original (CUDA) description, Claude Generated (Oct 2026, RI-MP2). AI-generated, machine-tested.
//
// The fitted factors B[i][a][P] (built on the host, qm_rimp2.cpp) are uploaded once; per batch of
// ib active occupied orbitals one cuBLAS DGEMM (FP64) forms all (ia|jb) of the batch. cuBLAS is
// column-major: the row-major host array B (o v x naux) is the column-major matrix Bc (naux x o v),
//
//   K (o v x ib v) = Bc^T (o v x naux) * Bc[:, i0 v : (i0+ib) v]   ->  K(jb, ia) at jb + ia * o v,
//
// i.e. the row-major layout [i][a][j][b] of the canonical code, so (ib|ja) = K[i][b][j][a] lies in
// the same batch and the pair-energy kernel is the one of cuda/qm_gpu_mp2.cu (copied: a shared
// header would pull that TU into every rebuild). Deterministic for given o, v, naux and batch size
// (block partials summed on the host in block order). No use of the i <-> j symmetry here (the CPU
// path uses it); the device GEMM is fast enough that the factor 2 was not worth the extra kernel.

#include "qm_hip_common.hiph"

#include "../qm_gpu_rimp2_backend.h"

#include <hip/hip_runtime.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

namespace qmhip {
namespace {

constexpr int kRedBlocks = 240;
constexpr int kRedThreads = 256;

/// Partial E_OS / E_SS sums of one batch (same expression and order as mp2PairEnergyKernel).
__global__ void riMp2PairEnergyKernel(const double* __restrict__ K, const double* __restrict__ eo,
                                      const double* __restrict__ ev, int i0, int ib, int o, int v,
                                      double* __restrict__ part_os, double* __restrict__ part_ss)
{
    __shared__ double s_os[kRedThreads];
    __shared__ double s_ss[kRedThreads];
    const long long total = (long long)ib * v * o * v;
    double os = 0.0, ss = 0.0;
    for (long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x; idx < total;
         idx += (long long)gridDim.x * blockDim.x) {
        const int b = (int)(idx % v);
        long long r = idx / v;
        const int j = (int)(r % o);
        r /= o;
        const int a = (int)(r % v);
        const int i = (int)(r / v);
        const double t = K[idx];
        const double tx = K[(((long long)i * v + b) * o + j) * v + a];  // (ib|ja)
        const double inv_d = 1.0 / (eo[i0 + i] + eo[j] - ev[a] - ev[b]);
        os += t * t * inv_d;
        ss += t * (t - tx) * inv_d;
    }
    s_os[threadIdx.x] = os;
    s_ss[threadIdx.x] = ss;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            s_os[threadIdx.x] += s_os[threadIdx.x + s];
            s_ss[threadIdx.x] += s_ss[threadIdx.x + s];
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        part_os[blockIdx.x] = s_os[0];
        part_ss[blockIdx.x] = s_ss[0];
    }
}

void setWhy(char* why, int len, const std::string& s)
{
    if (why && len > 0) std::snprintf(why, (size_t)len, "%s", s.c_str());
}

/// Device buffers of one call; freed in the destructor (also on every error return).
struct RiMp2Work {
    double *B = nullptr, *eo = nullptr, *ev = nullptr, *K = nullptr, *part = nullptr;
    rocblas_handle h = nullptr;
    ~RiMp2Work()
    {
        for (double* p : { B, eo, ev, K, part })
            if (p) (void)hipFree(p);
        destroyBlas(h);
    }
};

double msSince(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace
}  // namespace qmhip

// RI-MP2 pair energies on the device; returns 1 on success, 0 with a reason in `why`.
// Claude Generated (Oct 2026). HIP (Nov 2026, WP7): same signature as curcuma_cuda_qm_rimp2_energy.
extern "C" int curcuma_rocm_qm_rimp2_energy(const qmint::QMGpuRIMP2Input* in, qmint::QMGpuRIMP2Output* out, char* why,
                                            int whylen)
{
    using namespace qmhip;
    if (!in || !out) { setWhy(why, whylen, "null argument"); return 0; }
    const int o = in->o, v = in->v, naux = in->naux;
    *out = qmint::QMGpuRIMP2Output();
    if (o <= 0 || v <= 0) return 1;
    if (!in->B || naux <= 0) { setWhy(why, whylen, "no B tensor"); return 0; }
    const size_t ov = (size_t)o * v;
    if (ov > (size_t)2147483647) {
        setWhy(why, whylen, "dimensions too large for 32-bit rocBLAS arguments");
        return 0;
    }
    if (in->device >= 0 && hipSetDevice(in->device) != hipSuccess) { setWhy(why, whylen, "hipSetDevice failed"); return 0; }

    RiMp2Work w;
    auto fail = [&](const std::string& what) {
        (void)hipGetLastError();  // clear a sticky non-fatal error for the CPU fallback
        setWhy(why, whylen, what);
        return 0;
    };
#define RIMP2_HIP(call, what) QMHIP_CHECK_FAIL(call, what)
#define RIMP2_BLAS(call, what) QMHIP_BLAS_FAIL(call, what)

    const auto t0 = std::chrono::steady_clock::now();
    RIMP2_BLAS(createBlas(w.h), "rocblas handle creation");  // default math mode: plain FP64; atomics off

    // Memory: B (o v naux) + one batch of ib v o v doubles.
    size_t free_b = 0, total_b = 0;
    RIMP2_HIP(hipMemGetInfo(&free_b, &total_b), "hipMemGetInfo");
    double avail = (double)free_b;
    if (in->max_device_mb > 0.0) avail = std::min(avail, in->max_device_mb * 1.0e6);
    avail -= (double)(ov * naux + o + v + 2 * kRedBlocks) * 8.0;
    avail *= 0.9;  // rocBLAS workspace and fragmentation
    const double per_i = (double)v * ov * 8.0;
    if (in->batch_mb > 0.0) avail = std::min(avail, std::max(per_i, in->batch_mb * 1.0e6));  // at least one i
    const int batch = (int)std::min<double>(o, std::floor(avail / per_i));
    if (batch < 1)
        return fail("device memory too small (" + std::to_string((long long)(free_b / 1000000)) + " MB free, need "
                    + std::to_string((long long)(((double)ov * naux * 8.0 + per_i) / 1.0e6)) + " MB)");
    if ((size_t)batch * v > (size_t)2147483647) return fail("batch too large for 32-bit rocBLAS arguments");

    RIMP2_HIP(hipMalloc(&w.B, ov * naux * sizeof(double)), "hipMalloc B");
    RIMP2_HIP(hipMalloc(&w.eo, (size_t)o * sizeof(double)), "hipMalloc eo");
    RIMP2_HIP(hipMalloc(&w.ev, (size_t)v * sizeof(double)), "hipMalloc ev");
    RIMP2_HIP(hipMalloc(&w.part, 2 * kRedBlocks * sizeof(double)), "hipMalloc partials");
    RIMP2_HIP(hipMalloc(&w.K, (size_t)batch * v * ov * sizeof(double)), "hipMalloc batch buffer");
    RIMP2_HIP(hipMemcpy(w.B, in->B, ov * naux * sizeof(double), hipMemcpyHostToDevice), "upload B");
    RIMP2_HIP(hipMemcpy(w.eo, in->eo, (size_t)o * sizeof(double), hipMemcpyHostToDevice), "upload eo");
    RIMP2_HIP(hipMemcpy(w.ev, in->ev, (size_t)v * sizeof(double), hipMemcpyHostToDevice), "upload ev");
    RIMP2_HIP(hipDeviceSynchronize(), "upload sync");
    out->t_upload_ms = msSince(t0);

    const double one = 1.0, zero = 0.0;
    std::vector<double> part(2 * kRedBlocks);
    double e_os = 0.0, e_ss = 0.0;
    int nbatches = 0;
    for (int i0 = 0; i0 < o; i0 += batch) {
        const int ib = std::min(batch, o - i0);
        ++nbatches;
        const auto tg = std::chrono::steady_clock::now();
        RIMP2_BLAS(gemm(w.h, OP_T, OP_N, (int)ov, ib * v, naux, &one, w.B, naux,
                                 w.B + (size_t)i0 * v * naux, naux, &zero, w.K, (int)ov),
                     "(ia|jb) DGEMM");
        RIMP2_HIP(hipDeviceSynchronize(), "GEMM");
        out->t_gemm_ms += msSince(tg);

        const auto te = std::chrono::steady_clock::now();
        riMp2PairEnergyKernel<<<kRedBlocks, kRedThreads>>>(w.K, w.eo, w.ev, i0, ib, o, v, w.part, w.part + kRedBlocks);
        RIMP2_HIP(hipGetLastError(), "pair-energy kernel launch");
        RIMP2_HIP(hipMemcpy(part.data(), w.part, part.size() * sizeof(double), hipMemcpyDeviceToHost), "partials download");
        for (int k = 0; k < kRedBlocks; ++k) {
            e_os += part[k];
            e_ss += part[kRedBlocks + k];
        }
        out->t_energy_ms += msSince(te);
    }
#undef RIMP2_HIP
#undef RIMP2_BLAS
    out->e_os = e_os;
    out->e_ss = e_ss;
    out->batch = batch;
    out->nbatches = nbatches;
    return 1;
}
