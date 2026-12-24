/*
 * < EEQ kernels: techniques of the SYCL port brought to CUDA >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): CUDA versions of techniques of sycl/gfnff_kernels_sycl.cu (docs/GFNFF_SYCL.md, "Candidates
 * for CUDA and ROCm"). Included at the end of eeq_solver_gpu.cu, only without USE_SYCL (scripts/cuda2sycl.py never sees it).
 */
#pragma once
#ifndef USE_SYCL

#include "fp32_pair.cuh"

/// k_eeq_free_reduce with eight loads in flight: the same additions in the same order, same bits.
__global__ void k_eeq_free_reduce_cu(int N, int nT, const double* __restrict__ P, double* __restrict__ y)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const double* p = P + i;
    const size_t n = N;
    double s = 0.0;
    int b = 0;
    for (; b + 8 <= nT; b += 8, p += 8 * n) {
        const double v0 = p[0], v1 = p[n], v2 = p[2 * n], v3 = p[3 * n], v4 = p[4 * n], v5 = p[5 * n], v6 = p[6 * n], v7 = p[7 * n];
        s += v0; s += v1; s += v2; s += v3; s += v4; s += v5; s += v6; s += v7;
    }
    for (; b < nT; ++b, p += n) s += *p;
    y[i] = s;
}

/// k_li_csr_spmv with eight entries in flight; the products are added in the same order with the fused multiply-add the
/// compiler forms in k_li_csr_spmv (s += v x), so the bits are the same (checked with the md5 gate).
__global__ void k_li_csr_spmv_cu(int nrows, const int* __restrict__ rp, const int* __restrict__ col, const double* __restrict__ val,
                                 const double* __restrict__ x, double* __restrict__ y, int subtract)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nrows) return;
    const int end = rp[i + 1];
    double s = 0.0;
    for (int e = rp[i]; e < end; e += 8) {
        int c[8];
        double v[8], xv[8];
#pragma unroll
        for (int k = 0; k < 8; ++k) {
            const int q = e + k < end ? e + k : end - 1;
            c[k] = col[q];
            v[k] = val[q];
        }
#pragma unroll
        for (int k = 0; k < 8; ++k) xv[k] = x[c[k]];
#pragma unroll
        for (int k = 0; k < 8; ++k)
            if (e + k < end) s = fma(v[k], xv[k], s);
    }
    if (subtract) y[i] -= s; else y[i] = s;
}

/// k_eeq_matvec_free_tiles_f32 with the coordinates taken relative to the first atom of the row tile (subtracted in FP64
/// once per atom) and the differences formed in FP32: no FP64 operation per element (GeForce: FP64 at 1/64 of FP32). The
/// SYCL kernel does the same. The elements differ from the former kernel by the FP32 rounding of the shifted coordinates
/// (relative to r about 1e-7 times the tile extent over r); the matrix is an approximation checked by the FP64 residual.
template <bool SHORT>
__global__ __launch_bounds__(256)
void k_eeq_matvec_free_tiles_f32_cu(int N, const double* __restrict__ cx, const double* __restrict__ cy,
                                    const double* __restrict__ cz, const double* __restrict__ alpha,
                                    const double* __restrict__ gam, double cutoff_sq, const double* __restrict__ x,
                                    double* __restrict__ P, long long t_first)
{
    __shared__ double sxr[128], sxc[128], rows[8][128], cols[128];
    __shared__ float px[128], py[128], pz[128], pa[128];
    const long long t = t_first + blockIdx.x;
    int bi, bj;
    eeq_tile_coords(t, bi, bj);
    const int i0 = bi * 128, j0 = bj * 128;
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    const double ox = cx[i0], oy = cy[i0], oz = cz[i0];
    if (tid < 128) sxr[tid] = (i0 + tid < N) ? x[i0 + tid] : 0.0;
    else {
        const int c = tid - 128, j = j0 + c;
        const bool in = j < N;
        sxc[c] = in ? x[j] : 0.0;
        px[c] = in ? static_cast<float>(cx[j] - ox) : 0.0f;
        py[c] = in ? static_cast<float>(cy[j] - oy) : 0.0f;
        pz[c] = in ? static_cast<float>(cz[j] - oz) : 0.0f;
        pa[c] = in ? static_cast<float>(alpha[j]) : 1.0f;
    }
    __syncthreads();
    using Acc = typename std::conditional<SHORT, float, double>::type;
    float xi[4], yi[4], zi[4];
    Acc xr[4], acc[4] = { 0, 0, 0, 0 };
    float ai[4], di[4];
    bool in_row[4];
#pragma unroll
    for (int m = 0; m < 4; ++m) {
        const int i = i0 + lane + 32 * m;
        in_row[m] = i < N;
        xi[m] = in_row[m] ? static_cast<float>(cx[i] - ox) : 0.0f;
        yi[m] = in_row[m] ? static_cast<float>(cy[i] - oy) : 0.0f;
        zi[m] = in_row[m] ? static_cast<float>(cz[i] - oz) : 0.0f;
        ai[m] = in_row[m] ? static_cast<float>(alpha[i]) : 1.0f;
        di[m] = (in_row[m] && bi == bj) ? static_cast<float>(gam[i] + TSQRT2PI_GPU / sqrt(alpha[i])) : 0.0f;
        xr[m] = static_cast<Acc>(sxr[lane + 32 * m]);
    }
    const float cut = static_cast<float>(cutoff_sq);
    const float far2 = static_cast<float>(d_cff_x2_eeq);
#pragma unroll 2
    for (int k = 0; k < 16; ++k) {
        const int c = 16 * w + k;
        const int j = j0 + c;
        const Acc xc = static_cast<Acc>(sxc[c]);
        Acc s = 0;
#pragma unroll
        for (int m = 0; m < 4; ++m) {
            float a = 0.0f;
            if (in_row[m] && j < N) {
                if (i0 + lane + 32 * m == j) a = di[m];
                else {
                    const float dx = xi[m] - px[c];
                    const float dy = yi[m] - py[c];
                    const float dz = zi[m] - pz[c];
                    const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
                    if (!(cut > 0.0f && r2 > cut)) {
                        const float asum = ai[m] + pa[c];
                        a = rsqrtf(r2);
                        if (r2 < far2 * asum) a *= erff(r2 * a * rsqrtf(asum));
                    }
                }
            }
            acc[m] = fma(static_cast<Acc>(a), xc, acc[m]);
            s = fma(static_cast<Acc>(a), xr[m], s);
        }
        for (int o = 16; o > 0; o >>= 1) s += __shfl_down_sync(0xffffffffu, s, o);
        if (lane == 0) cols[c] = s;
    }
#pragma unroll
    for (int m = 0; m < 4; ++m) rows[w][lane + 32 * m] = acc[m];
    __syncthreads();
    if (tid < 128) {
        if (i0 + tid < N) {
            double s = 0.0;
            for (int q = 0; q < 8; ++q) s += rows[q][tid];
            P[static_cast<size_t>(bj) * N + i0 + tid] = s;
        }
        if (bi != bj && j0 + tid < N) P[static_cast<size_t>(bi) * N + j0 + tid] = cols[tid];
    }
}

/// Opt-in (-gfnff.dev_cuda_eeq_check_xe 1, Dec 2026): port of k_eeq_matvec_free_tiles_sycl, the FP64 check product of the
/// matrix-free CG. Far pairs (erf = 1) in FP32 pairs relative to the first atom of the row tile; near pairs are marked and
/// evaluated afterwards with the FP64 element of k_eeq_matvec_free_tiles. Changes the rounding (about 1e-14 per far element).
__global__ __launch_bounds__(256)
void k_eeq_matvec_free_tiles_xe_cu(int N, int nT, const double* __restrict__ cx, const double* __restrict__ cy,
                                   const double* __restrict__ cz, const double* __restrict__ alpha,
                                   const double* __restrict__ gam, double cutoff_sq, const double* __restrict__ x,
                                   double* __restrict__ P, long long t_first)
{
    constexpr int T = 128;
    __shared__ double sx[T], sy[T], sz[T], sa[T], sv[T];
    __shared__ TwPair px[T], py[T], pz[T], pv[T], wcs[8][64];
    __shared__ float pc[T];
    __shared__ double rs[2][T];
    __shared__ unsigned long long fcol[T];
    int bi, bj;
    eeq_tile_coords(t_first + blockIdx.x, bi, bj);
    const int i0 = bi * T, j0 = bj * T;
    const int tid = threadIdx.x, lane = tid & 31, w = tid >> 5;
    const double cff = d_cff_x2_eeq;
    const double ox = cx[i0], oy = cy[i0], oz = cz[i0];
    if (tid < T) {
        const int j = j0 + tid;
        const bool in = j < N;
        sx[tid] = in ? cx[j] : 0.0; sy[tid] = in ? cy[j] : 0.0; sz[tid] = in ? cz[j] : 0.0;
        sa[tid] = in ? alpha[j] : 1.0; sv[tid] = in ? x[j] : 0.0;
        fcol[tid] = 0ull;
        px[tid] = tw_split(sx[tid] - ox); py[tid] = tw_split(sy[tid] - oy); pz[tid] = tw_split(sz[tid] - oz);
        pv[tid] = tw_split(sv[tid]);
        pc[tid] = __fmul_rn(__double2float_rn(cff * sa[tid]), 1.f + 1e-6f);
    }
    wcs[w][lane] = TwPair { 0.f, 0.f }; wcs[w][lane + 32] = TwPair { 0.f, 0.f };
    __syncthreads();
    const double rc2 = cutoff_sq > 0.0 ? cutoff_sq : 1e300;
    const int rl = 32 * (w & 3) + lane, i = i0 + rl;
    const bool row_in = i < N, diag_tile = bi == bj;
    const double xi = row_in ? cx[i] : 0.0, yi = row_in ? cy[i] : 0.0, zi = row_in ? cz[i] : 0.0;
    const double ai = row_in ? alpha[i] : 1.0, vi = row_in ? x[i] : 0.0;
    const int c0 = 64 * (w >> 2), ncol = N - j0;
    const TwPair xp = tw_split(xi - ox), yp = tw_split(yi - oy), zp = tw_split(zi - oz), vp = tw_split(vi);
    const float ci = __fmul_rn(__double2float_rn(cff * ai), 1.f + 1e-6f);
    const float rcf = __fmul_rn(__double2float_rn(fmin(rc2, 1e38)), 1.f - 1e-6f);
    TwPair rfar { 0.f, 0.f };
    unsigned near[2] = { 0u, 0u };
    for (int sub = 0; sub < 2; ++sub) {
        for (int k = 0; k < 32; ++k) {
            const int cb = (lane + k) & 31, cw = sub * 32 + cb, cl = c0 + cw;   // 32 different columns per warp
            if (row_in && cl < ncol) {
                const TwPair r2 = tw_norm2(tw_diff(xp, px[cl]), tw_diff(yp, py[cl]), tw_diff(zp, pz[cl]));
                if (!(r2.h > __fadd_rn(ci, pc[cl]))) near[sub] |= 1u << cb;   // also the diagonal element
                else if (!(r2.h > rcf) || tw_value(r2) <= rc2) {
                    const TwPair a = tw_rsqrt_pair2(r2);
                    tw_add(rfar, tw_mul(a, pv[cl]));
                    if (!diag_tile) tw_add(wcs[w][cw], tw_mul(a, vp));
                }
            }
            __syncwarp();
        }
    }
    double racc = tw_value(rfar);
    for (int sub = 0; sub < 2; ++sub) {
        for (unsigned m = near[sub]; m; m &= m - 1) {
            const int cl = c0 + sub * 32 + (__ffs(static_cast<int>(m)) - 1);
            const double a = (diag_tile && cl == rl) ? gam[i] + TSQRT2PI_GPU / sqrt(ai)
                : eeq_offdiag_rsqrt(xi, yi, zi, ai, sx[cl], sy[cl], sz[cl], sa[cl], cutoff_sq);
            racc = fma(a, sv[cl], racc);
            if (!diag_tile) atomicAdd(&fcol[cl], static_cast<unsigned long long>(llrint(a * vi * GFNFF_FIX_FORCE)));
        }
    }
    rs[w >> 2][rl] = racc;
    __syncthreads();
    if (tid < T) {
        if (i0 + tid < N) P[static_cast<size_t>(bj) * N + i0 + tid] = rs[0][tid] + rs[1][tid];
        if (!diag_tile && j0 + tid < N) {
            const int h = tid >> 6, cw = tid & 63;
            P[static_cast<size_t>(bi) * N + j0 + tid] =
                (((tw_value(wcs[4 * h][cw]) + tw_value(wcs[4 * h + 1][cw])) + tw_value(wcs[4 * h + 2][cw])) + tw_value(wcs[4 * h + 3][cw]))
                + static_cast<double>(static_cast<long long>(fcol[tid])) * (1.0 / GFNFF_FIX_FORCE);
        }
    }
}

#endif // USE_SYCL
