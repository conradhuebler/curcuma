/*
 * <Device Ewald sum of the GFN-FF Gaussian charges (ROCm/HIP)>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (Nov 24, 2026, ROCm parity B1): HIP port of cuda/ewald_gpu.cu (GfnffEwaldGPU, S3), statement for
 * statement; differences: 64-bit shuffle masks with width 32 (GRP), the ballot of k_ew_fill shifted to the 32-lane
 * group, hipcub instead of cub, hipHostMalloc for the pinned buffers. See ewald_hip.h; the formulas are those of
 * ewald.h/.cpp (B0/B2/N1), referenced per kernel below. 🤖 AI-generated, ⚙️ machine-tested (gfx1200).
 * Claude Generated (Dec 17, 2026): smooth PME reciprocal part (-gfnff.pme true), port of the CUDA PME of
 * cuda/ewald_gpu.cu with an own FFT (no hipFFT), see the PME section below and docs/GFNFF_PME.md.
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "ewald_hip.h"

#include <hip/hip_runtime.h>
#include <hipcub/hipcub.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {

constexpr unsigned long long FULL_MASK = 0xFFFFFFFFFFFFFFFFull;  ///< HIP shuffles take a 64-bit mask
constexpr int GRP = 32;             ///< lanes per "warp" of the CUDA kernels (shuffle width; wave32 or wave64)
constexpr int KGROUP = 8;           ///< k vectors per structure-factor group (same n_x, n_y, consecutive n_z)
constexpr int KPASS_ATOMS = 128;    ///< atoms per block of the per-atom reciprocal pass
constexpr double TWO_OVER_SQRT_PI = 1.1283791670955126;  ///< 2/sqrt(pi)
constexpr double SQRT_PI = 1.7724538509055159;

__device__ __forceinline__ double ew_mic(double d, double L, double inv_L)
{
    double s = d * inv_L;  // PBCUtils::minimumImageOrtho
    s -= rint(s);
    return L * s;
}

__device__ __forceinline__ float ew_micf(float d, float L, float inv_L)
{
    float s = d * inv_L;
    s -= rintf(s);
    return L * s;
}

/// EwaldSum pairKernel (ewald.cpp) for Gaussian charges: K = erfc(a r)/r - erfc(g r)/r (g r < 6), dK/dr
__device__ __forceinline__ double ew_pair_kernel(double r, double alpha, double alp_sum, double& dK)
{
    const double erfc_ar = erfc(alpha * r);
    const double inv_r = 1.0 / r;
    dK = -erfc_ar * inv_r * inv_r - (2.0 * alpha / SQRT_PI) * exp(-alpha * alpha * r * r) * inv_r;
    double K = erfc_ar * inv_r;
    const double g = 1.0 / sqrt(alp_sum);
    const double x = g * r;
    if (x < curcuma::ewald::GAUSSIAN_CORRECTION_XMAX) {
        const double erfc_g = erfc(x);
        K -= erfc_g * inv_r;
        dK += erfc_g * inv_r * inv_r + g * TWO_OVER_SQRT_PI * exp(-x * x) * inv_r;
    }
    return K;
}

struct CellArgs {
    double L[3], inv_L[3];
    float Lf[3], inv_Lf[3];
    double rc2;
    float rcf2;   ///< (r_cut + 0.05 Bohr)^2: FP32 pre-screen
};

/// Float copy of the positions wrapped into [0, L) (pre-screen only)
__global__ void k_ew_wrapf(int N, const double* __restrict__ pos, CellArgs c, float* __restrict__ pf)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * N) return;
    const int a = t % 3;
    double s = pos[t] * c.inv_L[a];
    s -= floor(s);
    pf[t] = static_cast<float>(c.L[a] * s);
}

/// FP32 candidate test (wrapped float positions, margin in rcf2). The exact FP64 test r^2 < r_cut^2 is made per entry
/// in k_ew_kernel: a candidate outside r_cut gets K = dK = 0, which is the same sum as leaving it out.
__device__ __forceinline__ bool ew_candidate(int j, const float* __restrict__ pf, const CellArgs& c, float fx, float fy, float fz)
{
    const float ex = ew_micf(pf[3 * j] - fx, c.Lf[0], c.inv_Lf[0]);
    const float ey = ew_micf(pf[3 * j + 1] - fy, c.Lf[1], c.inv_Lf[1]);
    const float ez = ew_micf(pf[3 * j + 2] - fz, c.Lf[2], c.inv_Lf[2]);
    return ex * ex + ey * ey + ez * ez < c.rcf2;
}

/// One warp per atom i: number of candidates j != i (count[N] = 0 for the scan)
__global__ void k_ew_count(int N, const float* __restrict__ pf, CellArgs c, int* __restrict__ count)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i > N) return;
    if (i == N) { if (lane == 0) count[N] = 0; return; }
    const float fx = pf[3 * i], fy = pf[3 * i + 1], fz = pf[3 * i + 2];
    int n = 0;
    for (int j = lane; j < N; j += 32)
        if (j != i && ew_candidate(j, pf, c, fx, fy, fz)) ++n;
    for (int o = 16; o > 0; o >>= 1) n += __shfl_down_sync(FULL_MASK, n, o, GRP);
    if (lane == 0) count[i] = n;
}

/// One warp per atom i: candidates in ascending j, owner atom per entry
__global__ void k_ew_fill(int N, const float* __restrict__ pf, CellArgs c, const int* __restrict__ start, int* __restrict__ nbr,
    int* __restrict__ owner)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const float fx = pf[3 * i], fy = pf[3 * i + 1], fz = pf[3 * i + 2];
    int off = start[i];
    for (int base = 0; base < N; base += 32) {
        const int j = base + lane;
        const bool hit = (j < N && j != i) && ew_candidate(j, pf, c, fx, fy, fz);
        // the 32-lane group's bits of the wavefront ballot (wave64: upper half for lanes 32..63)
        const unsigned long long wb = __ballot(hit ? 1 : 0);
        const unsigned m = static_cast<unsigned>(warpSize == 64 ? (wb >> (threadIdx.x & 32)) : wb);
        if (hit) {
            const int e = off + __popc(m & ((1u << lane) - 1u));
            nbr[e] = j;
            owner[e] = i;
        }
        off += __popc(m);
    }
}

// ---- Cell list for the candidate search (Claude Generated, Dec 17 2026; port of the CUDA cell list of b62c5f7b in
// cuda/ewald_gpu.cu). Same predicate (ew_candidate) as k_ew_count / k_ew_fill, tested against the atoms of the 27
// surrounding cells instead of all N; each row is sorted by j afterwards (k_ew_sort_rows), so nbr/owner are the list of
// the all-pairs kernels entry for entry. The cell-list helpers of gfnff_rocm.hip (buildPairCellListHip) live on the
// workspace impl and take FP64 positions; this search runs on the FP32 wrapped copy pf of the pre-screen, as on CUDA.
// -gfnff.dev_ewald_cells 0 keeps the all-pairs search.

__device__ __forceinline__ int ew_cell_coord(float x, float L, int n)
{
    const int c = static_cast<int>(x / L * static_cast<float>(n));
    return c < 0 ? 0 : (c >= n ? n - 1 : c);
}

__global__ void k_ew_cell_id(int N, const float* __restrict__ pf, CellArgs c, int3 nc, int* __restrict__ cid, int* __restrict__ atom)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    cid[i] = (ew_cell_coord(pf[3 * i], c.Lf[0], nc.x) * nc.y + ew_cell_coord(pf[3 * i + 1], c.Lf[1], nc.y)) * nc.z
        + ew_cell_coord(pf[3 * i + 2], c.Lf[2], nc.z);
    atom[i] = i;
}

/// first position of cell b in the sorted cell ids, b = 0 .. ncell (start[ncell] = N)
__global__ void k_ew_cell_start(int N, int ncell, const int* __restrict__ cid_sorted, int* __restrict__ start)
{
    const int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b > ncell) return;
    int lo = 0, hi = N;
    while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (cid_sorted[mid] < b) lo = mid + 1; else hi = mid;
    }
    start[b] = lo;
}

/// One 32-lane group per atom. FILL false: count[i] = number of candidates; FILL true: nbr (unsorted) and owner from
/// start[i]. All 32 lanes of a group run the same iterations (bounds depend on i only), so the group's half of the
/// wavefront ballot is complete also on wave64 (the other half may be another atom; its bits are shifted away).
template <bool FILL>
__global__ void k_ew_cells(int N, const float* __restrict__ pf, CellArgs c, int3 nc, const int* __restrict__ cell_start,
    const int* __restrict__ atoms, int* __restrict__ count, const int* __restrict__ start, int* __restrict__ nbr, int* __restrict__ owner)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i > N || (FILL && i == N)) return;
    if (i == N) { if (lane == 0) count[N] = 0; return; }
    const float fx = pf[3 * i], fy = pf[3 * i + 1], fz = pf[3 * i + 2];
    const int cx = ew_cell_coord(fx, c.Lf[0], nc.x), cy = ew_cell_coord(fy, c.Lf[1], nc.y), cz = ew_cell_coord(fz, c.Lf[2], nc.z);
    int n = 0;
    int off = FILL ? start[i] : 0;
    for (int ox = -1; ox <= 1; ++ox)
        for (int oy = -1; oy <= 1; ++oy)
            for (int oz = -1; oz <= 1; ++oz) {
                const int cell = (((cx + ox + nc.x) % nc.x) * nc.y + (cy + oy + nc.y) % nc.y) * nc.z + (cz + oz + nc.z) % nc.z;
                const int b = cell_start[cell], e = cell_start[cell + 1];
                for (int base = b; base < e; base += 32) {
                    int j = -1;
                    bool hit = false;
                    if (base + lane < e) {
                        j = atoms[base + lane];
                        hit = j != i && ew_candidate(j, pf, c, fx, fy, fz);
                    }
                    const unsigned long long wb = __ballot(hit ? 1 : 0);
                    const unsigned m = static_cast<unsigned>(warpSize == 64 ? (wb >> (threadIdx.x & 32)) : wb);
                    if (FILL) {
                        if (hit) {
                            const int slot = off + __popc(m & ((1u << lane) - 1u));
                            nbr[slot] = j;
                            owner[slot] = i;
                        }
                        off += __popc(m);
                    } else
                        n += __popc(m);
                }
            }
    if (!FILL && lane == 0) count[i] = n;
}

constexpr int EW_ROW_SORT_MAX = 2048;   ///< longest row k_ew_sort_rows takes; longer rows: all-pairs fill (same list)

/// One block per row: ascending bitonic sort of the row in shared memory (copy of the CUDA kernel)
__global__ void k_ew_sort_rows(const int* __restrict__ start, const int* __restrict__ in, int* __restrict__ out)
{
    __shared__ int v[EW_ROW_SORT_MAX];
    const int b = start[blockIdx.x], n = start[blockIdx.x + 1] - b;
    int m = 32;
    while (m < n) m <<= 1;
    for (int t = threadIdx.x; t < m; t += blockDim.x) v[t] = t < n ? in[b + t] : 0x7fffffff;
    __syncthreads();
    for (int k = 2; k <= m; k <<= 1)
        for (int j = k >> 1; j > 0; j >>= 1) {
            for (int t = threadIdx.x; t < m; t += blockDim.x) {
                const int u = t ^ j;
                if (u > t) {
                    const int a = v[t], c = v[u];
                    if ((a > c) == ((t & k) == 0)) { v[t] = c; v[u] = a; }
                }
            }
            __syncthreads();
        }
    for (int t = threadIdx.x; t < n; t += blockDim.x) out[b + t] = v[t];
}

/// One thread per entry: exact minimum-image test r^2 < r_cut^2 (FP64, PBCUtils::minimumImageOrtho) and the kernel
__global__ void k_ew_kernel(long long M, const double* __restrict__ pos, const double* __restrict__ alp, CellArgs c, double alpha,
    const int* __restrict__ owner, const int* __restrict__ nbr, double* __restrict__ K, double* __restrict__ dK)
{
    const long long e = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= M) return;
    const int i = owner[e], j = nbr[e];
    const double dx = ew_mic(pos[3 * j] - pos[3 * i], c.L[0], c.inv_L[0]);
    const double dy = ew_mic(pos[3 * j + 1] - pos[3 * i + 1], c.L[1], c.inv_L[1]);
    const double dz = ew_mic(pos[3 * j + 2] - pos[3 * i + 2], c.L[2], c.inv_L[2]);
    const double r2 = dx * dx + dy * dy + dz * dz;
    if (!(r2 < c.rc2)) {
        K[e] = 0.0;
        dK[e] = 0.0;
        return;
    }
    double d;
    K[e] = ew_pair_kernel(sqrt(r2), alpha, alp[i] + alp[j], d);
    dK[e] = d;
}

struct PhaseArgs {
    double* re[3];
    double* im[3];
    int nmax[3];
};

/// cos/sin(2 pi n s), s = wrapped fractional coordinate, n = 0..nmax_a; layout [n * N + i] (EwaldPhaseTable)
__global__ void k_ew_phase(int N, const double* __restrict__ pos, CellArgs c, PhaseArgs t)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= 3 * N) return;
    const int a = idx / N, i = idx % N;
    double s = pos[3 * i + a] * c.inv_L[a];
    s -= floor(s);
    for (int n = 0; n <= t.nmax[a]; ++n) {
        double sn, cs;
        sincospi(2.0 * n * s, &sn, &cs);
        t.re[a][static_cast<size_t>(n) * N + i] = cs;
        t.im[a][static_cast<size_t>(n) * N + i] = sn;
    }
}

struct KArgs {
    const int4* groups;   ///< {first k, count, n_x, n_y}
    const int* knz;       ///< n_z per k
    const double* kw;     ///< kx ky kz weight per k (weight doubled for -k, EwaldSum::kVectorTable)
    int ngroups;
    int nk;
};

/// e_i(k) = exp(i k.r_i) from the phase table: exy for (n_x, n_y), times ez(n_z) (EwaldSum::reciprocalRange signs)
__device__ __forceinline__ void ew_exy(const PhaseArgs& t, int N, int i, int nx, int ny, double& exr, double& exi)
{
    const int ax = nx >= 0 ? nx : -nx, ay = ny >= 0 ? ny : -ny;
    const double xr = t.re[0][static_cast<size_t>(ax) * N + i];
    const double b = (nx >= 0 ? 1.0 : -1.0) * t.im[0][static_cast<size_t>(ax) * N + i];
    const double yr = t.re[1][static_cast<size_t>(ay) * N + i];
    const double d = (ny >= 0 ? 1.0 : -1.0) * t.im[1][static_cast<size_t>(ay) * N + i];
    exr = xr * yr - b * d;
    exi = xr * d + b * yr;
}

/// One block (256 threads) per k group: S(k) = sum_i x_i e_i(k), fixed-order warp/block tree. Per atom the products
/// x exy are formed once per group, then each k costs four FMA (sign of n_z by a block-uniform branch). Also writes
/// Sw(k) = 2 w_k S(k), the factor of the per-atom passes.
__global__ void k_ew_sf(int N, KArgs k, PhaseArgs t, const double* __restrict__ x, double* __restrict__ S, double* __restrict__ Sw)
{
    const int4 g = k.groups[blockIdx.x];
    double ar[KGROUP], ai[KGROUP];
    int nz[KGROUP];
#pragma unroll
    for (int c = 0; c < KGROUP; ++c) {
        ar[c] = ai[c] = 0.0;
        nz[c] = (c < g.y) ? k.knz[g.x + c] : 0;
    }
    for (int i = threadIdx.x; i < N; i += blockDim.x) {
        double exr, exi;
        ew_exy(t, N, i, g.z, g.w, exr, exi);
        const double pr = x[i] * exr, pi = x[i] * exi;
#pragma unroll
        for (int c = 0; c < KGROUP; ++c) {
            if (c < g.y) {
                const int az = nz[c] >= 0 ? nz[c] : -nz[c];
                const double zr = t.re[2][static_cast<size_t>(az) * N + i];
                const double zi = t.im[2][static_cast<size_t>(az) * N + i];
                if (nz[c] >= 0) {   // e = exy (zr + i zi)
                    ar[c] += pr * zr - pi * zi;
                    ai[c] += pr * zi + pi * zr;
                } else {            // e = exy (zr - i zi)
                    ar[c] += pr * zr + pi * zi;
                    ai[c] += pi * zr - pr * zi;
                }
            }
        }
    }
    __shared__ double sh[8][2 * KGROUP];
    const int warp = threadIdx.x / 32, lane = threadIdx.x & 31;
#pragma unroll
    for (int c = 0; c < KGROUP; ++c) {
        double vr = ar[c], vi = ai[c];
        for (int o = 16; o > 0; o >>= 1) {
            vr += __shfl_down_sync(FULL_MASK, vr, o, GRP);
            vi += __shfl_down_sync(FULL_MASK, vi, o, GRP);
        }
        if (lane == 0) { sh[warp][2 * c] = vr; sh[warp][2 * c + 1] = vi; }
    }
    __syncthreads();
    const int nw = blockDim.x / 32;
    if (threadIdx.x < 2 * g.y) {
        double s = 0.0;
        for (int w = 0; w < nw; ++w) s += sh[w][threadIdx.x];
        const int kk = g.x + threadIdx.x / 2;
        S[2 * g.x + threadIdx.x] = s;  // [2 k] = Re, [2 k + 1] = Im
        Sw[2 * g.x + threadIdx.x] = 2.0 * k.kw[4 * kk + 3] * s;
    }
}

/// Per-atom reciprocal pass over the groups of one slice, partial results per slice (summed in slice order later).
///  potentials: phi_i += Re(conj(e_i) Sw) = exr U + exi V, U = sum_c (zr Swr + zi Swi), V = sum_c (zr Swi - zi Swr)
///  gradient:   g_i  += q_i Im(conj(e_i) Sw) k = q_i (exr P - exi O) k with P = zr Swi - zi Swr, O = zi Swi + zr Swr
///  (e = exy ez, ez = zr + i zi with zi carrying the sign of n_z). (k_x, k_y) are fixed per group, k_z per k.
template <bool GRAD>
__global__ void k_ew_kpass(int N, KArgs k, PhaseArgs t, const double* __restrict__ Sw, const double* __restrict__ q,
    int nslice, double* __restrict__ part)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int sl = blockIdx.y;
    if (i >= N) return;
    const int gb = static_cast<int>(static_cast<long long>(k.ngroups) * sl / nslice);
    const int ge = static_cast<int>(static_cast<long long>(k.ngroups) * (sl + 1) / nslice);
    double p0 = 0.0, p1 = 0.0, p2 = 0.0;
    for (int gi = gb; gi < ge; ++gi) {
        const int4 g = k.groups[gi];
        double exr, exi;
        ew_exy(t, N, i, g.z, g.w, exr, exi);
        double U = 0.0, V = 0.0, Tz = 0.0;
        for (int c = 0; c < g.y; ++c) {
            const int kk = g.x + c;
            const int nz = k.knz[kk];
            const int az = nz >= 0 ? nz : -nz;
            const double zr = t.re[2][static_cast<size_t>(az) * N + i];
            const double zi = (nz >= 0 ? 1.0 : -1.0) * t.im[2][static_cast<size_t>(az) * N + i];
            const double Sr = Sw[2 * kk], Si = Sw[2 * kk + 1];
            if (GRAD) {
                const double P = zr * Si - zi * Sr, O = zi * Si + zr * Sr;
                const double tk = exr * P - exi * O;
                U += tk;                    // sum over the group (k_x, k_y common)
                Tz += tk * k.kw[4 * kk + 2];
            } else {
                U += zr * Sr + zi * Si;
                V += zr * Si - zi * Sr;
            }
        }
        if (GRAD) {
            p0 += U * k.kw[4 * g.x];
            p1 += U * k.kw[4 * g.x + 1];
            p2 += Tz;
        } else {
            p0 += exr * U + exi * V;
        }
    }
    const size_t o = static_cast<size_t>(sl) * N + i;
    if (GRAD) {
        const double qi = q[i];
        part[3 * o] = qi * p0;
        part[3 * o + 1] = qi * p1;
        part[3 * o + 2] = qi * p2;
    } else {
        part[o] = p0;
    }
}

/// One warp per atom: y_i = sum_j K_ij x_j + sum_slices recip part (potentials, the pcg operator)
__global__ void k_ew_real_pot(int N, const int* __restrict__ start, const int* __restrict__ nbr, const double* __restrict__ K,
    const double* __restrict__ x, int nslice, const double* __restrict__ part, double* __restrict__ y)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    double s = 0.0;
    for (int e = start[i] + lane; e < start[i + 1]; e += 32) s += K[e] * x[nbr[e]];
    for (int o = 16; o > 0; o >>= 1) s += __shfl_down_sync(FULL_MASK, s, o, GRP);
    if (lane == 0) {
        double r = 0.0;
        for (int sl = 0; sl < nslice; ++sl) r += part[static_cast<size_t>(sl) * N + i];
        y[i] = s + r;
    }
}

/// One warp per atom: real-space energy share 1/2 q_i sum_j K q_j, gradient -sum_j q_i q_j dK/r d_ij (d = r_j - r_i),
/// virial share 1/2 sum_j (-q_i q_j dK/r) d_a d_b (EwaldSum::realSpaceRangeCached / realSpaceVirialRange, each pair
/// seen from both atoms); the gradient adds the reciprocal slices.
template <bool GRAD, bool VIR>
__global__ void k_ew_real_eg(int N, const double* __restrict__ pos, CellArgs c, const int* __restrict__ start,
    const int* __restrict__ nbr, const double* __restrict__ K, const double* __restrict__ dK, const double* __restrict__ q,
    int nslice, const double* __restrict__ part, double* __restrict__ e_atom, double* __restrict__ gx,
    double* __restrict__ gy, double* __restrict__ gz, double* __restrict__ v_atom)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const double qi = q[i];
    const double pix = pos[3 * i], piy = pos[3 * i + 1], piz = pos[3 * i + 2];
    double e = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0;
    double v[6] = { 0, 0, 0, 0, 0, 0 };  // xx yy zz xy xz yz
    for (int ee = start[i] + lane; ee < start[i + 1]; ee += 32) {
        const int j = nbr[ee];
        const double qj = q[j];
        e += K[ee] * qj;
        if (GRAD) {
            const double dx = ew_mic(pos[3 * j] - pix, c.L[0], c.inv_L[0]);
            const double dy = ew_mic(pos[3 * j + 1] - piy, c.L[1], c.inv_L[1]);
            const double dz = ew_mic(pos[3 * j + 2] - piz, c.L[2], c.inv_L[2]);
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            const double f = qi * qj * dK[ee] / r;
            g0 -= f * dx;
            g1 -= f * dy;
            g2 -= f * dz;
            if (VIR) {
                const double h = -0.5 * f;
                v[0] += h * dx * dx; v[1] += h * dy * dy; v[2] += h * dz * dz;
                v[3] += h * dx * dy; v[4] += h * dx * dz; v[5] += h * dy * dz;
            }
        }
    }
    for (int o = 16; o > 0; o >>= 1) {
        e += __shfl_down_sync(FULL_MASK, e, o, GRP);
        if (GRAD) {
            g0 += __shfl_down_sync(FULL_MASK, g0, o, GRP);
            g1 += __shfl_down_sync(FULL_MASK, g1, o, GRP);
            g2 += __shfl_down_sync(FULL_MASK, g2, o, GRP);
        }
        if (VIR)
            for (int a = 0; a < 6; ++a) v[a] += __shfl_down_sync(FULL_MASK, v[a], o, GRP);
    }
    if (lane == 0) {
        e_atom[i] = 0.5 * qi * e;
        if (GRAD) {
            double r0 = 0.0, r1 = 0.0, r2 = 0.0;
            for (int sl = 0; sl < nslice; ++sl) {
                const size_t o = 3 * (static_cast<size_t>(sl) * N + i);
                r0 += part[o];
                r1 += part[o + 1];
                r2 += part[o + 2];
            }
            gx[i] = g0 + r0;
            gy[i] = g1 + r1;
            gz[i] = g2 + r2;
        }
        if (VIR)
            for (int a = 0; a < 6; ++a) v_atom[6 * static_cast<size_t>(i) + a] = v[a];
    }
}

/// One block of 1024 threads: sum of `nval` values per item over n items in fixed order (strided + tree)
template <int NV>
__global__ void k_ew_sum_items(int n, const double* __restrict__ vals, double* __restrict__ out)
{
    double s[NV];
#pragma unroll
    for (int a = 0; a < NV; ++a) s[a] = 0.0;
    for (int it = threadIdx.x; it < n; it += blockDim.x)
#pragma unroll
        for (int a = 0; a < NV; ++a) s[a] += vals[static_cast<size_t>(it) * NV + a];
    __shared__ double sh[32][NV];
    const int warp = threadIdx.x / 32, lane = threadIdx.x & 31;
#pragma unroll
    for (int a = 0; a < NV; ++a) {
        double v = s[a];
        for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(FULL_MASK, v, o, GRP);
        if (lane == 0) sh[warp][a] = v;
    }
    __syncthreads();
    if (threadIdx.x < NV) {
        double t = 0.0;
        for (int w = 0; w < static_cast<int>(blockDim.x / 32); ++w) t += sh[w][threadIdx.x];
        out[threadIdx.x] = t;
    }
}

/// Per k: E_k = w |S|^2 and E_k [delta_ab - 2 k_a k_b (1/k^2 + 1/(4 a^2))] (EwaldSum::reciprocalVirialRange)
__global__ void k_ew_kitems(int nk, const double* __restrict__ kw, const double* __restrict__ S, double alpha,
    double* __restrict__ items)
{
    const int kk = blockIdx.x * blockDim.x + threadIdx.x;
    if (kk >= nk) return;
    const double kx = kw[4 * kk], ky = kw[4 * kk + 1], kz = kw[4 * kk + 2];
    const double Sr = S[2 * kk], Si = S[2 * kk + 1];
    const double ek = kw[4 * kk + 3] * (Sr * Sr + Si * Si);
    const double k2 = kx * kx + ky * ky + kz * kz;
    const double cc = 2.0 * (1.0 / k2 + 1.0 / (4.0 * alpha * alpha));
    double* o = items + 7 * static_cast<size_t>(kk);
    o[0] = ek;
    o[1] = ek * (1.0 - cc * kx * kx);
    o[2] = ek * (1.0 - cc * ky * ky);
    o[3] = ek * (1.0 - cc * kz * kz);
    o[4] = -ek * cc * kx * ky;
    o[5] = -ek * cc * kx * kz;
    o[6] = -ek * cc * ky * kz;
}

// ---- Smooth particle-mesh reciprocal sum (Claude Generated, Dec 17, 2026; -gfnff.pme true). Port of the CUDA PME of
// cuda/ewald_gpu.cu (same weights, fixed-point spread, influence function, gather); method and reference in pme.h
// (PmeHostOps). Differences to CUDA: complex-to-complex FFT on the full mesh by the LDS Stockham passes below instead of
// cuFFT D2Z/Z2D (hipFFT/rocFFT are not part of the ROCm installation this plugin is built against), energy and virial
// items summed per block in fixed order instead of stored per mesh point. It replaces phase table, k_ew_sf and
// k_ew_kpass; the real-space kernels stay. AI-generated, machine-tested on one RX 9060 XT (gfx1200).

/// Per atom and axis: B-spline weights M_p(f + j), their derivatives and the mesh indices floor(u) - j
__global__ void k_pme_weights(int N, int p, int3 K, const double* __restrict__ pos, CellArgs c, double* __restrict__ w,
    double* __restrict__ dw, int* __restrict__ idx)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * N) return;
    const int a = t % 3;
    const int Ka = a == 0 ? K.x : (a == 1 ? K.y : K.z);
    const double u = pos[t] * c.inv_L[a] * Ka;
    const double fl = floor(u), f = u - fl;
    double m[12], low[12], old[12];
    for (int j = 0; j < p; ++j) m[j] = low[j] = 0.0;
    m[0] = f;
    m[1] = 1.0 - f;
    for (int n = 3; n <= p; ++n) {
        if (n == p)
            for (int j = 0; j < p; ++j) low[j] = m[j];
        for (int j = 0; j < p; ++j) old[j] = m[j];
        for (int j = 0; j < n; ++j) {
            const double y = f + j;
            m[j] = (y * old[j] + (n - y) * (j ? old[j - 1] : 0.0)) / (n - 1);
        }
    }
    const int base = static_cast<int>(((static_cast<long long>(fl) % Ka) + Ka) % Ka);
    const size_t o = static_cast<size_t>(t) * p;
    for (int j = 0; j < p; ++j) {
        w[o + j] = m[j];
        dw[o + j] = low[j] - (j ? low[j - 1] : 0.0);
        idx[o + j] = (base - j + Ka) % Ka;
    }
}

/// Charges onto the mesh in fixed point (integer atomics commute, so the mesh is bitwise reproducible). 32 lanes per atom.
__global__ void k_pme_spread(int N, int p, int3 K, const double* __restrict__ q, double scale, const double* __restrict__ w,
    const int* __restrict__ idx, unsigned long long* __restrict__ mesh)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const size_t o = static_cast<size_t>(i) * 3 * p;
    const double qs = q[i] * scale;
    for (int e = lane; e < p * p * p; e += 32) {
        const int a = e / (p * p), b = (e / p) % p, d = e % p;
        const double v = qs * w[o + a] * w[o + p + b] * w[o + 2 * p + d];
        const size_t g = (static_cast<size_t>(idx[o + a]) * K.y + idx[o + p + b]) * K.z + idx[o + 2 * p + d];
        atomicAdd(mesh + g, static_cast<unsigned long long>(__double2ll_rn(v)));
    }
}

/// Fixed-point mesh -> complex mesh (imaginary part 0)
__global__ void k_pme_to_complex(size_t n, const unsigned long long* __restrict__ in, double inv_scale, double2* __restrict__ out)
{
    const size_t g = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (g < n) out[g] = make_double2(static_cast<double>(static_cast<long long>(in[g])) * inv_scale, 0.0);
}

/// Influence function on the full mesh: G(x, y, z) = G_half(x, y, K_z - z) for z > K_z/2 (b^2 and k^2 are even in m)
__global__ void k_pme_mul(int3 K, const double* __restrict__ G, double2* __restrict__ a)
{
    const size_t g = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const size_t n = static_cast<size_t>(K.x) * K.y * K.z;
    if (g >= n) return;
    const int nzh = K.z / 2 + 1;
    const int z = static_cast<int>(g % K.z);
    const size_t xy = g / K.z;
    const double f = G[xy * nzh + (z < nzh ? z : K.z - z)];
    a[g].x *= f;
    a[g].y *= f;
}

/// Claude Generated (Dec 2026, triclinic stage 4c). k_pme_mul for a skewed cell. The influence function G(m) of a skewed cell is even
/// only under the joint inversion m -> -m, not per component: the mesh here is the full complex spectrum (CUDA keeps the
/// half spectrum of a real transform), so the entry of a plane z >= K_z/2 + 1 is read from the mirrored point
/// (-x mod K_x, -y mod K_y, K_z - z). Found by the skew PME run on the RX 9060 XT: mirroring z only (k_pme_mul) gave charges 1.5e-2 e off.
__global__ void k_pme_mul_skew(int3 K, const double* __restrict__ G, double2* __restrict__ a)
{
    const size_t g = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const size_t n = static_cast<size_t>(K.x) * K.y * K.z;
    if (g >= n) return;
    const int nzh = K.z / 2 + 1;
    const int z = static_cast<int>(g % K.z);
    const size_t xy = g / K.z;
    int x = static_cast<int>(xy / K.y), y = static_cast<int>(xy % K.y), zz = z;
    if (z >= nzh) {
        x = (K.x - x) % K.x;
        y = (K.y - y) % K.y;
        zz = K.z - z;
    }
    const double f = G[(static_cast<size_t>(x) * K.y + y) * nzh + zz];
    a[g].x *= f;
    a[g].y *= f;
}

/// Energy and virial of the half spectrum (z = 0 .. K_z/2; interior z planes count twice), the items of k_ew_kitems, summed
/// per block in a fixed order (strided per thread, then the 32-lane and block trees). out: 7 values per block.
__global__ void k_pme_energy_blocks(int3 K, CellArgs c, double alpha, const double* __restrict__ G, const double2* __restrict__ Q,
    double* __restrict__ out)
{
    const int nzh = K.z / 2 + 1;
    const size_t nh = static_cast<size_t>(K.x) * K.y * nzh;
    double s[7] = { 0, 0, 0, 0, 0, 0, 0 };
    const double TWO_PI = 6.283185307179586;
    for (size_t g = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x; g < nh; g += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const int z = static_cast<int>(g % nzh);
        const int y = static_cast<int>((g / nzh) % K.y);
        const int x = static_cast<int>(g / (static_cast<size_t>(nzh) * K.y));
        if (x == 0 && y == 0 && z == 0) continue;
        const double kx = TWO_PI * c.inv_L[0] * (x <= K.x / 2 ? x : x - K.x);
        const double ky = TWO_PI * c.inv_L[1] * (y <= K.y / 2 ? y : y - K.y);
        const double kz = TWO_PI * c.inv_L[2] * z;
        const double mult = (z == 0 || z == K.z / 2) ? 1.0 : 2.0;
        const double2 q = Q[(static_cast<size_t>(x) * K.y + y) * K.z + z];
        const double ek = 0.5 * mult * G[g] * (q.x * q.x + q.y * q.y);
        const double cc = 2.0 * (1.0 / (kx * kx + ky * ky + kz * kz) + 1.0 / (4.0 * alpha * alpha));
        s[0] += ek;
        s[1] += ek * (1.0 - cc * kx * kx);
        s[2] += ek * (1.0 - cc * ky * ky);
        s[3] += ek * (1.0 - cc * kz * kz);
        s[4] += -ek * cc * kx * ky;
        s[5] += -ek * cc * kx * kz;
        s[6] += -ek * cc * ky * kz;
    }
    __shared__ double sh[32][7];
    const int warp = threadIdx.x / 32, lane = threadIdx.x & 31;
#pragma unroll
    for (int a = 0; a < 7; ++a) {
        double v = s[a];
        for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(FULL_MASK, v, o, GRP);
        if (lane == 0) sh[warp][a] = v;
    }
    __syncthreads();
    if (threadIdx.x < 7) {
        double t = 0.0;
        for (int w = 0; w < static_cast<int>(blockDim.x / 32); ++w) t += sh[w][threadIdx.x];
        out[7 * static_cast<size_t>(blockIdx.x) + threadIdx.x] = t;
    }
}

/// Potential (GRAD = false) or q_i grad phi_i (GRAD = true) at the atoms from the real part of the potential mesh,
/// 32 lanes per atom, into the slot the real-space kernels add
template <bool GRAD>
__global__ void k_pme_gather(int N, int p, int3 K, CellArgs c, const double2* __restrict__ pot, const double* __restrict__ q,
    const double* __restrict__ w, const double* __restrict__ dw, const int* __restrict__ idx, double* __restrict__ part)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const size_t o = static_cast<size_t>(i) * 3 * p;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    for (int e = lane; e < p * p * p; e += 32) {
        const int a = e / (p * p), b = (e / p) % p, d = e % p;
        const double v = pot[(static_cast<size_t>(idx[o + a]) * K.y + idx[o + p + b]) * K.z + idx[o + 2 * p + d]].x;
        const double wx = w[o + a], wy = w[o + p + b], wz = w[o + 2 * p + d];
        if (GRAD) {
            s0 += dw[o + a] * wy * wz * v;
            s1 += wx * dw[o + p + b] * wz * v;
            s2 += wx * wy * dw[o + 2 * p + d] * v;
        } else {
            s0 += wx * wy * wz * v;
        }
    }
    for (int sh = 16; sh > 0; sh >>= 1) {
        s0 += __shfl_down_sync(FULL_MASK, s0, sh, GRP);
        if (GRAD) {
            s1 += __shfl_down_sync(FULL_MASK, s1, sh, GRP);
            s2 += __shfl_down_sync(FULL_MASK, s2, sh, GRP);
        }
    }
    if (lane == 0) {
        if (GRAD) {
            part[3 * i] = q[i] * s0 * K.x * c.inv_L[0];
            part[3 * i + 1] = q[i] * s1 * K.y * c.inv_L[1];
            part[3 * i + 2] = q[i] * s2 * K.z * c.inv_L[2];
        } else {
            part[i] = s0;
        }
    }
}

/// Radix-R butterfly of the Stockham pass: y_k = sum_r v_r W^(r k), W = tw[K/R] (exp(-+2 pi i / R))
template <int R>
__device__ __forceinline__ void pme_fft_butterfly(double2* v, const double2* __restrict__ tw, int K)
{
    if (R == 2) {
        const double2 a = v[0], b = v[1];
        v[0] = make_double2(a.x + b.x, a.y + b.y);
        v[1] = make_double2(a.x - b.x, a.y - b.y);
        return;
    }
    double2 y[R];
    const int step = K / R;
#pragma unroll
    for (int k = 0; k < R; ++k) {
        double sr = v[0].x, si = v[0].y;
#pragma unroll
        for (int r = 1; r < R; ++r) {
            const double2 w = tw[((r * k) % R) * step];
            sr += v[r].x * w.x - v[r].y * w.y;
            si += v[r].x * w.y + v[r].y * w.x;
        }
        y[k] = make_double2(sr, si);
    }
#pragma unroll
    for (int k = 0; k < R; ++k) v[k] = y[k];
}

template <int R>
__device__ __forceinline__ void pme_fft_stage(const double2* __restrict__ src, double2* __restrict__ dst, const double2* __restrict__ tw,
    int K, int Ns, int nb)
{
    const int M = K / R;
    for (int t = threadIdx.x; t < nb * M; t += blockDim.x) {
        const int b = t / M, j = t % M;
        const double2* s = src + static_cast<size_t>(b) * K;
        double2* d = dst + static_cast<size_t>(b) * K;
        const int jm = j % Ns;
        const int twstep = jm * (K / (Ns * R));   // exp(-+2 pi i jm / (Ns R)) = tw[twstep]
        double2 v[R];
#pragma unroll
        for (int r = 0; r < R; ++r) {
            const double2 x = s[j + r * M];
            const double2 w = tw[(r * twstep) % K];
            v[r] = r ? make_double2(x.x * w.x - x.y * w.y, x.x * w.y + x.y * w.x) : x;
        }
        pme_fft_butterfly<R>(v, tw, K);
        const int o = (j / Ns) * Ns * R + jm;
#pragma unroll
        for (int r = 0; r < R; ++r) d[o + r * Ns] = v[r];
    }
}

// ---- Skewed (triclinic) cells (Claude Generated, Dec 2026, triclinic stage 4; docs/GFNFF_TRICLINIC.md). Line-by-line
// copy of the skew kernels of cuda/ewald_gpu.cu with the HIP differences of this file (GRP shuffle width, 32-lane ballot
// of the wavefront, double2 potential mesh). Compiled and run on an RX 9060 XT (gfx1200) against the CPU in Dec 2026 (ctest
// gfnff_rocm_pbc_triclinic[_pme]); one difference from CUDA is not a copy: the PME mesh here is the full complex
// spectrum, so k_pme_mul_skew mirrors a plane through the joint inversion. The kernels above are
// unchanged (gfx1200 ISA of the orthorhombic and cell-less paths, see the ROCm B2/L1 trap in ff_methods/CLAUDE.md).

/// Gradient form of k_ew_kpass for a skewed cell: k = 2 pi Ainv^T n gives each k of a group (same n_x, n_y, consecutive
/// n_z) its own k_x and k_y whenever the third reciprocal vector has x or y components, so all three components are
/// taken per k (k_ew_kpass<true> shares k_x, k_y over the group, exact for boxes only). The potentials need no k.
__global__ void k_ew_kpass_grad_skew(int N, KArgs k, PhaseArgs t, const double* __restrict__ Sw, const double* __restrict__ q,
    int nslice, double* __restrict__ part)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int sl = blockIdx.y;
    if (i >= N) return;
    const int gb = static_cast<int>(static_cast<long long>(k.ngroups) * sl / nslice);
    const int ge = static_cast<int>(static_cast<long long>(k.ngroups) * (sl + 1) / nslice);
    double p0 = 0.0, p1 = 0.0, p2 = 0.0;
    for (int gi = gb; gi < ge; ++gi) {
        const int4 g = k.groups[gi];
        double exr, exi;
        ew_exy(t, N, i, g.z, g.w, exr, exi);
        for (int c = 0; c < g.y; ++c) {
            const int kk = g.x + c;
            const int nz = k.knz[kk];
            const int az = nz >= 0 ? nz : -nz;
            const double zr = t.re[2][static_cast<size_t>(az) * N + i];
            const double zi = (nz >= 0 ? 1.0 : -1.0) * t.im[2][static_cast<size_t>(az) * N + i];
            const double Sr = Sw[2 * kk], Si = Sw[2 * kk + 1];
            const double P = zr * Si - zi * Sr, O = zi * Si + zr * Sr;
            const double tk = exr * P - exi * O;
            p0 += tk * k.kw[4 * kk];
            p1 += tk * k.kw[4 * kk + 1];
            p2 += tk * k.kw[4 * kk + 2];
        }
    }
    const size_t o = static_cast<size_t>(sl) * N + i;
    const double qi = q[i];
    part[3 * o] = qi * p0;
    part[3 * o + 1] = qi * p1;
    part[3 * o + 2] = qi * p2;
}

struct SkewArgs {
    double A[9];      ///< reduced lattice, column-major, columns = lattice vectors (CellGeometry::A)
    double Ainv[9];   ///< its inverse, column-major; row a = reciprocal vector b_a without 2 pi (CellGeometry::Ainv)
    double rc2;       ///< r_cut^2
};

/// FP32 pre-screen of the skewed pair search (Claude Generated, Dec 23, 2026, triclinic stage 6; copy of cuda/ewald_gpu.cu,
/// NOT COMPILED here: no hipcc on the machine where it was written, verify on the AMD machine). Wrapped fractional floats,
/// d = A (ds - rint(ds)) in float, rcf2 = (r_cut + 0.05 + 4 delta)^2 (host bound), keep within 1e-6 of ds = 1/2.
struct SkewF {
    float A[9];
    float rcf2;
};

__device__ __forceinline__ bool ew_candidate_skew(const float* __restrict__ sf, int i, int j, const SkewF& f)
{
    float s0 = sf[3 * j] - sf[3 * i], s1 = sf[3 * j + 1] - sf[3 * i + 1], s2 = sf[3 * j + 2] - sf[3 * i + 2];
    s0 -= rintf(s0); s1 -= rintf(s1); s2 -= rintf(s2);
    if (fabsf(s0) > 0.499999f || fabsf(s1) > 0.499999f || fabsf(s2) > 0.499999f) return true;
    const float dx = f.A[0] * s0 + f.A[3] * s1 + f.A[6] * s2;
    const float dy = f.A[1] * s0 + f.A[4] * s1 + f.A[7] * s2;
    const float dz = f.A[2] * s0 + f.A[5] * s1 + f.A[8] * s2;
    return dx * dx + dy * dy + dz * dz < f.rcf2;
}

__global__ void k_ew_fracf_skew(int N, const double* __restrict__ pos, SkewArgs c, float* __restrict__ sf)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * N) return;
    const int i = t / 3, a = t % 3;
    double s = c.Ainv[a] * pos[3 * i] + c.Ainv[3 + a] * pos[3 * i + 1] + c.Ainv[6 + a] * pos[3 * i + 2];
    s -= floor(s);
    sf[t] = static_cast<float>(s);
}

__device__ __forceinline__ int ew_frac_cell(const SkewArgs& c, int a, double x, double y, double z, int n)
{
    double s = c.Ainv[a] * x + c.Ainv[3 + a] * y + c.Ainv[6 + a] * z;
    s -= floor(s);
    const int b = static_cast<int>(s * n);
    return b < 0 ? 0 : (b >= n ? n - 1 : b);
}

/// Cell ids in wrapped fractional coordinates (n_a = floor(w_a / (r_cut + 0.10)), see cuda/ewald_gpu.cu)
__global__ void k_ew_cell_id_skew(int N, const double* __restrict__ pos, SkewArgs c, int3 nc, int* __restrict__ cid,
    int* __restrict__ atom)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const double x = pos[3 * i], y = pos[3 * i + 1], z = pos[3 * i + 2];
    cid[i] = (ew_frac_cell(c, 0, x, y, z, nc.x) * nc.y + ew_frac_cell(c, 1, x, y, z, nc.y)) * nc.z + ew_frac_cell(c, 2, x, y, z, nc.z);
    atom[i] = i;
}

/// k_ew_cells for a skewed cell: fractional cells, FP32 pre-screen, exact FP64 test (rows sorted afterwards)
template <bool FILL>
__global__ void k_ew_cells_skew(int N, const double* __restrict__ pos, SkewArgs c, const float* __restrict__ sf, SkewF f, int3 nc,
    const int* __restrict__ cell_start, const int* __restrict__ atoms, int* __restrict__ count, const int* __restrict__ start,
    int* __restrict__ nbr, int* __restrict__ owner)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i > N || (FILL && i == N)) return;
    if (i == N) { if (lane == 0) count[N] = 0; return; }
    const double pix = pos[3 * i], piy = pos[3 * i + 1], piz = pos[3 * i + 2];
    const int gx = ew_frac_cell(c, 0, pix, piy, piz, nc.x), gy = ew_frac_cell(c, 1, pix, piy, piz, nc.y);
    const int gz = ew_frac_cell(c, 2, pix, piy, piz, nc.z);
    int n = 0;
    int off = FILL ? start[i] : 0;
    for (int ox = -1; ox <= 1; ++ox)
        for (int oy = -1; oy <= 1; ++oy)
            for (int oz = -1; oz <= 1; ++oz) {
                const int cell = (((gx + ox + nc.x) % nc.x) * nc.y + (gy + oy + nc.y) % nc.y) * nc.z + (gz + oz + nc.z) % nc.z;
                const int b = cell_start[cell], e = cell_start[cell + 1];
                for (int base = b; base < e; base += 32) {
                    int j = -1;
                    bool hit = false;
                    if (base + lane < e) {
                        j = atoms[base + lane];
                        if (j != i && ew_candidate_skew(sf, i, j, f)) {
                            double dx = pos[3 * j] - pix, dy = pos[3 * j + 1] - piy, dz = pos[3 * j + 2] - piz;
                            PBCUtils::minimumImageKernel(c.A, c.Ainv, dx, dy, dz);
                            hit = dx * dx + dy * dy + dz * dz < c.rc2;
                        }
                    }
                    const unsigned long long wb = __ballot(hit ? 1 : 0);
                    const unsigned m = static_cast<unsigned>(warpSize == 64 ? (wb >> (threadIdx.x & 32)) : wb);
                    if (FILL) {
                        if (hit) {
                            const int slot = off + __popc(m & ((1u << lane) - 1u));
                            nbr[slot] = j;
                            owner[slot] = i;
                        }
                        off += __popc(m);
                    } else
                        n += __popc(m);
                }
            }
    if (!FILL && lane == 0) count[i] = n;
}

__global__ void k_ew_count_skew(int N, const double* __restrict__ pos, SkewArgs c, const float* __restrict__ sf, SkewF f,
    int* __restrict__ count)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i > N) return;
    if (i == N) { if (lane == 0) count[N] = 0; return; }
    const double pix = pos[3 * i], piy = pos[3 * i + 1], piz = pos[3 * i + 2];
    int n = 0;
    for (int j = lane; j < N; j += 32) {
        if (j == i || !ew_candidate_skew(sf, i, j, f)) continue;
        double dx = pos[3 * j] - pix, dy = pos[3 * j + 1] - piy, dz = pos[3 * j + 2] - piz;
        PBCUtils::minimumImageKernel(c.A, c.Ainv, dx, dy, dz);
        if (dx * dx + dy * dy + dz * dz < c.rc2) ++n;
    }
    for (int o = 16; o > 0; o >>= 1) n += __shfl_down_sync(FULL_MASK, n, o, GRP);
    if (lane == 0) count[i] = n;
}

__global__ void k_ew_fill_skew(int N, const double* __restrict__ pos, SkewArgs c, const float* __restrict__ sf, SkewF f,
    const int* __restrict__ start, int* __restrict__ nbr, int* __restrict__ owner)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const double pix = pos[3 * i], piy = pos[3 * i + 1], piz = pos[3 * i + 2];
    int off = start[i];
    for (int base = 0; base < N; base += 32) {
        const int j = base + lane;
        bool hit = false;
        if (j < N && j != i && ew_candidate_skew(sf, i, j, f)) {
            double dx = pos[3 * j] - pix, dy = pos[3 * j + 1] - piy, dz = pos[3 * j + 2] - piz;
            PBCUtils::minimumImageKernel(c.A, c.Ainv, dx, dy, dz);
            hit = dx * dx + dy * dy + dz * dz < c.rc2;
        }
        const unsigned long long wb = __ballot(hit ? 1 : 0);
        const unsigned m = static_cast<unsigned>(warpSize == 64 ? (wb >> (threadIdx.x & 32)) : wb);
        if (hit) {
            const int e = off + __popc(m & ((1u << lane) - 1u));
            nbr[e] = j;
            owner[e] = i;
        }
        off += __popc(m);
    }
}

__global__ void k_ew_kernel_skew(long long M, const double* __restrict__ pos, const double* __restrict__ alp, SkewArgs c,
    double alpha, const int* __restrict__ owner, const int* __restrict__ nbr, double* __restrict__ K, double* __restrict__ dK)
{
    const long long e = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= M) return;
    const int i = owner[e], j = nbr[e];
    double dx = pos[3 * j] - pos[3 * i], dy = pos[3 * j + 1] - pos[3 * i + 1], dz = pos[3 * j + 2] - pos[3 * i + 2];
    PBCUtils::minimumImageKernel(c.A, c.Ainv, dx, dy, dz);
    const double r2 = dx * dx + dy * dy + dz * dz;
    if (!(r2 < c.rc2)) {
        K[e] = 0.0;
        dK[e] = 0.0;
        return;
    }
    double d;
    K[e] = ew_pair_kernel(sqrt(r2), alpha, alp[i] + alp[j], d);
    dK[e] = d;
}

__global__ void k_ew_phase_skew(int N, const double* __restrict__ pos, SkewArgs c, PhaseArgs t)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= 3 * N) return;
    const int a = idx / N, i = idx % N;
    double s = c.Ainv[a] * pos[3 * i] + c.Ainv[3 + a] * pos[3 * i + 1] + c.Ainv[6 + a] * pos[3 * i + 2];
    s -= floor(s);
    for (int n = 0; n <= t.nmax[a]; ++n) {
        double sn, cs;
        sincospi(2.0 * n * s, &sn, &cs);
        t.re[a][static_cast<size_t>(n) * N + i] = cs;
        t.im[a][static_cast<size_t>(n) * N + i] = sn;
    }
}

template <bool GRAD, bool VIR>
__global__ void k_ew_real_eg_skew(int N, const double* __restrict__ pos, SkewArgs c, const int* __restrict__ start,
    const int* __restrict__ nbr, const double* __restrict__ K, const double* __restrict__ dK, const double* __restrict__ q,
    int nslice, const double* __restrict__ part, double* __restrict__ e_atom, double* __restrict__ gx,
    double* __restrict__ gy, double* __restrict__ gz, double* __restrict__ v_atom)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const double qi = q[i];
    const double pix = pos[3 * i], piy = pos[3 * i + 1], piz = pos[3 * i + 2];
    double e = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0;
    double v[6] = { 0, 0, 0, 0, 0, 0 };  // xx yy zz xy xz yz
    for (int ee = start[i] + lane; ee < start[i + 1]; ee += 32) {
        const int j = nbr[ee];
        const double qj = q[j];
        e += K[ee] * qj;
        if (GRAD) {
            double dx = pos[3 * j] - pix, dy = pos[3 * j + 1] - piy, dz = pos[3 * j + 2] - piz;
            PBCUtils::minimumImageKernel(c.A, c.Ainv, dx, dy, dz);
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            const double f = qi * qj * dK[ee] / r;
            g0 -= f * dx;
            g1 -= f * dy;
            g2 -= f * dz;
            if (VIR) {
                const double h = -0.5 * f;
                v[0] += h * dx * dx; v[1] += h * dy * dy; v[2] += h * dz * dz;
                v[3] += h * dx * dy; v[4] += h * dx * dz; v[5] += h * dy * dz;
            }
        }
    }
    for (int o = 16; o > 0; o >>= 1) {
        e += __shfl_down_sync(FULL_MASK, e, o, GRP);
        if (GRAD) {
            g0 += __shfl_down_sync(FULL_MASK, g0, o, GRP);
            g1 += __shfl_down_sync(FULL_MASK, g1, o, GRP);
            g2 += __shfl_down_sync(FULL_MASK, g2, o, GRP);
        }
        if (VIR)
            for (int a = 0; a < 6; ++a) v[a] += __shfl_down_sync(FULL_MASK, v[a], o, GRP);
    }
    if (lane == 0) {
        e_atom[i] = 0.5 * qi * e;
        if (GRAD) {
            double r0 = 0.0, r1 = 0.0, r2 = 0.0;
            for (int sl = 0; sl < nslice; ++sl) {
                const size_t o = 3 * (static_cast<size_t>(sl) * N + i);
                r0 += part[o];
                r1 += part[o + 1];
                r2 += part[o + 2];
            }
            gx[i] = g0 + r0;
            gy[i] = g1 + r1;
            gz[i] = g2 + r2;
        }
        if (VIR)
            for (int a = 0; a < 6; ++a) v_atom[6 * static_cast<size_t>(i) + a] = v[a];
    }
}

__global__ void k_pme_weights_skew(int N, int p, int3 K, const double* __restrict__ pos, SkewArgs c, double* __restrict__ w,
    double* __restrict__ dw, int* __restrict__ idx)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= 3 * N) return;
    const int a = t % 3, i = t / 3;
    const int Ka = a == 0 ? K.x : (a == 1 ? K.y : K.z);
    const double s = c.Ainv[a] * pos[3 * i] + c.Ainv[3 + a] * pos[3 * i + 1] + c.Ainv[6 + a] * pos[3 * i + 2];
    const double u = s * Ka;
    const double fl = floor(u), f = u - fl;
    double m[12], low[12], old[12];
    for (int j = 0; j < p; ++j) m[j] = low[j] = 0.0;
    m[0] = f;
    m[1] = 1.0 - f;
    for (int n = 3; n <= p; ++n) {
        if (n == p)
            for (int j = 0; j < p; ++j) low[j] = m[j];
        for (int j = 0; j < p; ++j) old[j] = m[j];
        for (int j = 0; j < n; ++j) {
            const double y = f + j;
            m[j] = (y * old[j] + (n - y) * (j ? old[j - 1] : 0.0)) / (n - 1);
        }
    }
    const int base = static_cast<int>(((static_cast<long long>(fl) % Ka) + Ka) % Ka);
    const size_t o = static_cast<size_t>(t) * p;
    for (int j = 0; j < p; ++j) {
        w[o + j] = m[j];
        dw[o + j] = low[j] - (j ? low[j - 1] : 0.0);
        idx[o + j] = (base - j + Ka) % Ka;
    }
}

__device__ __forceinline__ void pme_k_skew(int3 K, const SkewArgs& c, int x, int y, int z, double* k)
{
    const double TWO_PI = 6.283185307179586;
    const double m0 = x <= K.x / 2 ? x : x - K.x;
    const double m1 = y <= K.y / 2 ? y : y - K.y;
    const double m2 = z <= K.z / 2 ? z : z - K.z;
    for (int d = 0; d < 3; ++d)
        k[d] = TWO_PI * (m0 * c.Ainv[3 * d] + m1 * c.Ainv[3 * d + 1] + m2 * c.Ainv[3 * d + 2]);
}

/// k_pme_energy_blocks with the skewed k (half spectrum z = 0 .. K_z/2 of the full complex mesh)
__global__ void k_pme_energy_blocks_skew(int3 K, SkewArgs c, double alpha, const double* __restrict__ G, const double2* __restrict__ Q,
    double* __restrict__ out)
{
    const int nzh = K.z / 2 + 1;
    const size_t nh = static_cast<size_t>(K.x) * K.y * nzh;
    double s[7] = { 0, 0, 0, 0, 0, 0, 0 };
    for (size_t g = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x; g < nh; g += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const int z = static_cast<int>(g % nzh);
        const int y = static_cast<int>((g / nzh) % K.y);
        const int x = static_cast<int>(g / (static_cast<size_t>(nzh) * K.y));
        if (x == 0 && y == 0 && z == 0) continue;
        double k[3];
        pme_k_skew(K, c, x, y, z, k);
        const double kx = k[0], ky = k[1], kz = k[2];
        const double mult = (z == 0 || z == K.z / 2) ? 1.0 : 2.0;
        const double2 q = Q[(static_cast<size_t>(x) * K.y + y) * K.z + z];
        const double ek = 0.5 * mult * G[g] * (q.x * q.x + q.y * q.y);
        const double cc = 2.0 * (1.0 / (kx * kx + ky * ky + kz * kz) + 1.0 / (4.0 * alpha * alpha));
        s[0] += ek;
        s[1] += ek * (1.0 - cc * kx * kx);
        s[2] += ek * (1.0 - cc * ky * ky);
        s[3] += ek * (1.0 - cc * kz * kz);
        s[4] += -ek * cc * kx * ky;
        s[5] += -ek * cc * kx * kz;
        s[6] += -ek * cc * ky * kz;
    }
    __shared__ double sh[32][7];
    const int warp = threadIdx.x / 32, lane = threadIdx.x & 31;
#pragma unroll
    for (int a = 0; a < 7; ++a) {
        double v = s[a];
        for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(FULL_MASK, v, o, GRP);
        if (lane == 0) sh[warp][a] = v;
    }
    __syncthreads();
    if (threadIdx.x < 7) {
        double t = 0.0;
        for (int w = 0; w < static_cast<int>(blockDim.x / 32); ++w) t += sh[w][threadIdx.x];
        out[7 * static_cast<size_t>(blockIdx.x) + threadIdx.x] = t;
    }
}

template <bool GRAD>
__global__ void k_pme_gather_skew(int N, int p, int3 K, SkewArgs c, const double2* __restrict__ pot, const double* __restrict__ q,
    const double* __restrict__ w, const double* __restrict__ dw, const int* __restrict__ idx, double* __restrict__ part)
{
    const int i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    const int lane = threadIdx.x & 31;
    if (i >= N) return;
    const size_t o = static_cast<size_t>(i) * 3 * p;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    for (int e = lane; e < p * p * p; e += 32) {
        const int a = e / (p * p), b = (e / p) % p, d = e % p;
        const double v = pot[(static_cast<size_t>(idx[o + a]) * K.y + idx[o + p + b]) * K.z + idx[o + 2 * p + d]].x;
        const double wx = w[o + a], wy = w[o + p + b], wz = w[o + 2 * p + d];
        if (GRAD) {
            s0 += dw[o + a] * wy * wz * v;
            s1 += wx * dw[o + p + b] * wz * v;
            s2 += wx * wy * dw[o + 2 * p + d] * v;
        } else {
            s0 += wx * wy * wz * v;
        }
    }
    for (int sh = 16; sh > 0; sh >>= 1) {
        s0 += __shfl_down_sync(FULL_MASK, s0, sh, GRP);
        if (GRAD) {
            s1 += __shfl_down_sync(FULL_MASK, s1, sh, GRP);
            s2 += __shfl_down_sync(FULL_MASK, s2, sh, GRP);
        }
    }
    if (lane == 0) {
        if (GRAD) {
            for (int d = 0; d < 3; ++d)
                part[3 * i + d] = q[i] * (s0 * K.x * c.Ainv[3 * d] + s1 * K.y * c.Ainv[3 * d + 1] + s2 * K.z * c.Ainv[3 * d + 2]);
        } else {
            part[i] = s0;
        }
    }
}

struct PmeFftAxis {
    int K;          ///< transform length
    int B;          ///< lines per workgroup
    long long nlines;
    long long inner;   ///< line l starts at (l / inner) * outer + l % inner
    long long outer;
    long long stride;  ///< element stride inside a line
    int contiguous;    ///< 1: stride 1 (load line by line)
    int nst;
    int radix[16];
    const double2* tw;  ///< exp(-2 pi i m / K), m = 0..K-1
};

/// Claude Generated (Dec 17, 2026). Unscaled 1-D DFTs of all lines of one axis, B lines per workgroup, Stockham autosort passes in LDS (radices 2, 3, 4, 5).
/// INV: exp(+2 pi i ...) (conjugated table). Each output value is a fixed sequence of operations: bitwise reproducible.
template <bool INV>
__global__ void k_pme_fft_lines(double2* __restrict__ data, PmeFftAxis ax)
{
    extern __shared__ double2 pme_lds[];
    const int K = ax.K;
    double2* bufA = pme_lds;
    double2* bufB = pme_lds + static_cast<size_t>(ax.B) * K;
    double2* tw = pme_lds + 2 * static_cast<size_t>(ax.B) * K;
    const long long l0 = static_cast<long long>(blockIdx.x) * ax.B;
    const int nb = static_cast<int>(min(static_cast<long long>(ax.B), ax.nlines - l0));
    for (int e = threadIdx.x; e < K; e += blockDim.x) {
        double2 t = ax.tw[e];
        if (INV) t.y = -t.y;
        tw[e] = t;
    }
    for (int e = threadIdx.x; e < nb * K; e += blockDim.x) {
        const int b = ax.contiguous ? e / K : e % nb;
        const int n = ax.contiguous ? e % K : e / nb;
        const long long l = l0 + b;
        bufA[static_cast<size_t>(b) * K + n] = data[(l / ax.inner) * ax.outer + l % ax.inner + n * ax.stride];
    }
    __syncthreads();
    int Ns = 1;
    for (int s = 0; s < ax.nst; ++s) {
        const int R = ax.radix[s];
        if (R == 4) pme_fft_stage<4>(bufA, bufB, tw, K, Ns, nb);
        else if (R == 2) pme_fft_stage<2>(bufA, bufB, tw, K, Ns, nb);
        else if (R == 3) pme_fft_stage<3>(bufA, bufB, tw, K, Ns, nb);
        else pme_fft_stage<5>(bufA, bufB, tw, K, Ns, nb);
        __syncthreads();
        double2* t = bufA;
        bufA = bufB;
        bufB = t;
        Ns *= R;
    }
    for (int e = threadIdx.x; e < nb * K; e += blockDim.x) {
        const int b = ax.contiguous ? e / K : e % nb;
        const int n = ax.contiguous ? e % K : e / nb;
        const long long l = l0 + b;
        data[(l / ax.inner) * ax.outer + l % ax.inner + n * ax.stride] = bufA[static_cast<size_t>(b) * K + n];
    }
}

/// In-place unscaled 3-D complex FFT of a K0 x K1 x K2 mesh (last axis contiguous), FP64, sizes with factors 2, 3, 5 only,
/// each length <= 1024. No FFT library: hipFFT/rocFFT are not part of the ROCm installation this plugin is built against.
struct PmeFft3 {
    PmeFftAxis ax[3] {};
    double2* d_tw[3] = { nullptr, nullptr, nullptr };
    size_t lds[3] = { 0, 0, 0 };
    std::string err;
    ~PmeFft3() { release(); }
    void release()
    {
        for (auto& p : d_tw) {
            if (p) (void)hipFree(p);
            p = nullptr;
        }
    }
    bool setup(const int K[3])
    {
        release();
        constexpr int LDS_ELEMS = 2048;     // 32 KB budget per workgroup for B lines (two buffers) and the table
        for (int a = 0; a < 3; ++a) {
            PmeFftAxis& x = ax[a];
            x.K = K[a];
            if (K[a] < 2 || K[a] > 1024) {
                err = "PME mesh edge " + std::to_string(K[a]) + " outside 2..1024 (pme_spacing too small for this cell)";
                return false;
            }
            int r = K[a];
            x.nst = 0;
            while (r % 4 == 0) { x.radix[x.nst++] = 4; r /= 4; }
            for (int f : { 2, 3, 5 })
                while (r % f == 0) { x.radix[x.nst++] = f; r /= f; }
            if (r != 1) {
                err = "PME mesh edge " + std::to_string(K[a]) + " has a prime factor other than 2, 3, 5";
                return false;
            }
            x.B = std::max(1, std::min(16, (LDS_ELEMS - K[a]) / (2 * K[a])));
            lds[a] = (2 * static_cast<size_t>(x.B) + 1) * K[a] * sizeof(double2);
            std::vector<double2> t(K[a]);
            for (int m = 0; m < K[a]; ++m) {
                const std::complex<double> w = std::polar(1.0, -2.0 * 3.14159265358979323846 * m / K[a]);
                t[m] = make_double2(w.real(), w.imag());
            }
            if (hipMalloc(&d_tw[a], K[a] * sizeof(double2)) != hipSuccess
                || hipMemcpy(d_tw[a], t.data(), K[a] * sizeof(double2), hipMemcpyHostToDevice) != hipSuccess) {
                err = "PME FFT table upload failed";
                return false;
            }
            x.tw = d_tw[a];
        }
        const long long K0 = K[0], K1 = K[1], K2 = K[2];
        ax[2].nlines = K0 * K1; ax[2].inner = 1;       ax[2].outer = K2;      ax[2].stride = 1;       ax[2].contiguous = 1;
        ax[1].nlines = K0 * K2; ax[1].inner = K2;      ax[1].outer = K1 * K2; ax[1].stride = K2;      ax[1].contiguous = 0;
        ax[0].nlines = K1 * K2; ax[0].inner = K1 * K2; ax[0].outer = 0;       ax[0].stride = K1 * K2; ax[0].contiguous = 0;
        return true;
    }
    bool exec(double2* data, bool inverse, hipStream_t st)
    {
        for (int a = 2; a >= 0; --a) {
            const unsigned grid = static_cast<unsigned>((ax[a].nlines + ax[a].B - 1) / ax[a].B);
            if (inverse)
                k_pme_fft_lines<true><<<grid, 256, lds[a], st>>>(data, ax[a]);
            else
                k_pme_fft_lines<false><<<grid, 256, lds[a], st>>>(data, ax[a]);
        }
        if (hipGetLastError() != hipSuccess) {
            err = "PME FFT launch failed";
            return false;
        }
        return true;
    }
};

template <class T>
struct DevBuf {
    T* p = nullptr;
    size_t n = 0;
    hipError_t ensure(size_t cnt)
    {
        if (cnt <= n && p) return hipSuccess;
        if (p) (void)hipFree(p);
        p = nullptr;
        n = 0;
        const hipError_t e = hipMalloc(&p, std::max<size_t>(cnt, 1) * sizeof(T));
        if (e == hipSuccess) n = cnt;
        return e;
    }
    ~DevBuf()
    {
        if (p) (void)hipFree(p);
    }
};

template <class T>
struct HostPinned {
    T* p = nullptr;
    size_t n = 0;
    hipError_t ensure(size_t cnt)
    {
        if (cnt <= n && p) return hipSuccess;
        if (p) (void)hipHostFree(p);
        p = nullptr;
        n = 0;
        const hipError_t e = hipHostMalloc(reinterpret_cast<void**>(&p), std::max<size_t>(cnt, 1) * sizeof(T), hipHostMallocDefault);
        if (e == hipSuccess) n = cnt;
        return e;
    }
    ~HostPinned()
    {
        if (p) (void)hipHostFree(p);
    }
};

} // namespace

struct GfnffEwaldHip::Impl {
    hipStream_t stream = nullptr;
    std::string err;
    std::string fail_inject;   ///< -gfnff.dev_ewald_device_fail
    bool profile = false;      ///< -gfnff.dev_ewald_profile=1: synchronise after each phase and print EWALDPROF lines (stderr)
    std::chrono::steady_clock::time_point tp;
    std::string prof;
    void mark(const char* what)
    {
        if (!profile) return;
        (void)hipStreamSynchronize(stream);
        const auto now = std::chrono::steady_clock::now();
        char buf[64];
        std::snprintf(buf, sizeof(buf), " %s=%.3f", what, std::chrono::duration<double, std::milli>(now - tp).count());
        prof += buf;
        tp = now;
    }
    void begin()
    {
        if (!profile) return;
        prof.clear();
        tp = std::chrono::steady_clock::now();
    }
    void flush(const char* tag)
    {
        if (profile) std::fprintf(stderr, "EWALDPROF %s%s\n", tag, prof.c_str());
    }
    double last_prepare_ms = 0.0;

    // key of the prepared data
    bool valid = false;
    int N = 0;
    double L[3] = { 0, 0, 0 };
    double alpha = 0.0, r_cut = 0.0, k_max = 0.0;
    int nk = 0, ngroups = 0, nslice = 1;
    int nmax[3] = { 0, 0, 0 };
    Eigen::MatrixXd pos_key;
    Eigen::VectorXd alp_key;
    CellArgs cell {};
    // skewed cell (Dec 2026, triclinic stage 4c): reduced lattice of the EwaldSum's CellGeometry; key A_key
    bool skew = false;
    SkewArgs sk {};
    double sk_width[3] = { 0, 0, 0 };   ///< Dec 23, 2026: perpendicular widths of the reduced cell (skewed cell list)
    SkewF skf {};                       ///< Dec 23, 2026: FP32 pre-screen of the skewed search
    double A_key[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };

    DevBuf<double> pos, alp, K, dK, re[3], im[3], kw, S, Sw, x, y, part, e_atom, v_atom, g, kitems, sums;
    DevBuf<float> pf;
    DevBuf<int> count, start, nbr, owner, knz;
    DevBuf<int4> groups;
    DevBuf<unsigned char> scan_tmp;
    // cell list of the candidate search (Dec 17 2026, port of the CUDA one)
    bool use_cells = true;
    int3 ncells { 0, 0, 0 };   ///< 0: all-pairs search
    DevBuf<int> cid, cid_sorted, atom_id, atom_sorted, cell_start, nbr_raw;
    DevBuf<unsigned char> sort_tmp;
    HostPinned<double> h_vec, h_out;
    long long npairs_full = 0;

    bool ck(hipError_t e, const char* what)
    {
        if (e == hipSuccess) return true;
        err = std::string("GfnffEwaldHip: ") + what + ": " + hipGetErrorString(e);
        valid = false;
        return false;
    }

    // PME (Claude Generated, Dec 17, 2026; same set-up as GfnffEwaldGPU::Impl::setupMesh)
    bool pme = false;
    int order = 6;
    double spacing = 1.0;
    int3 mesh { 0, 0, 0 };
    size_t mesh_n = 0, mesh_half = 0;
    static constexpr int PME_EBLOCKS = 512;   ///< blocks of k_pme_energy_blocks (fixed: deterministic sum)
    PmeFft3 fft;
    DevBuf<double> G, w, dw;
    DevBuf<double2> mesh_c;
    DevBuf<unsigned long long> mesh_i;
    DevBuf<int> midx;
    static int fftSize(int n)
    {
        for (int k = std::max(n, 16);; ++k) {
            int r = k;
            for (int f : { 2, 3, 5 })
                while (r % f == 0) r /= f;
            if (r == 1 && k % 2 == 0) return k;
        }
    }
    bool setupMesh(const PBCUtils::OrthoCell& oc, double a, double volume)
    {
        int Kd[3];
        for (int d = 0; d < 3; ++d) Kd[d] = fftSize(static_cast<int>(std::ceil(oc.L[d] / spacing)));
        mesh = make_int3(Kd[0], Kd[1], Kd[2]);
        const int nzh = Kd[2] / 2 + 1;
        mesh_n = static_cast<size_t>(Kd[0]) * Kd[1] * Kd[2];
        mesh_half = static_cast<size_t>(Kd[0]) * Kd[1] * nzh;
        const double PI_ = 3.14159265358979323846;
        std::vector<double> mp(order, 0.0);  // M_p(j), j = 0..p-1
        mp[0] = 0.0;
        mp[1] = 1.0;
        for (int n = 3; n <= order; ++n) {
            std::vector<double> old = mp;
            for (int j = 0; j < n; ++j) mp[j] = (j * old[j] + (n - j) * (j ? old[j - 1] : 0.0)) / (n - 1);
        }
        std::vector<double> b2[3], kv[3];
        for (int d = 0; d < 3; ++d) {
            b2[d].resize(Kd[d]);
            kv[d].resize(Kd[d]);
            for (int m_ = 0; m_ < Kd[d]; ++m_) {
                std::complex<double> s(0.0, 0.0);
                for (int j = 0; j + 1 < order; ++j) s += mp[j + 1] * std::polar(1.0, 2.0 * PI_ * m_ * j / Kd[d]);
                b2[d][m_] = std::norm(s);
                kv[d][m_] = 2.0 * PI_ / oc.L[d] * (m_ <= Kd[d] / 2 ? m_ : m_ - Kd[d]);
            }
        }
        std::vector<double> gh(mesh_half, 0.0);
        for (int x_ = 0; x_ < Kd[0]; ++x_)
            for (int y_ = 0; y_ < Kd[1]; ++y_)
                for (int z_ = 0; z_ < nzh; ++z_) {
                    if (!x_ && !y_ && !z_) continue;
                    const double k2 = kv[0][x_] * kv[0][x_] + kv[1][y_] * kv[1][y_] + kv[2][z_] * kv[2][z_];
                    gh[(static_cast<size_t>(x_) * Kd[1] + y_) * nzh + z_] = 4.0 * PI_ / volume * std::exp(-k2 / (4.0 * a * a)) / k2
                        / (b2[0][x_] * b2[1][y_] * b2[2][z_]);
                }
        if (!fft.setup(Kd)) {
            err = "GfnffEwaldHip: " + fft.err;
            valid = false;
            return false;
        }
        if (!ck(G.ensure(mesh_half), "alloc PME influence") || !ck(mesh_c.ensure(mesh_n), "alloc PME mesh")
            || !ck(mesh_i.ensure(mesh_n), "alloc PME mesh")
            || !ck(hipMemcpyAsync(G.p, gh.data(), mesh_half * sizeof(double), hipMemcpyHostToDevice, stream), "upload PME influence")
            || !ck(hipStreamSynchronize(stream), "PME influence sync"))
            return false;
        return true;
    }
    /// Mesh of a skewed cell (Dec 2026, triclinic stage 4c): K_a from |a_a|, k = 2 pi Ainv^T m
    /// (PmeHostOps::prepareSkewed); the statements of setupMesh() otherwise.
    bool setupMeshSkew(const PBCUtils::CellGeometry& cg, double a, double volume)
    {
        int Kd[3];
        for (int d = 0; d < 3; ++d) Kd[d] = fftSize(static_cast<int>(std::ceil(cg.len[d] / spacing)));
        mesh = make_int3(Kd[0], Kd[1], Kd[2]);
        const int nzh = Kd[2] / 2 + 1;
        mesh_n = static_cast<size_t>(Kd[0]) * Kd[1] * Kd[2];
        mesh_half = static_cast<size_t>(Kd[0]) * Kd[1] * nzh;
        const double PI_ = 3.14159265358979323846;
        std::vector<double> mp(order, 0.0);  // M_p(j), j = 0..p-1
        mp[0] = 0.0;
        mp[1] = 1.0;
        for (int n = 3; n <= order; ++n) {
            std::vector<double> old = mp;
            for (int j = 0; j < n; ++j) mp[j] = (j * old[j] + (n - j) * (j ? old[j - 1] : 0.0)) / (n - 1);
        }
        std::vector<double> b2[3];
        for (int d = 0; d < 3; ++d) {
            b2[d].resize(Kd[d]);
            for (int m_ = 0; m_ < Kd[d]; ++m_) {
                std::complex<double> s(0.0, 0.0);
                for (int j = 0; j + 1 < order; ++j) s += mp[j + 1] * std::polar(1.0, 2.0 * PI_ * m_ * j / Kd[d]);
                b2[d][m_] = std::norm(s);
            }
        }
        std::vector<double> gh(mesh_half, 0.0);
        for (int x_ = 0; x_ < Kd[0]; ++x_)
            for (int y_ = 0; y_ < Kd[1]; ++y_)
                for (int z_ = 0; z_ < nzh; ++z_) {
                    if (!x_ && !y_ && !z_) continue;
                    const double m0 = x_ <= Kd[0] / 2 ? x_ : x_ - Kd[0];
                    const double m1 = y_ <= Kd[1] / 2 ? y_ : y_ - Kd[1];
                    const double m2 = z_ <= Kd[2] / 2 ? z_ : z_ - Kd[2];
                    double k[3];
                    for (int c = 0; c < 3; ++c)
                        k[c] = 2.0 * PI_ * (m0 * cg.Ainv[3 * c] + m1 * cg.Ainv[3 * c + 1] + m2 * cg.Ainv[3 * c + 2]);
                    const double k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
                    gh[(static_cast<size_t>(x_) * Kd[1] + y_) * nzh + z_] = 4.0 * PI_ / volume * std::exp(-k2 / (4.0 * a * a)) / k2
                        / (b2[0][x_] * b2[1][y_] * b2[2][z_]);
                }
        if (!fft.setup(Kd)) {
            err = "GfnffEwaldHip: " + fft.err;
            valid = false;
            return false;
        }
        if (!ck(G.ensure(mesh_half), "alloc PME influence") || !ck(mesh_c.ensure(mesh_n), "alloc PME mesh")
            || !ck(mesh_i.ensure(mesh_n), "alloc PME mesh")
            || !ck(hipMemcpyAsync(G.p, gh.data(), mesh_half * sizeof(double), hipMemcpyHostToDevice, stream), "upload PME influence")
            || !ck(hipStreamSynchronize(stream), "PME influence sync"))
            return false;
        return true;
    }
    /// mesh_c (real part) <- potential mesh of the device vector x; qmax = max |x_i| (sets the fixed-point scale);
    /// items: energy and virial sums of the half spectrum into kitems (7 per block)
    bool reciprocal(double qmax, bool items)
    {
        const double scale = 1099511627776.0 / (qmax > 0.0 ? qmax : 1.0);  // 2^40 / qmax
        if (!ck(hipMemsetAsync(mesh_i.p, 0, mesh_n * sizeof(unsigned long long), stream), "PME clear"))
            return false;
        k_pme_spread<<<(N + 7) / 8, 256, 0, stream>>>(N, order, mesh, x.p, scale, w.p, midx.p, mesh_i.p);
        const unsigned mg = static_cast<unsigned>((mesh_n + 255) / 256);
        k_pme_to_complex<<<mg, 256, 0, stream>>>(mesh_n, mesh_i.p, 1.0 / scale, mesh_c.p);
        if (!fft.exec(mesh_c.p, false, stream)) {
            err = "GfnffEwaldHip: forward " + fft.err;
            valid = false;
            return false;
        }
        if (items && skew)
            k_pme_energy_blocks_skew<<<PME_EBLOCKS, 256, 0, stream>>>(mesh, sk, alpha, G.p, mesh_c.p, kitems.p);
        else if (items)
            k_pme_energy_blocks<<<PME_EBLOCKS, 256, 0, stream>>>(mesh, cell, alpha, G.p, mesh_c.p, kitems.p);
        if (skew)
            k_pme_mul_skew<<<mg, 256, 0, stream>>>(mesh, G.p, mesh_c.p);
        else
            k_pme_mul<<<mg, 256, 0, stream>>>(mesh, G.p, mesh_c.p);
        if (!fft.exec(mesh_c.p, true, stream)) {
            err = "GfnffEwaldHip: inverse " + fft.err;
            valid = false;
            return false;
        }
        return true;
    }
    PhaseArgs phases()
    {
        PhaseArgs t;
        for (int a = 0; a < 3; ++a) {
            t.re[a] = re[a].p;
            t.im[a] = im[a].p;
            t.nmax[a] = nmax[a];
        }
        return t;
    }
    KArgs kargs() const
    {
        KArgs k;
        k.groups = groups.p;
        k.knz = knz.p;
        k.kw = kw.p;
        k.ngroups = ngroups;
        k.nk = nk;
        return k;
    }
    /// structure factors of the device vector v (N)
    void structureFactors(const double* v)
    {
        k_ew_sf<<<ngroups, 256, 0, stream>>>(N, kargs(), phases(), v, S.p, Sw.p);
    }
};

GfnffEwaldHip::GfnffEwaldHip()
    : m(new Impl)
{
    if (const char* f = curcuma::gfnff::devopt("dev_ewald_device_fail"))
        m->fail_inject = f;
    if (const char* f = curcuma::gfnff::devopt("dev_ewald_profile"))
        m->profile = f[0] && std::strcmp(f, "0") != 0;
    if (const char* f = curcuma::gfnff::devopt("dev_ewald_cells"))   // Dec 17, 2026: 0 = all-pairs candidate search
        m->use_cells = std::strcmp(f, "0") != 0;
    if (hipStreamCreateWithFlags(&m->stream, hipStreamNonBlocking) != hipSuccess)
        m->stream = nullptr;
}

GfnffEwaldHip::~GfnffEwaldHip()
{
    if (m && m->stream)
        (void)hipStreamDestroy(m->stream);
}

// Claude Generated (Dec 17, 2026): PARAMs pme, pme_spacing, pme_order (same clamps as GfnffEwaldGPU::configurePme)
bool GfnffEwaldHip::configurePme(bool on, double spacing, int order)
{
    m->pme = on;
    m->spacing = std::max(0.2, spacing);
    m->order = std::min(12, std::max(4, order));
    m->valid = false;
    return true;
}

std::string GfnffEwaldHip::lastError() const { return m->err; }
double GfnffEwaldHip::lastPrepareMs() const { return m->last_prepare_ms; }

// Claude Generated (Nov 2026, A2/S3): pair list, kernel values and phase table of this geometry on the device
bool GfnffEwaldHip::prepare(const curcuma::ewald::EwaldSum& ew, const Eigen::MatrixXd& positions, const Eigen::VectorXd& alp)
{
    Impl& I = *m;
    I.last_prepare_ms = 0.0;
    if (!I.stream) {
        I.err = "GfnffEwaldHip: no HIP stream";
        return false;
    }
    if (I.fail_inject == "prepare") {
        I.err = "GfnffEwaldHip: fault injection (-gfnff.dev_ewald_device_fail=prepare)";
        I.valid = false;
        return false;
    }
    const int N = static_cast<int>(positions.rows());
    if (positions.cols() != 3 || alp.size() != N || N < 1) {
        I.err = "GfnffEwaldHip: positions must be N x 3 and alp of length N";
        return false;
    }
    const curcuma::ewald::EwaldParameters& par = ew.parameters();
    const PBCUtils::OrthoCell& cell = ew.cell();
    // Dec 2026 (triclinic stage 4c): a skewed EwaldSum carries an inactive OrthoCell; key = reduced lattice
    const bool skew = ew.isSkewed();
    const PBCUtils::CellGeometry& cg = ew.cellGeometry();
    bool same_cell = (skew == I.skew);
    for (int e = 0; e < 9 && same_cell && skew; ++e)
        same_cell = (I.A_key[e] == cg.A[e]);
    const bool same_setup = I.valid && same_cell && I.N == N && I.alpha == par.alpha && I.r_cut == par.r_cut && I.k_max == par.k_max
        && I.L[0] == cell.L[0] && I.L[1] == cell.L[1] && I.L[2] == cell.L[2] && I.nk == ew.numberOfKVectors();
    if (same_setup) {
        bool same = true;
        for (Eigen::Index c = 0; c < 3 && same; ++c)
            for (Eigen::Index r = 0; r < N; ++r)
                if (I.pos_key(r, c) != positions(r, c)) { same = false; break; }
        for (Eigen::Index r = 0; r < N && same; ++r)
            if (I.alp_key(r) != alp(r)) same = false;
        if (same) {
            ++m_stats.key_hits;
            return true;
        }
    }
    const auto t0 = std::chrono::steady_clock::now();
    I.valid = false;
    I.begin();
    if (!same_setup && I.pme) {   // Dec 17, 2026: mesh, influence function, FFT tables; no k tables or phase table
        if (!(skew ? I.setupMeshSkew(cg, par.alpha, ew.volume()) : I.setupMesh(cell, par.alpha, ew.volume())))
            return false;
        I.nk = ew.numberOfKVectors();
        I.N = N;
        I.alpha = par.alpha;
        I.r_cut = par.r_cut;
        I.k_max = par.k_max;
        for (int a = 0; a < 3; ++a) {
            I.L[a] = cell.L[a];
            I.cell.L[a] = cell.L[a];
            I.cell.inv_L[a] = cell.inv_L[a];
            I.cell.Lf[a] = static_cast<float>(cell.L[a]);
            I.cell.inv_Lf[a] = static_cast<float>(cell.inv_L[a]);
        }
        I.cell.rc2 = par.r_cut * par.r_cut;
        I.cell.rcf2 = static_cast<float>((par.r_cut + 0.05) * (par.r_cut + 0.05));
        I.nslice = 1;
        const size_t nw = 3 * static_cast<size_t>(N) * I.order;
        if (!I.ck(I.w.ensure(nw), "alloc PME weights") || !I.ck(I.dw.ensure(nw), "alloc PME weights") || !I.ck(I.midx.ensure(nw), "alloc PME indices")
            || !I.ck(I.kitems.ensure(7 * static_cast<size_t>(Impl::PME_EBLOCKS)), "alloc PME items")
            || !I.ck(I.pos.ensure(3 * static_cast<size_t>(N)), "alloc positions") || !I.ck(I.pf.ensure(3 * static_cast<size_t>(N)), "alloc positions")
            || !I.ck(I.alp.ensure(N), "alloc alp") || !I.ck(I.count.ensure(N + 1), "alloc counts")
            || !I.ck(I.start.ensure(N + 1), "alloc starts") || !I.ck(I.x.ensure(N), "alloc x") || !I.ck(I.y.ensure(N), "alloc y")
            || !I.ck(I.part.ensure(3 * static_cast<size_t>(N)), "alloc partials")
            || !I.ck(I.e_atom.ensure(N), "alloc atom energies") || !I.ck(I.v_atom.ensure(6 * static_cast<size_t>(N)), "alloc atom virials")
            || !I.ck(I.g.ensure(3 * static_cast<size_t>(N)), "alloc gradient") || !I.ck(I.sums.ensure(16), "alloc sums")
            || !I.ck(I.h_vec.ensure(3 * static_cast<size_t>(N)), "alloc pinned") || !I.ck(I.h_out.ensure(16), "alloc pinned"))
            return false;
    }
    if (!same_setup && !I.pme) {
        // k tables: groups of <= KGROUP consecutive k with the same (n_x, n_y) and consecutive n_z (list order of EwaldSum)
        const std::vector<double> kt = ew.kVectorTable();
        const std::vector<int> kn = ew.kVectorIndices();
        const int nk = ew.numberOfKVectors();
        std::vector<int4> grp;
        std::vector<int> nz(nk);
        for (int kk = 0; kk < nk; ++kk) {
            nz[kk] = kn[3 * kk + 2];
            const bool extend = !grp.empty() && grp.back().y < KGROUP && grp.back().z == kn[3 * kk] && grp.back().w == kn[3 * kk + 1]
                && kn[3 * (kk - 1) + 2] + 1 == kn[3 * kk + 2];
            if (extend)
                ++grp.back().y;
            else
                grp.push_back(make_int4(kk, 1, kn[3 * kk], kn[3 * kk + 1]));
        }
        I.nk = nk;
        I.ngroups = static_cast<int>(grp.size());
        for (int a = 0; a < 3; ++a)
            I.nmax[a] = ew.nmax(a);
        if (!I.ck(I.kw.ensure(kt.size()), "alloc k table") || !I.ck(I.knz.ensure(nk), "alloc k table")
            || !I.ck(I.groups.ensure(grp.size()), "alloc k groups") || !I.ck(I.S.ensure(2 * static_cast<size_t>(nk)), "alloc S") || !I.ck(I.Sw.ensure(2 * static_cast<size_t>(nk)), "alloc S")
            || !I.ck(I.kitems.ensure(7 * static_cast<size_t>(nk)), "alloc k items"))
            return false;
        if (!I.ck(hipMemcpyAsync(I.kw.p, kt.data(), kt.size() * sizeof(double), hipMemcpyHostToDevice, I.stream), "upload k table")
            || !I.ck(hipMemcpyAsync(I.knz.p, nz.data(), nz.size() * sizeof(int), hipMemcpyHostToDevice, I.stream), "upload k table")
            || !I.ck(hipMemcpyAsync(I.groups.p, grp.data(), grp.size() * sizeof(int4), hipMemcpyHostToDevice, I.stream), "upload groups")
            || !I.ck(hipStreamSynchronize(I.stream), "k table sync"))
            return false;
        I.N = N;
        I.alpha = par.alpha;
        I.r_cut = par.r_cut;
        I.k_max = par.k_max;
        for (int a = 0; a < 3; ++a) {
            I.L[a] = cell.L[a];
            I.cell.L[a] = cell.L[a];
            I.cell.inv_L[a] = cell.inv_L[a];
            I.cell.Lf[a] = static_cast<float>(cell.L[a]);
            I.cell.inv_Lf[a] = static_cast<float>(cell.inv_L[a]);
        }
        I.cell.rc2 = par.r_cut * par.r_cut;
        I.cell.rcf2 = static_cast<float>((par.r_cut + 0.05) * (par.r_cut + 0.05));
        // slices of the per-atom reciprocal pass: enough blocks for the device (fixed per N and k list: deterministic)
        const int atom_blocks = (N + KPASS_ATOMS - 1) / KPASS_ATOMS;
        I.nslice = std::max(1, std::min(32, std::min(I.ngroups, (512 + atom_blocks - 1) / atom_blocks)));
        if (!I.ck(I.pos.ensure(3 * static_cast<size_t>(N)), "alloc positions") || !I.ck(I.pf.ensure(3 * static_cast<size_t>(N)), "alloc positions")
            || !I.ck(I.alp.ensure(N), "alloc alp") || !I.ck(I.count.ensure(N + 1), "alloc counts")
            || !I.ck(I.start.ensure(N + 1), "alloc starts") || !I.ck(I.x.ensure(N), "alloc x") || !I.ck(I.y.ensure(N), "alloc y")
            || !I.ck(I.part.ensure(3 * static_cast<size_t>(I.nslice) * N), "alloc partials")
            || !I.ck(I.e_atom.ensure(N), "alloc atom energies") || !I.ck(I.v_atom.ensure(6 * static_cast<size_t>(N)), "alloc atom virials")
            || !I.ck(I.g.ensure(3 * static_cast<size_t>(N)), "alloc gradient") || !I.ck(I.sums.ensure(16), "alloc sums")
            || !I.ck(I.h_vec.ensure(3 * static_cast<size_t>(N)), "alloc pinned") || !I.ck(I.h_out.ensure(16), "alloc pinned"))
            return false;
        for (int a = 0; a < 3; ++a)
            if (!I.ck(I.re[a].ensure(static_cast<size_t>(I.nmax[a] + 1) * N), "alloc phase table")
                || !I.ck(I.im[a].ensure(static_cast<size_t>(I.nmax[a] + 1) * N), "alloc phase table"))
                return false;
    }
    if (!same_setup) {   // Dec 2026 (triclinic stage 4c)
        I.skew = skew;
        if (skew) {
            for (int e = 0; e < 9; ++e) {
                I.sk.A[e] = cg.A[e];
                I.sk.Ainv[e] = cg.Ainv[e];
                I.A_key[e] = cg.A[e];
            }
            I.sk.rc2 = par.r_cut * par.r_cut;
            for (int a = 0; a < 3; ++a) I.sk_width[a] = cg.width[a];
            double amax = 0.0;   // max_c sum_a |A_ca|: bound of the float error of d (SkewF)
            for (int c = 0; c < 3; ++c)
                amax = std::max(amax, std::abs(cg.A[c]) + std::abs(cg.A[3 + c]) + std::abs(cg.A[6 + c]));
            const double delta = std::sqrt(3.0) * amax * 3e-7;
            for (int e = 0; e < 9; ++e) I.skf.A[e] = static_cast<float>(cg.A[e]);
            I.skf.rcf2 = static_cast<float>((par.r_cut + 0.05 + 4.0 * delta) * (par.r_cut + 0.05 + 4.0 * delta));
        }
    }
    // positions atom-major (x y z per atom), widths
    for (int i = 0; i < N; ++i)
        for (int a = 0; a < 3; ++a)
            I.h_vec.p[3 * i + a] = positions(i, a);
    if (!I.ck(hipMemcpyAsync(I.pos.p, I.h_vec.p, 3 * static_cast<size_t>(N) * sizeof(double), hipMemcpyHostToDevice, I.stream), "upload positions"))
        return false;
    std::vector<double> alp_h(alp.data(), alp.data() + N);
    if (!I.ck(hipMemcpyAsync(I.alp.p, alp_h.data(), N * sizeof(double), hipMemcpyHostToDevice, I.stream), "upload alp"))
        return false;
    I.mark(same_setup ? "upload" : "setup+upload");
    if (!skew)
        k_ew_wrapf<<<(3 * N + 255) / 256, 256, 0, I.stream>>>(N, I.pos.p, I.cell, I.pf.p);
    else
        k_ew_fracf_skew<<<(3 * N + 255) / 256, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.pf.p);
    if (skew) {   // Dec 23, 2026 (triclinic stage 6, as CUDA): fractional cell list, same > 27 cells rule as the box below
        const double edge = par.r_cut + 0.10;
        const int3 nc = make_int3(static_cast<int>(I.sk_width[0] / edge), static_cast<int>(I.sk_width[1] / edge),
                                  static_cast<int>(I.sk_width[2] / edge));
        I.ncells = I.use_cells && nc.x >= 3 && nc.y >= 3 && nc.z >= 3 && nc.x * nc.y * nc.z > 27 ? nc : make_int3(0, 0, 0);
    } else {   // Dec 17, 2026 (as CUDA): cells of edge >= r_cut + margin; fewer than three along an axis: all-pairs search.
        // Unlike CUDA, 3 x 3 x 3 also takes the all-pairs search: the 27-cell stencil is then the whole box, nothing is
        // pruned and only the row sort is added (24000 atoms, direct sum: list 26.4 ms with cells vs 4.7 ms without).
        const double edge = par.r_cut + 0.10;
        const int3 nc = make_int3(static_cast<int>(cell.L[0] / edge), static_cast<int>(cell.L[1] / edge), static_cast<int>(cell.L[2] / edge));
        I.ncells = I.use_cells && nc.x >= 3 && nc.y >= 3 && nc.z >= 3 && nc.x * nc.y * nc.z > 27 ? nc : make_int3(0, 0, 0);
    }
    if (I.ncells.x > 0) {
        const int ncell = I.ncells.x * I.ncells.y * I.ncells.z;
        if (!I.ck(I.cid.ensure(N), "alloc cells") || !I.ck(I.cid_sorted.ensure(N), "alloc cells") || !I.ck(I.atom_id.ensure(N), "alloc cells")
            || !I.ck(I.atom_sorted.ensure(N), "alloc cells") || !I.ck(I.cell_start.ensure(ncell + 1), "alloc cells"))
            return false;
        if (skew)
            k_ew_cell_id_skew<<<(N + 255) / 256, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.ncells, I.cid.p, I.atom_id.p);
        else
        k_ew_cell_id<<<(N + 255) / 256, 256, 0, I.stream>>>(N, I.pf.p, I.cell, I.ncells, I.cid.p, I.atom_id.p);
        size_t sb = 0;
        if (!I.ck(hipcub::DeviceRadixSort::SortPairs(nullptr, sb, I.cid.p, I.cid_sorted.p, I.atom_id.p, I.atom_sorted.p, N, 0, 32, I.stream), "cell sort size")
            || !I.ck(I.sort_tmp.ensure(sb), "alloc cell sort")
            || !I.ck(hipcub::DeviceRadixSort::SortPairs(I.sort_tmp.p, sb, I.cid.p, I.cid_sorted.p, I.atom_id.p, I.atom_sorted.p, N, 0, 32, I.stream), "cell sort"))
            return false;
        k_ew_cell_start<<<(ncell + 256) / 256, 256, 0, I.stream>>>(N, ncell, I.cid_sorted.p, I.cell_start.p);
        if (skew)
            k_ew_cells_skew<false><<<(N + 1 + 7) / 8, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.pf.p, I.skf, I.ncells, I.cell_start.p,
                I.atom_sorted.p, I.count.p, nullptr, nullptr, nullptr);
        else
        k_ew_cells<false><<<(N + 1 + 7) / 8, 256, 0, I.stream>>>(N, I.pf.p, I.cell, I.ncells, I.cell_start.p, I.atom_sorted.p,
            I.count.p, nullptr, nullptr, nullptr);
    } else if (skew)
        k_ew_count_skew<<<(N + 1 + 7) / 8, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.pf.p, I.skf, I.count.p);
    else
        k_ew_count<<<(N + 1 + 7) / 8, 256, 0, I.stream>>>(N, I.pf.p, I.cell, I.count.p);
    size_t tmp_bytes = 0;
    if (!I.ck(hipcub::DeviceScan::ExclusiveSum(nullptr, tmp_bytes, I.count.p, I.start.p, N + 1, I.stream), "scan size")
        || !I.ck(I.scan_tmp.ensure(tmp_bytes), "alloc scan")
        || !I.ck(hipcub::DeviceScan::ExclusiveSum(I.scan_tmp.p, tmp_bytes, I.count.p, I.start.p, N + 1, I.stream), "scan"))
        return false;
    int total = 0;
    if (!I.ck(hipMemcpyAsync(&total, I.start.p + N, sizeof(int), hipMemcpyDeviceToHost, I.stream), "download pair count")
        || !I.ck(hipStreamSynchronize(I.stream), "pair count sync"))
        return false;
    I.mark("count+scan");
    if (total < 0) {
        I.err = "GfnffEwaldHip: pair count overflow";
        return false;
    }
    if (!I.ck(I.nbr.ensure(total), "alloc pair list") || !I.ck(I.owner.ensure(total), "alloc pair list")
        || !I.ck(I.K.ensure(total), "alloc kernel") || !I.ck(I.dK.ensure(total), "alloc kernel"))
        return false;
    bool cell_fill = false;
    if (I.ncells.x > 0 && total > 0) {
        // longest row (count[N] is free after the scan); rows above EW_ROW_SORT_MAX: the all-pairs fill below gives
        // the same list (same predicate, same start), so no segmented sort is needed
        int longest = 0;
        size_t mb = 0;
        if (!I.ck(hipcub::DeviceReduce::Max(nullptr, mb, I.count.p, I.count.p + N, N, I.stream), "row max size")
            || !I.ck(I.scan_tmp.ensure(std::max(mb, tmp_bytes)), "alloc row max")
            || !I.ck(hipcub::DeviceReduce::Max(I.scan_tmp.p, mb, I.count.p, I.count.p + N, N, I.stream), "row max")
            || !I.ck(hipMemcpyAsync(&longest, I.count.p + N, sizeof(int), hipMemcpyDeviceToHost, I.stream), "download row max")
            || !I.ck(hipStreamSynchronize(I.stream), "row max sync"))
            return false;
        if (longest <= EW_ROW_SORT_MAX) {
            if (!I.ck(I.nbr_raw.ensure(total), "alloc pair list"))
                return false;
            if (skew)
                k_ew_cells_skew<true><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.pf.p, I.skf, I.ncells, I.cell_start.p,
                    I.atom_sorted.p, nullptr, I.start.p, I.nbr_raw.p, I.owner.p);
            else
            k_ew_cells<true><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.pf.p, I.cell, I.ncells, I.cell_start.p, I.atom_sorted.p,
                nullptr, I.start.p, I.nbr_raw.p, I.owner.p);
            k_ew_sort_rows<<<N, 128, 0, I.stream>>>(I.start.p, I.nbr_raw.p, I.nbr.p);
            cell_fill = true;
        }
    }
    if (!cell_fill && skew)
        k_ew_fill_skew<<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.pos.p, I.sk, I.pf.p, I.skf, I.start.p, I.nbr.p, I.owner.p);
    else if (!cell_fill)
        k_ew_fill<<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.pf.p, I.cell, I.start.p, I.nbr.p, I.owner.p);
    I.mark("list");
    if (total > 0 && skew)
        k_ew_kernel_skew<<<static_cast<unsigned>((total + 255) / 256), 256, 0, I.stream>>>(total, I.pos.p, I.alp.p, I.sk, I.alpha,
            I.owner.p, I.nbr.p, I.K.p, I.dK.p);
    else if (total > 0)
        k_ew_kernel<<<static_cast<unsigned>((total + 255) / 256), 256, 0, I.stream>>>(total, I.pos.p, I.alp.p, I.cell, I.alpha,
            I.owner.p, I.nbr.p, I.K.p, I.dK.p);
    I.mark("fill");
    if (I.pme && skew)
        k_pme_weights_skew<<<(3 * N + 127) / 128, 128, 0, I.stream>>>(N, I.order, I.mesh, I.pos.p, I.sk, I.w.p, I.dw.p, I.midx.p);
    else if (I.pme)
        k_pme_weights<<<(3 * N + 127) / 128, 128, 0, I.stream>>>(N, I.order, I.mesh, I.pos.p, I.cell, I.w.p, I.dw.p, I.midx.p);
    else if (skew)
        k_ew_phase_skew<<<(3 * N + 127) / 128, 128, 0, I.stream>>>(N, I.pos.p, I.sk, I.phases());
    else
        k_ew_phase<<<(3 * N + 127) / 128, 128, 0, I.stream>>>(N, I.pos.p, I.cell, I.phases());
    if (!I.ck(hipGetLastError(), "launch") || !I.ck(hipStreamSynchronize(I.stream), "build sync"))
        return false;
    I.mark("phase");
    if (I.profile) {
        char buf[128];
        std::snprintf(buf, sizeof(buf), " N=%d nk=%d groups=%d slices=%d entries=%d cells=%dx%dx%d", N, I.nk, I.ngroups, I.nslice, total,
            I.ncells.x, I.ncells.y, I.ncells.z);
        I.prof += buf;
    }
    I.flush("prepare");
    I.npairs_full = total;
    I.pos_key = positions;
    I.alp_key = alp;
    I.valid = true;
    ++m_stats.rebuilds;
    m_stats.full_pairs = total;
    I.last_prepare_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

// Claude Generated (Nov 2026, A2/S3b): y = (A_real + A_recip) x, the operator of the periodic pcg
bool GfnffEwaldHip::potentials(const Eigen::VectorXd& xin, Eigen::VectorXd& yout)
{
    Impl& I = *m;
    if (!I.valid) {
        I.err = "GfnffEwaldHip: potentials() before a successful prepare()";
        return false;
    }
    if (I.fail_inject == "potentials") {
        I.err = "GfnffEwaldHip: fault injection (-gfnff.dev_ewald_device_fail=potentials)";
        return false;
    }
    if (xin.size() != I.N) {
        I.err = "GfnffEwaldHip: vector length differs from the prepared geometry";
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const int N = I.N;
    std::memcpy(I.h_vec.p, xin.data(), N * sizeof(double));
    if (!I.ck(hipMemcpyAsync(I.x.p, I.h_vec.p, N * sizeof(double), hipMemcpyHostToDevice, I.stream), "upload x"))
        return false;
    I.begin();
    if (I.pme) {
        if (!I.reciprocal(xin.cwiseAbs().maxCoeff(), false))
            return false;
        if (I.skew)
            k_pme_gather_skew<false><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.order, I.mesh, I.sk, I.mesh_c.p, nullptr, I.w.p, I.dw.p, I.midx.p, I.part.p);
        else
            k_pme_gather<false><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.order, I.mesh, I.cell, I.mesh_c.p, nullptr, I.w.p, I.dw.p, I.midx.p, I.part.p);
        I.mark("pme");
    } else {
        I.structureFactors(I.x.p);
        I.mark("sf");
        k_ew_kpass<false><<<dim3((N + KPASS_ATOMS - 1) / KPASS_ATOMS, I.nslice), KPASS_ATOMS, 0, I.stream>>>(
            N, I.kargs(), I.phases(), I.Sw.p, nullptr, I.nslice, I.part.p);
        I.mark("kpot");
    }
    k_ew_real_pot<<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.start.p, I.nbr.p, I.K.p, I.x.p, I.nslice, I.part.p, I.y.p);
    I.mark("real");
    if (!I.ck(hipGetLastError(), "launch potentials")
        || !I.ck(hipMemcpyAsync(I.h_vec.p, I.y.p, N * sizeof(double), hipMemcpyDeviceToHost, I.stream), "download y")
        || !I.ck(hipStreamSynchronize(I.stream), "potentials sync"))
        return false;
    I.mark("down");
    I.flush("potentials");
    yout.resize(N);
    std::memcpy(yout.data(), I.h_vec.p, N * sizeof(double));
    ++m_stats.potentials_calls;
    m_stats.potentials_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

// Claude Generated (Nov 2026, A2/S3a): pair energy, gradient and virial at fixed charges
bool GfnffEwaldHip::evaluate(const Eigen::VectorXd& qin, curcuma::ewald::EwaldEnergyTerms& terms, Eigen::MatrixXd* grad,
    Eigen::Matrix3d* virial)
{
    Impl& I = *m;
    if (!I.valid) {
        I.err = "GfnffEwaldHip: evaluate() before a successful prepare()";
        return false;
    }
    if (I.fail_inject == "evaluate") {
        I.err = "GfnffEwaldHip: fault injection (-gfnff.dev_ewald_device_fail=evaluate)";
        return false;
    }
    if (qin.size() != I.N) {
        I.err = "GfnffEwaldHip: charge vector length differs from the prepared geometry";
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const int N = I.N;
    const bool want_g = grad != nullptr;
    const bool want_v = virial != nullptr && want_g;
    std::memcpy(I.h_vec.p, qin.data(), N * sizeof(double));
    if (!I.ck(hipMemcpyAsync(I.x.p, I.h_vec.p, N * sizeof(double), hipMemcpyHostToDevice, I.stream), "upload q"))
        return false;
    if (I.pme) {
        if (!I.reciprocal(qin.cwiseAbs().maxCoeff(), true))
            return false;
        if (want_g && I.skew)
            k_pme_gather_skew<true><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.order, I.mesh, I.sk, I.mesh_c.p, I.x.p, I.w.p, I.dw.p, I.midx.p, I.part.p);
        else if (want_g)
            k_pme_gather<true><<<(N + 7) / 8, 256, 0, I.stream>>>(N, I.order, I.mesh, I.cell, I.mesh_c.p, I.x.p, I.w.p, I.dw.p, I.midx.p, I.part.p);
    } else
        I.structureFactors(I.x.p);
    if (want_g && !I.pme && I.skew)   // Dec 2026 (triclinic stage 4): per-k Cartesian k
        k_ew_kpass_grad_skew<<<dim3((N + KPASS_ATOMS - 1) / KPASS_ATOMS, I.nslice), KPASS_ATOMS, 0, I.stream>>>(
            N, I.kargs(), I.phases(), I.Sw.p, I.x.p, I.nslice, I.part.p);
    else if (want_g && !I.pme)
        k_ew_kpass<true><<<dim3((N + KPASS_ATOMS - 1) / KPASS_ATOMS, I.nslice), KPASS_ATOMS, 0, I.stream>>>(
            N, I.kargs(), I.phases(), I.Sw.p, I.x.p, I.nslice, I.part.p);
    const dim3 rg((N + 7) / 8), rb(256);
    double* gx = I.g.p;
    double* gy = I.g.p + N;
    double* gz = I.g.p + 2 * static_cast<size_t>(N);
    if (I.skew && want_v)
        k_ew_real_eg_skew<true, true><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.sk, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    else if (I.skew && want_g)
        k_ew_real_eg_skew<true, false><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.sk, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    else if (I.skew)
        k_ew_real_eg_skew<false, false><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.sk, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    else if (want_v)
        k_ew_real_eg<true, true><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.cell, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    else if (want_g)
        k_ew_real_eg<true, false><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.cell, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    else
        k_ew_real_eg<false, false><<<rg, rb, 0, I.stream>>>(N, I.pos.p, I.cell, I.start.p, I.nbr.p, I.K.p, I.dK.p, I.x.p,
            I.nslice, I.part.p, I.e_atom.p, gx, gy, gz, I.v_atom.p);
    if (!I.pme)
        k_ew_kitems<<<(I.nk + 255) / 256, 256, 0, I.stream>>>(I.nk, I.kw.p, I.S.p, I.alpha, I.kitems.p);
    k_ew_sum_items<7><<<1, 1024, 0, I.stream>>>(I.pme ? Impl::PME_EBLOCKS : I.nk, I.kitems.p, I.sums.p);
    k_ew_sum_items<1><<<1, 1024, 0, I.stream>>>(N, I.e_atom.p, I.sums.p + 7);
    if (want_v)
        k_ew_sum_items<6><<<1, 1024, 0, I.stream>>>(N, I.v_atom.p, I.sums.p + 8);
    if (!I.ck(hipGetLastError(), "launch evaluate")
        || !I.ck(hipMemcpyAsync(I.h_out.p, I.sums.p, 14 * sizeof(double), hipMemcpyDeviceToHost, I.stream), "download sums"))
        return false;
    if (want_g && !I.ck(hipMemcpyAsync(I.h_vec.p, I.g.p, 3 * static_cast<size_t>(N) * sizeof(double), hipMemcpyDeviceToHost, I.stream),
                     "download gradient"))
        return false;
    if (!I.ck(hipStreamSynchronize(I.stream), "evaluate sync"))
        return false;
    const double* o = I.h_out.p;
    terms.reciprocal = o[0];
    terms.real = o[7];
    if (want_g) {
        grad->resize(N, 3);
        std::memcpy(grad->data(), I.h_vec.p, 3 * static_cast<size_t>(N) * sizeof(double));  // column-major = gx, gy, gz
    }
    if (want_v) {
        Eigen::Matrix3d v;
        v(0, 0) = o[1] + o[8];
        v(1, 1) = o[2] + o[9];
        v(2, 2) = o[3] + o[10];
        v(0, 1) = v(1, 0) = o[4] + o[11];
        v(0, 2) = v(2, 0) = o[5] + o[12];
        v(1, 2) = v(2, 1) = o[6] + o[13];
        *virial = v;
    } else if (virial) {
        virial->setZero();
    }
    ++m_stats.evaluate_calls;
    m_stats.evaluate_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

bool GfnffEwaldHip::usable() const { return m && m->stream != nullptr; }
