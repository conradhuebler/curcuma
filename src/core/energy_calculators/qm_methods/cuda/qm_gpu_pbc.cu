/*
 * < CUDA reciprocal-space part of the periodic native QM gradient (QM_PERIODIC GPU) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Dec 2026, QM_PERIODIC GPU; docs/QM_PERIODIC_2026-11.md section GPU). AI-generated, machine-tested
// on one RTX 5090 only. The quantity is described in ../qm_gpu_pbc_backend.h; the CPU twin is the reciprocal part of the
// shell loop of qmpbc::buildGradient (qm_periodic.cpp).
//
// Device layout (one job = one home shell a, m rows):
//   ra'  (nac+1) x 2ng, column 2g = Re, 2g + 1 = Im of reciprocal vector g, row nac = -rn (nuclear term folded in)
//   GaT  (nac+1) x m column-major: column r = row r of the host Ga (row-major), then dcv(r)
// per chunk of gc reciprocal vectors (columns 2 g0 .. 2 (g0 + gc) - 1):
//   FpT  (2gc x m) = ra'_chunk^T GaT            (GEMM: Fp = Ga ra - dcv rn, transposed so a warp reads along G)
//   rpT  (2gc x m) = pair Fourier transforms     (kernel ftRows, thread per (G, partner block b), fixed order)
//   part           derivative FTs contracted with Fp (kernel ftDeriv, block sums over G, fixed order)
//   R    (nac+1) x 2gc = GaT rp                   (GEMM; row nac = SD = rp^T dcv)
//   faux += aux phases, fnuc += nuclear phases   (kernels phases/nucPhases, one thread per P / atom, in chunk order)
// Fourier transform of a Hermite distribution: FT(G) = (pi/p)^1.5 exp(-G^2/4p) e^{-i G.P} sum_k h_k (-iG)^{t_k}; the
// factor (-i)^{t+u+v} makes every polynomial term purely real or purely imaginary, so the k sums are real.

#include "../qm_gpu_pbc_backend.h"
#include "qm_gpu_emulation.cuh"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>

namespace {

constexpr int kMaxL = 12;           // largest L of the simplex tables (real-space kernel: pair + aux)
constexpr int kMaxLFT = 5;          // largest L of a pair (derivative) distribution: orbital shells up to d (d-d derivative = 5)
constexpr int kMaxRowsBlock = 36;   // nA nB of a pair block (d x d cartesian)
constexpr int kThreads = 128;
constexpr double kPiD = 3.14159265358979323846264338327950288;

constexpr int kTuvTotal = 1820;  // sum_{L=0..12} nh(L) = C(16, 4)

__constant__ signed char c_tuv[kTuvTotal][3];
__constant__ int c_tuv_off[kMaxL + 2];

bool uploadTuv(std::string& why)
{
    signed char tuv[kTuvTotal][3];
    int off[kMaxL + 2];
    int o = 0;
    for (int L = 0; L <= kMaxL; ++L) {
        off[L] = o;
        for (int t = 0; t <= L; ++t)
            for (int u = 0; u <= L - t; ++u)
                for (int v = 0; v <= L - t - u; ++v) {
                    tuv[o][0] = (signed char)t;
                    tuv[o][1] = (signed char)u;
                    tuv[o][2] = (signed char)v;
                    ++o;
                }
    }
    off[kMaxL + 1] = o;
    if (o != kTuvTotal) {
        why = "periodic GPU: simplex table size";
        return false;
    }
    if (cudaMemcpyToSymbol(c_tuv, tuv, sizeof tuv) != cudaSuccess || cudaMemcpyToSymbol(c_tuv_off, off, sizeof off) != cudaSuccess) {
        why = "periodic GPU: constant table upload failed";
        return false;
    }
    return true;
}

/// q[k] = G_x^t G_y^u G_z^v times the real factor of (-i)^(t+u+v) (+1, -1, -1, +1 for n mod 4 = 0..3); terms with odd n
/// belong to the imaginary part. Simplex order of qm_periodic.cpp (t, u, v ascending).
__device__ inline void polyTable(const double G[3], int L, double* q)
{
    double px[kMaxLFT + 1], py[kMaxLFT + 1], pz[kMaxLFT + 1];
    px[0] = py[0] = pz[0] = 1.0;
    for (int t = 1; t <= L; ++t) {
        px[t] = px[t - 1] * G[0];
        py[t] = py[t - 1] * G[1];
        pz[t] = pz[t - 1] * G[2];
    }
    const int o = c_tuv_off[L], nh = c_tuv_off[L + 1] - o;
    for (int k = 0; k < nh; ++k) {
        const int t = c_tuv[o + k][0], u = c_tuv[o + k][1], v = c_tuv[o + k][2], n = (t + u + v) & 3;
        const double s = (n == 1 || n == 2) ? -1.0 : 1.0;
        q[k] = s * px[t] * py[u] * pz[v];
    }
}

__device__ inline void baseFactor(const qmpbc::GpuPbcDist& d, const double G[3], double G2, double& br, double& bi)
{
    const double amp = pow(kPiD / d.p, 1.5) * exp(-G2 / (4.0 * d.p));
    const double ph = -(G[0] * d.P[0] + G[1] * d.P[1] + G[2] * d.P[2]);
    double sn, cs;
    sincos(ph, &sn, &cs);
    br = amp * cs;
    bi = amp * sn;
}

/// sum_k h_k (-iG)^{tuv_k} -> (re, im), using the parity of t+u+v
__device__ inline void hermiteSum(const double* h, const double* q, int L, int nh, double& sr, double& si)
{
    const int o = c_tuv_off[L];
    double a = 0.0, b = 0.0;
    for (int k = 0; k < nh; ++k) {
        const int n = c_tuv[o + k][0] + c_tuv[o + k][1] + c_tuv[o + k][2];
        if (n & 1) b += h[k] * q[k];
        else a += h[k] * q[k];
    }
    sr = a;
    si = b;
}

/// rpT(2 gl + {0,1}, row) for the rows of partner block b (y) at reciprocal vector g0 + gl (x).
__global__ void ftRows(int g0, int gcount, const double* __restrict__ Gv, int nA, int nj, const int* __restrict__ b_row0,
                       const int* __restrict__ b_nB, const int* __restrict__ d_off, const qmpbc::GpuPbcDist* __restrict__ dist,
                       const double* __restrict__ hpool, double* __restrict__ rpT)
{
    const int gl = blockIdx.x * blockDim.x + threadIdx.x, b = blockIdx.y;
    if (gl >= gcount) return;
    const int g = g0 + gl, ld = 2 * gcount;
    const double G[3] = { Gv[3 * g], Gv[3 * g + 1], Gv[3 * g + 2] };
    const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2];
    const int nB = b_nB[b], row0 = b_row0[b], nc = nA * nB, d0 = d_off[b], d1 = d_off[b + 1];
    double acc[2 * kMaxRowsBlock];
    for (int c = 0; c < 2 * nc; ++c) acc[c] = 0.0;
    if (d1 > d0) {
        const int L = dist[d0].L, nh = c_tuv_off[L + 1] - c_tuv_off[L];
        double q[56];
        polyTable(G, L, q);
        for (int di = d0; di < d1; ++di) {
            const qmpbc::GpuPbcDist& d = dist[di];
            double br, bi;
            baseFactor(d, G, G2, br, bi);
            const double* h = hpool + d.hoff;
            for (int c = 0; c < nc; ++c) {
                double sr, si;
                hermiteSum(h + (size_t)c * nh, q, L, nh, sr, si);
                acc[2 * c] += sr * br - si * bi;
                acc[2 * c + 1] += sr * bi + si * br;
            }
        }
    }
    for (int c = 0; c < nc; ++c) {
        const long long row = (long long)(c / nB) * nj + row0 + c % nB;
        rpT[row * ld + 2 * gl] = acc[2 * c];
        rpT[row * ld + 2 * gl + 1] = acc[2 * c + 1];
    }
}

/// part[(blk0 + blockIdx.x) * nb * 6 + b * 6 + d] = sum over the block's G of w_G Re(FT(dd_{r,d}) conj(Fp_r)).
__global__ void ftDeriv(int g0, int gcount, int blk0, int nb, const double* __restrict__ Gv, const double* __restrict__ wt, int nA, int nj,
                        const int* __restrict__ b_row0, const int* __restrict__ b_nB, const int* __restrict__ dd_off,
                        const qmpbc::GpuPbcDist* __restrict__ dist, const double* __restrict__ hpool, const double* __restrict__ FpT,
                        double* __restrict__ part)
{
    __shared__ double red[6][kThreads];
    const int gl = blockIdx.x * blockDim.x + threadIdx.x, b = blockIdx.y;
    double g6[6] = { 0, 0, 0, 0, 0, 0 };
    if (gl < gcount) {
        const int g = g0 + gl, ld = 2 * gcount;
        const double G[3] = { Gv[3 * g], Gv[3 * g + 1], Gv[3 * g + 2] };
        const double G2 = G[0] * G[0] + G[1] * G[1] + G[2] * G[2], w = wt[g];
        const int nB = b_nB[b], row0 = b_row0[b], d0 = dd_off[b], d1 = dd_off[b + 1];
        if (d1 > d0) {
            const int L = dist[d0].L, nh = c_tuv_off[L + 1] - c_tuv_off[L];
            double q[56];
            polyTable(G, L, q);
            for (int di = d0; di < d1; ++di) {
                const qmpbc::GpuPbcDist& d = dist[di];
                double br, bi;
                baseFactor(d, G, G2, br, bi);
                const double* h = hpool + d.hoff;
                const int nrow = d.nc / 6;
                for (int r = 0; r < nrow; ++r) {
                    const long long row = (long long)(r / nB) * nj + row0 + r % nB;
                    const double fr = FpT[row * ld + 2 * gl], fi = FpT[row * ld + 2 * gl + 1];
                    for (int k6 = 0; k6 < 6; ++k6) {
                        double sr, si;
                        hermiteSum(h + (size_t)(r * 6 + k6) * nh, q, L, nh, sr, si);
                        const double re = sr * br - si * bi, im = sr * bi + si * br;
                        g6[k6] += w * (re * fr + im * fi);
                    }
                }
            }
        }
    }
    for (int k = 0; k < 6; ++k) red[k][threadIdx.x] = g6[k];
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if ((int)threadIdx.x < s)
            for (int k = 0; k < 6; ++k) red[k][threadIdx.x] += red[k][threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x < 6) part[((size_t)(blk0 + blockIdx.x) * nb + b) * 6 + threadIdx.x] = red[threadIdx.x][0];
}

/// faux(P, k) += -sum_g w G_k (R_im ra_re - R_re ra_im)  (P < nac; R: (nac+1) x 2gcount, ra': (nac+1) x 2ng)
__global__ void phases(int g0, int gcount, int nac, const double* __restrict__ Gv, const double* __restrict__ wt,
                       const double* __restrict__ R, const double* __restrict__ ra, double* __restrict__ faux)
{
    const int P = blockIdx.x * blockDim.x + threadIdx.x;
    if (P >= nac) return;
    const long long ldr = nac + 1;
    double s0 = 0, s1 = 0, s2 = 0;
    for (int gl = 0; gl < gcount; ++gl) {
        const int g = g0 + gl;
        const double Rre = R[P + (2 * gl) * ldr], Rim = R[P + (2 * gl + 1) * ldr];
        const double are = ra[P + (long long)(2 * g) * ldr], aim = ra[P + (long long)(2 * g + 1) * ldr];
        const double f3 = -wt[g] * (Rim * are - Rre * aim);
        s0 += f3 * Gv[3 * g];
        s1 += f3 * Gv[3 * g + 1];
        s2 += f3 * Gv[3 * g + 2];
    }
    faux[3 * P] += s0;
    faux[3 * P + 1] += s1;
    faux[3 * P + 2] += s2;
}

/// fnuc(C, k) += Z_C sum_g w G_k (SD_im n_re - SD_re n_im), SD = row nac of R
__global__ void nucPhases(int g0, int gcount, int nac, int natoms, const double* __restrict__ Gv, const double* __restrict__ wt,
                          const double* __restrict__ R, const double* __restrict__ rnA, const double* __restrict__ Z,
                          double* __restrict__ fnuc)
{
    const int C = blockIdx.x * blockDim.x + threadIdx.x;
    if (C >= natoms) return;
    const long long ldr = nac + 1;
    double s0 = 0, s1 = 0, s2 = 0;
    for (int gl = 0; gl < gcount; ++gl) {
        const int g = g0 + gl;
        const double SDre = R[nac + (2 * gl) * ldr], SDim = R[nac + (2 * gl + 1) * ldr];
        const double nre = rnA[C + (long long)(2 * g) * natoms], nim = rnA[C + (long long)(2 * g + 1) * natoms];
        const double fn = Z[C] * wt[g] * (SDim * nre - SDre * nim);
        s0 += fn * Gv[3 * g];
        s1 += fn * Gv[3 * g + 1];
        s2 += fn * Gv[3 * g + 2];
    }
    fnuc[3 * C] += s0;
    fnuc[3 * C + 1] += s1;
    fnuc[3 * C + 2] += s2;
}

/// gb6[i] = sum_blk part[blk * n + i] in block order (n = nb * 6)
__global__ void sumParts(int nblk, int n, const double* __restrict__ part, double* __restrict__ out)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double s = 0.0;
    for (int k = 0; k < nblk; ++k) s += part[(size_t)k * n + i];
    out[i] = s;
}

// ---------------------------------------------------------------------------------------------------------------------
// Real-space 3-centre derivatives (Claude Generated, Dec 2026): the quantity of the CPU loop "real space: 3-centre"
// of buildGradient (distDistContract with the erfc kernel), one thread per (pair image, aux shell).
// ---------------------------------------------------------------------------------------------------------------------

// Boys table of qmint::boysFunction (qm_integrals.cpp BoysTable: dT 0.05, T < 36, n <= 40, 7 Taylor terms; built here in
// long double by the same downward recursion)
constexpr double kBoysDT = 0.05, kBoysTmax = 36.0;
constexpr int kBoysNTAB = 40, kBoysNTaylor = 7;

std::vector<double> boysTableHost()
{
    const int npts = (int)std::lround(kBoysTmax / kBoysDT) + 2;
    std::vector<double> f((size_t)npts * (kBoysNTAB + 1), 0.0);
    const int M = kBoysNTAB + 200;
    std::vector<long double> G(M + 2, 0.0L);
    for (int i = 0; i < npts; ++i) {
        const long double T = (long double)i * kBoysDT;
        const long double eT = expl(-T);
        G[M + 1] = 0.0L;
        for (int n = M; n >= 0; --n) G[n] = (2.0L * T * G[n + 1] + eT) / (2.0L * n + 1.0L);
        for (int n = 0; n <= kBoysNTAB; ++n) f[(size_t)i * (kBoysNTAB + 1) + n] = (double)G[n];
    }
    return f;
}

/// F_0..F_maxN(T) as qmint::boysFunction (maxN <= NTAB - NTAYLOR + 1)
__device__ inline void boysDevice(int maxN, double T, double* F, const double* __restrict__ tab)
{
    if (T >= kBoysTmax) {
        const double eT = exp(-T);
        F[0] = 0.5 * sqrt(kPiD / T);
        for (int n = 0; n < maxN; ++n) F[n + 1] = ((2.0 * n + 1.0) * F[n] - eT) / (2.0 * T);
        return;
    }
    const int i = (int)(T / kBoysDT + 0.5);
    const double d = i * kBoysDT - T;
    const double* fi = tab + (size_t)i * (kBoysNTAB + 1) + maxN;
    const double inv[kBoysNTaylor] = { 1.0, 1.0, 1.0 / 2, 1.0 / 3, 1.0 / 4, 1.0 / 5, 1.0 / 6 };
    double acc = fi[kBoysNTaylor - 1];
    for (int k = kBoysNTaylor - 2; k >= 0; --k) acc = fi[k] + d * inv[k + 1] * acc;
    F[maxN] = acc;
    if (maxN > 0) {
        const double eT = exp(-T), T2 = 2.0 * T;
        for (int n = maxN - 1; n >= 0; --n) F[n] = (T2 * F[n + 1] + eT) / (2.0 * n + 1.0);
    }
}

/// position of (t, u, v), t+u+v <= L, in the simplex order of L (t, u, v ascending)
__device__ inline int simplexIndex(int L, int t, int u, int v)
{
    const int Lt = L - t;
    return (L + 1) * (L + 2) * (L + 3) / 6 - (Lt + 1) * (Lt + 2) * (Lt + 3) / 6 + u * (Lt + 1) - u * (u - 1) / 2 + v;
}

constexpr int kRealThreads = 64;  // two warps per block, one task per warp
constexpr int kMaxLReal = 12;  // pair derivative (<= 5) + aux (<= 7)

struct RealArgs {
    int ntask, nA, nj, lra, slot;      // slot: shared doubles per warp
    int nR, nM, nU;                    // sizes of R, M and U in the per-warp slot (V follows U)
    const int* task;                   // ntask x (pair image, aux shell): the pairs with an aux image within reach
    const qmpbc::GpuPbcPairImage* sp;
    const qmpbc::GpuPbcAuxShell* aux;
    const qmpbc::GpuPbcDist* aux_d;
    const double* aux_h;
    const qmpbc::GpuPbcDist* dd;
    const double* hpool;
    const int* b_row0;
    const int* b_nB;
    const double* GaT;
    const double* boys;
    double cell[3], omega, lnp;
    double* out;  // ntask x 6
};

/// out[task * 6 + d] = sum_Tk sum_(x in dd(sp), y in aux c) sum_r sum_ib h_x[r, d][ib] V[ib][r],
/// V = M U,  M[ib][ik] = (-1)^{|k|} R[b + k],  U[ik][r] = sum_ck h_y[ck][ik] Gamma(r, ao_c + ck),
/// R the Hermite table of the erfc kernel pref [R(alpha) - s R(alpha_w)] (one recursion on the combined base).
/// One warp per task (pair image sp, aux shell c; host-screened list); the lanes split R, M, U, V and the (r, d) sums, every
/// lane keeps fixed (r, d) partial sums, the warp reduction is a fixed tree: the result does not depend on scheduling.
__global__ void __launch_bounds__(kRealThreads) real3c(RealArgs A)
{
    extern __shared__ double smem[];
    // simplex tables in shared memory: the lanes index them with different entries (constant memory would serialise)
    __shared__ signed char s_tuv[kTuvTotal][3];
    __shared__ int s_off[kMaxL + 2];
    for (int e = threadIdx.x; e < kTuvTotal; e += blockDim.x)
        for (int k = 0; k < 3; ++k) s_tuv[e][k] = c_tuv[e][k];
    if (threadIdx.x < kMaxL + 2) s_off[threadIdx.x] = c_tuv_off[threadIdx.x];
    __syncthreads();
    const int lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
    const int t = blockIdx.x * (kRealThreads / 32) + warp;
    if (t >= A.ntask) return;  // whole warp
    const int sp = A.task[2 * t], c = A.task[2 * t + 1];
    double* R = smem + (size_t)warp * A.slot;
    double* M = R + A.nR;
    double* U = M + A.nM;
    double* V = U + A.nU;
    const qmpbc::GpuPbcPairImage P = A.sp[sp];
    const qmpbc::GpuPbcAuxShell S = A.aux[c];
    const double w = A.omega, w2inv = 1.0 / (w * w);
    const double aw0 = 1.0 / (1.0 / P.pmin + 1.0 / S.amin + w2inv);
    const double Rc = sqrt((A.lnp + 8.0) / aw0) + P.half;
    const double D[3] = { P.M[0] - S.x, P.M[1] - S.y, P.M[2] - S.z };
    int lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        lo[k] = (int)ceil((D[k] - Rc) / A.cell[k]);
        hi[k] = (int)floor((D[k] + Rc) / A.cell[k]);
    }
    const int nB = A.b_nB[P.b], row0 = A.b_row0[P.b];
    double accd[6] = { 0, 0, 0, 0, 0, 0 };  // lane-private partial sums of the (r, d) entries lane, lane + 32, ...
    double F1[kMaxLReal + 1], F2[kMaxLReal + 1], fac[kMaxLReal + 1];
    for (int yi = S.d0; yi < S.d1; ++yi) {
        const qmpbc::GpuPbcDist Y = A.aux_d[yi];
        const int nky = (Y.L + 1) * (Y.L + 2) * (Y.L + 3) / 6, oY = s_off[Y.L];
        const double* hy = A.aux_h + Y.hoff;
        bool u_ready = false;
        int nrow = 0;
        for (int nx = lo[0]; nx <= hi[0]; ++nx)
            for (int ny = lo[1]; ny <= hi[1]; ++ny)
                for (int nz = lo[2]; nz <= hi[2]; ++nz) {
                    const double T[3] = { nx * A.cell[0], ny * A.cell[1], nz * A.cell[2] };
                    const double dx = D[0] - T[0], dy = D[1] - T[1], dz = D[2] - T[2];
                    if (dx * dx + dy * dy + dz * dz > Rc * Rc) continue;
                    for (int xi = P.dd0; xi < P.dd1; ++xi) {
                        const qmpbc::GpuPbcDist X = A.dd[xi];
                        const int nbx = (X.L + 1) * (X.L + 2) * (X.L + 3) / 6, oX = s_off[X.L];
                        const double* hx = A.hpool + X.hoff;
                        nrow = X.nc / 6;
                        if (!u_ready) {  // U[ik][r] (independent of the image and of x)
                            for (int e = lane; e < nky * nrow; e += 32) {
                                const int ik = e / nrow, r = e % nrow;
                                const long long row = (long long)(r / nB) * A.nj + row0 + r % nB;
                                const double* gw = A.GaT + row * A.lra + S.ao;
                                double uu = 0.0;
                                for (int ck = 0; ck < Y.nc; ++ck) uu += hy[(size_t)ck * nky + ik] * gw[ck];
                                U[e] = uu;
                            }
                            u_ready = true;
                        }
                        const int L = X.L + Y.L;
                        const double PQ[3] = { X.P[0] - Y.P[0] - T[0], X.P[1] - Y.P[1] - T[1], X.P[2] - Y.P[2] - T[2] };
                        const double p = X.p, q = Y.p;
                        const double alpha = p * q / (p + q), pref = 2.0 * pow(kPiD, 2.5) / (p * q * sqrt(p + q));
                        const double aw = alpha * w * w / (alpha + w * w), s = sqrt(aw / alpha);
                        const double R2 = PQ[0] * PQ[0] + PQ[1] * PQ[1] + PQ[2] * PQ[2];
                        if (lane == 0) {
                            boysDevice(L, alpha * R2, F1, A.boys);
                            boysDevice(L, aw * R2, F2, A.boys);
                        }
                        double m1 = 1.0, m2 = 1.0;
                        for (int n = 0; n <= L; ++n) {
                            const double f1 = __shfl_sync(0xffffffffu, F1[n], 0), f2 = __shfl_sync(0xffffffffu, F2[n], 0);
                            fac[n] = pref * (m1 * f1 - s * m2 * f2);
                            m1 *= -2.0 * alpha;
                            m2 *= -2.0 * aw;
                        }
                        // Hermite recursion in place (level n from level n + 1, totals descending); the lanes share the
                        // entries of one total, which read only lower totals of the previous level
                        __syncwarp();
                        if (lane == 0) R[0] = fac[L];
                        __syncwarp();
                        for (int n = L - 1; n >= 0; --n) {
                            for (int k = L - n; k >= 1; --k) {
                                const int ne = (k + 1) * (k + 2) / 2;  // (t, u) with t + u <= k, v = k - t - u
                                for (int e = lane; e < ne; e += 32) {
                                    int t = 0, rem = e;
                                    while (rem > k - t) {
                                        rem -= k - t + 1;
                                        ++t;
                                    }
                                    const int u = rem, v = k - t - u;
                                    double r;
                                    if (t > 0)
                                        r = (t > 1 ? (t - 1) * R[simplexIndex(L, t - 2, u, v)] : 0.0) + PQ[0] * R[simplexIndex(L, t - 1, u, v)];
                                    else if (u > 0)
                                        r = (u > 1 ? (u - 1) * R[simplexIndex(L, 0, u - 2, v)] : 0.0) + PQ[1] * R[simplexIndex(L, 0, u - 1, v)];
                                    else
                                        r = (v > 1 ? (v - 1) * R[simplexIndex(L, 0, 0, v - 2)] : 0.0) + PQ[2] * R[simplexIndex(L, 0, 0, v - 1)];
                                    R[simplexIndex(L, t, u, v)] = r;
                                }
                                __syncwarp();
                            }
                            if (lane == 0) R[0] = fac[n];
                            __syncwarp();
                        }
                        // M[ib][ik]
                        for (int e = lane; e < nbx * nky; e += 32) {
                            const int ib = e / nky, ik = e % nky;
                            const int tk = s_tuv[oY + ik][0], uk = s_tuv[oY + ik][1], vk = s_tuv[oY + ik][2];
                            const double rr = R[simplexIndex(L, s_tuv[oX + ib][0] + tk, s_tuv[oX + ib][1] + uk, s_tuv[oX + ib][2] + vk)];
                            M[e] = (tk + uk + vk) & 1 ? -rr : rr;
                        }
                        __syncwarp();
                        // V[ib][r] = sum_ik M[ib][ik] U[ik][r]
                        for (int e = lane; e < nbx * nrow; e += 32) {
                            const int ib = e / nrow, r = e % nrow;
                            double vv = 0.0;
                            for (int ik = 0; ik < nky; ++ik) vv += M[ib * nky + ik] * U[ik * nrow + r];
                            V[e] = vv;
                        }
                        __syncwarp();
                        // (r, d) sums: lane e handles entries e, e + 32, ...; folded into accd[d] in a fixed order
                        for (int e = lane; e < nrow * 6; e += 32) {
                            const int r = e / 6, d = e % 6;
                            const double* h = hx + (size_t)(r * 6 + d) * nbx;
                            double t6 = 0.0;
                            for (int ib = 0; ib < nbx; ++ib) t6 += h[ib] * V[ib * nrow + r];
                            accd[d] += t6;
                        }
                        __syncwarp();
                    }
                }
    }
    // fixed-tree warp reduction of the six sums
    for (int d = 0; d < 6; ++d) {
        double v = accd[d];
        for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(0xffffffffu, v, o);
        if (lane == 0) A.out[(size_t)t * 6 + d] = v;
    }
}

template <typename T>
bool devAlloc(T*& p, size_t count, size_t& have)
{
    if (count <= have && p) return true;
    if (p) cudaFree(p);
    p = nullptr;
    have = 0;
    if (cudaMalloc(&p, sizeof(T) * std::max<size_t>(count, 1)) != cudaSuccess) return false;
    have = count;
    return true;
}

class QmGpuPbcRecipCuda final : public qmpbc::QMGpuPbcRecip {
public:
    ~QmGpuPbcRecipCuda() override
    {
        if (m_timing)
            std::fprintf(stderr, "QM periodic GPU timing: upload %.1f, field GEMM %.1f, Fourier kernels %.1f, phase GEMM %.1f, phase kernels %.1f ms; real3c %.1f ms, %.3g tasks\n",
                         m_phase_ms[0], m_phase_ms[1], m_phase_ms[2], m_phase_ms[4], m_phase_ms[3], m_real_ms, m_real_tasks);
        if (m_stream) cudaStreamSynchronize(m_stream);
        for (void* p : { (void*)m_ra, (void*)m_rnA, (void*)m_Z, (void*)m_Gv, (void*)m_wt, (void*)m_Ga, (void*)m_Fp, (void*)m_rp,
                         (void*)m_R, (void*)m_part, (void*)m_gb6, (void*)m_faux, (void*)m_fnuc, (void*)m_bint, (void*)m_dist,
                         (void*)m_h, (void*)m_aux, (void*)m_aux_d, (void*)m_aux_h, (void*)m_boys, (void*)m_sp, (void*)m_rout,
                         (void*)m_task })
            if (p) cudaFree(p);
        if (m_h_stage) cudaFreeHost(m_h_stage);
        if (m_blas) cublasDestroy(m_blas);
        if (m_stream) cudaStreamDestroy(m_stream);
    }

    bool init(const qmpbc::GpuPbcRecipSetup& s, int device, std::string& why)
    {
        m_device = device;
        m_nac = s.nac;
        m_ng = s.ng;
        m_natoms = s.natoms;
        m_max_rows = s.max_rows;
        if (s.max_l > kMaxLFT) {
            why = "periodic GPU gradient: orbital shells above d (distribution L " + std::to_string(s.max_l) + " > " + std::to_string(kMaxLFT) + ")";
            return false;
        }
        if (!uploadTuv(why)) return false;
        if (cudaStreamCreateWithFlags(&m_stream, cudaStreamNonBlocking) != cudaSuccess || cublasCreate(&m_blas) != CUBLAS_STATUS_SUCCESS
            || cublasSetStream(m_blas, m_stream) != CUBLAS_STATUS_SUCCESS) {
            why = "periodic GPU gradient: stream/cuBLAS creation failed";
            return false;
        }
        m_emu = qmgpu_emu::decideEmulation(s.emulation, device, m_blas, m_emu_note);
        if (m_emu && !qmgpu_emu::setEmulation(m_blas)) m_emu = false;
        // memory plan: resident ra' and rnA, per job Ga' (max_rows) and three chunk buffers; chunk width gc halved
        // until the plan plus a reserve for the emulation workspace fits the free memory
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
            why = "periodic GPU gradient: cudaMemGetInfo failed";
            return false;
        }
        double free_mb = free_b / 1e6;
        if (s.max_device_mb > 0.0) free_mb = std::min(free_mb, s.max_device_mb);
        const double lra = (double)(m_nac + 1);
        const double fixed_mb = 8.0 * (lra * 2.0 * m_ng + (double)m_natoms * 2.0 * m_ng + 4.0 * m_ng + m_natoms + lra * m_max_rows) / 1e6;
        const double reserve_mb = 512.0;
        m_gc = 1024;
        auto chunk_mb = [&](int gc) { return 8.0 * (2.0 * 2.0 * gc * m_max_rows + lra * 2.0 * gc) / 1e6; };
        while (m_gc > 64 && fixed_mb + chunk_mb(m_gc) + reserve_mb > free_mb) m_gc /= 2;
        m_gc = std::min(m_gc, std::max(1, m_ng));
        if (fixed_mb + chunk_mb(m_gc) + reserve_mb > free_mb) {
            char b[320];
            std::snprintf(b, sizeof b, "periodic GPU gradient needs %.0f MB device memory (ra %d x %d, %d rows, chunk %d), %.0f MB free",
                          fixed_mb + chunk_mb(m_gc) + reserve_mb, m_nac, 2 * m_ng, m_max_rows, m_gc, free_mb);
            why = b;
            return false;
        }
        m_plan_mb = fixed_mb + chunk_mb(m_gc);
        // interleaved ra' with -rn as row nac; rnA interleaved (host tables are row-major, curcuma's Matrix)
        std::vector<double> rai((size_t)(m_nac + 1) * 2 * m_ng), rni((size_t)m_natoms * 2 * m_ng);
        const size_t w = (size_t)2 * m_ng;
        for (int g = 0; g < m_ng; ++g) {
            for (int P = 0; P < m_nac; ++P) {
                rai[(size_t)(2 * g) * (m_nac + 1) + P] = s.ra[(size_t)P * w + g];
                rai[(size_t)(2 * g + 1) * (m_nac + 1) + P] = s.ra[(size_t)P * w + m_ng + g];
            }
            rai[(size_t)(2 * g) * (m_nac + 1) + m_nac] = -s.rn[g];
            rai[(size_t)(2 * g + 1) * (m_nac + 1) + m_nac] = -s.rn[m_ng + g];
            for (int C = 0; C < m_natoms; ++C) {
                rni[(size_t)(2 * g) * m_natoms + C] = s.rnA[(size_t)C * w + g];
                rni[(size_t)(2 * g + 1) * m_natoms + C] = s.rnA[(size_t)C * w + m_ng + g];
            }
        }
        size_t h0 = 0, h1 = 0, h2 = 0, h3 = 0, h4 = 0;
        if (!devAlloc(m_ra, rai.size(), h0) || !devAlloc(m_rnA, rni.size(), h1) || !devAlloc(m_Z, (size_t)m_natoms, h2)
            || !devAlloc(m_Gv, (size_t)3 * m_ng, h3) || !devAlloc(m_wt, (size_t)m_ng, h4)
            || !devAlloc(m_Ga, (size_t)m_max_rows * (m_nac + 1), m_Ga_n) || !devAlloc(m_Fp, (size_t)2 * m_gc * m_max_rows, m_Fp_n)
            || !devAlloc(m_rp, (size_t)2 * m_gc * m_max_rows, m_rp_n) || !devAlloc(m_R, (size_t)(m_nac + 1) * 2 * m_gc, m_R_n)
            || !devAlloc(m_faux, (size_t)3 * m_nac, m_faux_n) || !devAlloc(m_fnuc, (size_t)3 * m_natoms, m_fnuc_n)) {
            why = "periodic GPU gradient: device allocation failed";
            return false;
        }
        if (cudaMemcpy(m_ra, rai.data(), sizeof(double) * rai.size(), cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_rnA, rni.data(), sizeof(double) * rni.size(), cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_Z, s.Z, sizeof(double) * m_natoms, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_Gv, s.Gv, sizeof(double) * 3 * m_ng, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_wt, s.wt, sizeof(double) * m_ng, cudaMemcpyHostToDevice) != cudaSuccess) {
            why = "periodic GPU gradient: table upload failed";
            return false;
        }
        // real-space part: aux shells, their primitive distributions, Boys table, shared-memory slot per thread
        m_nash = s.nash;
        if (m_nash > 0) {
            int lmax_aux = 0;
            for (int c = 0; c < m_nash; ++c) lmax_aux = std::max(lmax_aux, s.aux[c].L);
            const int lmax = s.max_l + lmax_aux;
            if (lmax > kMaxLReal || lmax > kBoysNTAB - kBoysNTaylor + 1) {
                why = "periodic GPU gradient: real-space L " + std::to_string(lmax) + " above " + std::to_string(kMaxLReal);
                return false;
            }
            auto nh = [](int L) { return (L + 1) * (L + 2) * (L + 3) / 6; };
            m_nR = nh(lmax);
            m_nM = nh(s.max_l) * nh(lmax_aux);
            m_nU = nh(lmax_aux) * kMaxRowsBlock;
            m_slot = m_nR + m_nM + m_nU + nh(s.max_l) * kMaxRowsBlock;  // R, M, U, V per warp
            const size_t shbytes = sizeof(double) * (size_t)m_slot * (kRealThreads / 32);
            if (cudaFuncSetAttribute(real3c, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)shbytes) != cudaSuccess) {
                cudaGetLastError();
                why = "periodic GPU gradient: real-space kernel needs " + std::to_string(shbytes / 1024) + " KB shared memory";
                return false;
            }
            const std::vector<double> boys = boysTableHost();
            size_t a0 = 0, a1 = 0, a2 = 0, a3 = 0;
            if (!devAlloc(m_aux, (size_t)m_nash, a0) || !devAlloc(m_aux_d, (size_t)std::max(1, s.naux_d), a1)
                || !devAlloc(m_aux_h, (size_t)std::max<long long>(1, s.aux_nh), a2) || !devAlloc(m_boys, boys.size(), a3)
                || cudaMemcpy(m_aux, s.aux, sizeof(qmpbc::GpuPbcAuxShell) * m_nash, cudaMemcpyHostToDevice) != cudaSuccess
                || cudaMemcpy(m_aux_d, s.aux_d, sizeof(qmpbc::GpuPbcDist) * s.naux_d, cudaMemcpyHostToDevice) != cudaSuccess
                || cudaMemcpy(m_aux_h, s.aux_h, sizeof(double) * s.aux_nh, cudaMemcpyHostToDevice) != cudaSuccess
                || cudaMemcpy(m_boys, boys.data(), sizeof(double) * boys.size(), cudaMemcpyHostToDevice) != cudaSuccess) {
                why = "periodic GPU gradient: aux table upload failed";
                return false;
            }
            for (int k = 0; k < 3; ++k) m_cell[k] = s.cell[k];
            m_omega = s.omega;
            m_lnp = s.lnp;
        }
        char b[256];
        std::snprintf(b, sizeof b, "%s GEMMs, %d reciprocal vectors per chunk, device plan %.0f MB%s", m_emu_note.c_str(), m_gc, m_plan_mb,
                      m_nash > 0 ? ", real-space 3-centre derivatives on the device" : "");
        m_note = b;
        return true;
    }

    std::string note() const override { return m_note; }
    double deviceMs() const override { return m_ms; }

    bool run(const qmpbc::GpuPbcShellJob& j, std::string& why) override
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = runLocked(j, why);
        m_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!ok) cudaGetLastError();
        return ok;
    }

private:
    bool runLocked(const qmpbc::GpuPbcShellJob& j, std::string& why)
    {
        if (m_device >= 0 && cudaSetDevice(m_device) != cudaSuccess) {
            why = "periodic GPU gradient: cudaSetDevice failed";
            return false;
        }
        const int m = j.m, nb = j.nb;
        if (m <= 0 || nb <= 0) {
            std::memset(j.faux, 0, sizeof(double) * 3 * m_nac);
            std::memset(j.fnuc, 0, sizeof(double) * 3 * m_natoms);
            if (nb > 0) std::memset(j.gb6, 0, sizeof(double) * 6 * nb);
            if (m_nash > 0 && j.ntask > 0) std::memset(j.gtask, 0, sizeof(double) * 6 * (size_t)j.ntask);
            return true;
        }
        if (m > m_max_rows) {
            why = "periodic GPU gradient: job larger than the planned rows";
            return false;
        }
        for (int b = 0; b < nb; ++b)
            if (j.nA * j.b_nB[b] > kMaxRowsBlock) {
                why = "periodic GPU gradient: pair block larger than d x d";
                return false;
            }
        const int nblk_chunk = (m_gc + kThreads - 1) / kThreads, nchunk = (m_ng + m_gc - 1) / m_gc;
        const int nblk_total = nchunk * nblk_chunk;
        // integer tables: b_row0, b_nB, d_off, dd_off
        std::vector<int> bint((size_t)4 * nb + 2);
        std::memcpy(bint.data(), j.b_row0, sizeof(int) * nb);
        std::memcpy(bint.data() + nb, j.b_nB, sizeof(int) * nb);
        std::memcpy(bint.data() + 2 * nb, j.d_off, sizeof(int) * (nb + 1));
        std::memcpy(bint.data() + 3 * nb + 1, j.dd_off, sizeof(int) * (nb + 1));
        const size_t ndist = (size_t)j.nd + j.ndd;
        if (!devAlloc(m_bint, bint.size(), m_bint_n) || !devAlloc(m_dist, std::max<size_t>(ndist, 1), m_dist_n)
            || !devAlloc(m_h, (size_t)std::max<long long>(j.nh, 1), m_h_n) || !devAlloc(m_part, (size_t)nblk_total * nb * 6, m_part_n)
            || !devAlloc(m_gb6, (size_t)6 * nb, m_gb6_n)) {
            why = "periodic GPU gradient: device allocation failed (job tables)";
            return false;
        }
        const int* d_row0 = m_bint;
        const int* d_nB = m_bint + nb;
        const int* d_doff = m_bint + 2 * nb;
        const int* d_ddoff = m_bint + 3 * nb + 1;
        // GaT = Ga'^T, (nac+1) x m column-major: column r = row r of the row-major host Ga, then dcv(r)
        const size_t pitch = sizeof(double) * (size_t)(m_nac + 1);
        bool ok = cudaMemcpy2DAsync(m_Ga, pitch, j.Ga, sizeof(double) * (size_t)m_nac, sizeof(double) * (size_t)m_nac, (size_t)m,
                                    cudaMemcpyHostToDevice, m_stream) == cudaSuccess
            && cudaMemcpy2DAsync(m_Ga + m_nac, pitch, j.dcv, sizeof(double), sizeof(double), (size_t)m, cudaMemcpyHostToDevice, m_stream)
                == cudaSuccess
            && cudaMemcpyAsync(m_bint, bint.data(), sizeof(int) * bint.size(), cudaMemcpyHostToDevice, m_stream) == cudaSuccess
            && (j.nd == 0 || cudaMemcpyAsync(m_dist, j.d, sizeof(qmpbc::GpuPbcDist) * j.nd, cudaMemcpyHostToDevice, m_stream) == cudaSuccess)
            && (j.ndd == 0
                || cudaMemcpyAsync(m_dist + j.nd, j.dd, sizeof(qmpbc::GpuPbcDist) * j.ndd, cudaMemcpyHostToDevice, m_stream) == cudaSuccess)
            && (j.nh == 0 || cudaMemcpyAsync(m_h, j.h, sizeof(double) * j.nh, cudaMemcpyHostToDevice, m_stream) == cudaSuccess)
            && cudaMemsetAsync(m_faux, 0, sizeof(double) * 3 * m_nac, m_stream) == cudaSuccess
            && cudaMemsetAsync(m_fnuc, 0, sizeof(double) * 3 * m_natoms, m_stream) == cudaSuccess;
        if (!ok) {
            why = "periodic GPU gradient: job upload failed";
            return false;
        }
        const double one = 1.0, zero = 0.0;
        const int lra = m_nac + 1;
        // CURCUMA_QM_PBC_GPU_TIMING: phase walls (upload, field GEMM, Fourier kernels, phase GEMM + kernels); syncs only then
        const bool timing = m_timing;
        auto tmark = std::chrono::steady_clock::now();
        auto mark = [&](int ph) {
            if (!timing) return;
            cudaStreamSynchronize(m_stream);
            const auto t = std::chrono::steady_clock::now();
            m_phase_ms[ph] += std::chrono::duration<double, std::milli>(t - tmark).count();
            tmark = t;
        };
        mark(0);
        for (int c = 0; c < nchunk && ok; ++c) {
            const int g0 = c * m_gc, gcount = std::min(m_gc, m_ng - g0), w2 = 2 * gcount;
            // FpT (2gc x m) = ra'_chunk^T GaT
            ok = cublasDgemm(m_blas, CUBLAS_OP_T, CUBLAS_OP_N, w2, m, lra, &one, m_ra + (size_t)2 * g0 * lra, lra, m_Ga, lra, &zero, m_Fp, w2)
                == CUBLAS_STATUS_SUCCESS;
            if (!ok) {
                why = "periodic GPU gradient: field GEMM failed";
                break;
            }
            mark(1);
            const dim3 grid((gcount + kThreads - 1) / kThreads, nb);
            ftRows<<<grid, kThreads, 0, m_stream>>>(g0, gcount, m_Gv, j.nA, j.nj, d_row0, d_nB, d_doff, m_dist, m_h, m_rp);
            ftDeriv<<<grid, kThreads, 0, m_stream>>>(g0, gcount, c * nblk_chunk, nb, m_Gv, m_wt, j.nA, j.nj, d_row0, d_nB, d_ddoff,
                                                     m_dist + j.nd, m_h, m_Fp, m_part);
            if (const cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
                why = std::string("periodic GPU gradient: Fourier-transform kernels: ") + cudaGetErrorString(e);
                return false;
            }
            if (gcount < m_gc && grid.x < (unsigned)nblk_chunk)  // unused block slots of the last chunk stay zero
                cudaMemsetAsync(m_part + ((size_t)c * nblk_chunk + grid.x) * nb * 6, 0,
                                sizeof(double) * (size_t)(nblk_chunk - grid.x) * nb * 6, m_stream);
            mark(2);
            // R ((nac+1) x 2gc) = GaT rp, rp = rpT^T. Inner dimension m only, so the emulated GEMM is output bound: about twice
            // the time of the field GEMM of the same flops on the RTX 5090 (an NN form with a column-major rp was not faster)
            ok = cublasDgemm(m_blas, CUBLAS_OP_N, CUBLAS_OP_T, lra, w2, m, &one, m_Ga, lra, m_rp, w2, &zero, m_R, lra) == CUBLAS_STATUS_SUCCESS;
            if (!ok) {
                why = "periodic GPU gradient: phase GEMM failed";
                break;
            }
            mark(4);
            phases<<<(m_nac + kThreads - 1) / kThreads, kThreads, 0, m_stream>>>(g0, gcount, m_nac, m_Gv, m_wt, m_R, m_ra, m_faux);
            nucPhases<<<(m_natoms + kThreads - 1) / kThreads, kThreads, 0, m_stream>>>(g0, gcount, m_nac, m_natoms, m_Gv, m_wt, m_R, m_rnA,
                                                                                      m_Z, m_fnuc);
            if (const cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
                why = std::string("periodic GPU gradient: phase kernels: ") + cudaGetErrorString(e);
                return false;
            }
            mark(3);
        }
        if (!ok) return false;
        sumParts<<<(6 * nb + kThreads - 1) / kThreads, kThreads, 0, m_stream>>>(nblk_total, 6 * nb, m_part, m_gb6);
        if (m_nash > 0 && !runReal(j, why)) return false;
        ok = cudaMemcpyAsync(j.gb6, m_gb6, sizeof(double) * 6 * nb, cudaMemcpyDeviceToHost, m_stream) == cudaSuccess
            && cudaMemcpyAsync(j.faux, m_faux, sizeof(double) * 3 * m_nac, cudaMemcpyDeviceToHost, m_stream) == cudaSuccess
            && cudaMemcpyAsync(j.fnuc, m_fnuc, sizeof(double) * 3 * m_natoms, cudaMemcpyDeviceToHost, m_stream) == cudaSuccess
            && cudaStreamSynchronize(m_stream) == cudaSuccess && cudaGetLastError() == cudaSuccess;
        if (!ok) why = "periodic GPU gradient: kernel or download failed";
        return ok;
    }

    /// real-space 3-centre derivatives of the job's screened (pair image, aux shell) tasks (same stream, after the
    /// reciprocal part); gtask (ntask x 6) is summed by the caller
    bool runReal(const qmpbc::GpuPbcShellJob& j, std::string& why)
    {
        if (j.ntask <= 0) return true;
        if (!devAlloc(m_sp, (size_t)j.nsp, m_sp_n) || !devAlloc(m_task, (size_t)2 * j.ntask, m_task_n)
            || !devAlloc(m_rout, (size_t)6 * j.ntask, m_rout_n)
            || cudaMemcpyAsync(m_sp, j.sp, sizeof(qmpbc::GpuPbcPairImage) * j.nsp, cudaMemcpyHostToDevice, m_stream) != cudaSuccess
            || cudaMemcpyAsync(m_task, j.task, sizeof(int) * 2 * (size_t)j.ntask, cudaMemcpyHostToDevice, m_stream) != cudaSuccess) {
            why = "periodic GPU gradient: real-space allocation/upload failed";
            return false;
        }
        RealArgs A;
        A.ntask = j.ntask;
        A.nA = j.nA;
        A.nj = j.nj;
        A.lra = m_nac + 1;
        A.slot = m_slot;
        A.nR = m_nR;
        A.nM = m_nM;
        A.nU = m_nU;
        A.task = m_task;
        A.sp = m_sp;
        A.aux = m_aux;
        A.aux_d = m_aux_d;
        A.aux_h = m_aux_h;
        A.dd = m_dist + j.nd;
        A.hpool = m_h;
        A.b_row0 = m_bint;
        A.b_nB = m_bint + j.nb;
        A.GaT = m_Ga;
        A.boys = m_boys;
        for (int k = 0; k < 3; ++k) A.cell[k] = m_cell[k];
        A.omega = m_omega;
        A.lnp = m_lnp;
        A.out = m_rout;
        constexpr int kWarps = kRealThreads / 32;
        const unsigned nblk = (unsigned)((j.ntask + kWarps - 1) / kWarps);
        cudaEvent_t e0 = nullptr, e1 = nullptr;
        const bool timing = m_timing;
        if (timing) {
            cudaEventCreate(&e0);
            cudaEventCreate(&e1);
            cudaEventRecord(e0, m_stream);
        }
        real3c<<<nblk, kRealThreads, sizeof(double) * (size_t)m_slot * kWarps, m_stream>>>(A);
        if (timing) {
            cudaEventRecord(e1, m_stream);
            cudaEventSynchronize(e1);
            float ms = 0.0f;
            cudaEventElapsedTime(&ms, e0, e1);
            m_real_ms += ms;
            m_real_tasks += (double)j.ntask;
            cudaEventDestroy(e0);
            cudaEventDestroy(e1);
        }
        if (const cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
            why = std::string("periodic GPU gradient: real-space kernel: ") + cudaGetErrorString(e);
            return false;
        }
        if (cudaMemcpyAsync(j.gtask, m_rout, sizeof(double) * 6 * (size_t)j.ntask, cudaMemcpyDeviceToHost, m_stream) != cudaSuccess) {
            why = "periodic GPU gradient: real-space download failed";
            return false;
        }
        return true;
    }

    std::mutex m_mutex;
    int m_nash = 0, m_slot = 0, m_nR = 0, m_nM = 0, m_nU = 0;
    double m_real_ms = 0.0, m_real_tasks = 0.0;  // CURCUMA_QM_PBC_GPU_TIMING
    bool m_timing = std::getenv("CURCUMA_QM_PBC_GPU_TIMING") != nullptr;
    double m_phase_ms[5] = { 0, 0, 0, 0, 0 };
    double m_cell[3] = { 0, 0, 0 }, m_omega = 0.0, m_lnp = 0.0;
    qmpbc::GpuPbcAuxShell* m_aux = nullptr;
    qmpbc::GpuPbcDist* m_aux_d = nullptr;
    qmpbc::GpuPbcPairImage* m_sp = nullptr;
    double *m_aux_h = nullptr, *m_boys = nullptr, *m_rout = nullptr;
    int* m_task = nullptr;
    size_t m_sp_n = 0, m_rout_n = 0, m_task_n = 0;
    int m_device = 0, m_nac = 0, m_ng = 0, m_natoms = 0, m_max_rows = 0, m_gc = 1024;
    bool m_emu = false;
    std::string m_emu_note, m_note;
    double m_plan_mb = 0.0, m_ms = 0.0;
    cudaStream_t m_stream = nullptr;
    cublasHandle_t m_blas = nullptr;
    double *m_ra = nullptr, *m_rnA = nullptr, *m_Z = nullptr, *m_Gv = nullptr, *m_wt = nullptr;
    double *m_Ga = nullptr, *m_Fp = nullptr, *m_rp = nullptr, *m_R = nullptr, *m_part = nullptr, *m_gb6 = nullptr;
    double *m_faux = nullptr, *m_fnuc = nullptr, *m_h = nullptr;
    int* m_bint = nullptr;
    qmpbc::GpuPbcDist* m_dist = nullptr;
    double* m_h_stage = nullptr;
    size_t m_Ga_n = 0, m_Fp_n = 0, m_rp_n = 0, m_R_n = 0, m_part_n = 0, m_gb6_n = 0, m_faux_n = 0, m_fnuc_n = 0, m_h_n = 0,
           m_bint_n = 0, m_dist_n = 0;
};

// ---------------------------------------------------------------------------------------------------------------------
// Factorised SCF exchange (qm_gpu_pbc_backend.h, QMGpuPbcExchange). Claude Generated (Dec 2026).
// ---------------------------------------------------------------------------------------------------------------------

/// U (stacked dense B^Q, element (q n + mu, nu) at nu * (nq n) + q n + mu) from the chunk rows Bc (nq x ncol row-major)
__global__ void unpackStack(int nq, int n, long long ncol, const int* __restrict__ ci, const int* __restrict__ cj,
                            const double* __restrict__ Bc, double* __restrict__ U)
{
    const long long c = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const int q = blockIdx.y;
    if (c >= ncol || q >= nq) return;
    const int i = ci[c], j = cj[c];
    const double v = Bc[(size_t)q * ncol + c];
    const size_t ld = (size_t)nq * n;
    U[(size_t)j * ld + (size_t)q * n + i] = v;
    U[(size_t)i * ld + (size_t)q * n + j] = v;
}

class QmGpuPbcExchangeCuda final : public qmpbc::QMGpuPbcExchange {
public:
    ~QmGpuPbcExchangeCuda() override
    {
        for (int k = 0; k < 2; ++k) {
            if (m_s[k]) cudaStreamSynchronize(m_s[k]);
            for (void* p : { (void*)m_Bc[k], (void*)m_U[k], (void*)m_X[k], (void*)m_K[k], (void*)m_jv[k], (void*)m_g[k] })
                if (p) cudaFree(p);
            if (m_blas[k]) cublasDestroy(m_blas[k]);
            if (m_s[k]) cudaStreamDestroy(m_s[k]);
        }
        for (void* p : { (void*)m_ci, (void*)m_cj, (void*)m_L, (void*)m_w, (void*)m_Bres })
            if (p) cudaFree(p);
        if (m_pinned) cudaHostUnregister(const_cast<double*>(m_B));
    }

    bool init(const qmpbc::GpuPbcExchangeSetup& s, int device, std::string& why)
    {
        m_device = device;
        m_n = s.n;
        m_naux = s.naux;
        m_ncol = s.ncol;
        m_B = s.B;
        for (int k = 0; k < 2; ++k)
            if (cudaStreamCreateWithFlags(&m_s[k], cudaStreamNonBlocking) != cudaSuccess || cublasCreate(&m_blas[k]) != CUBLAS_STATUS_SUCCESS
                || cublasSetStream(m_blas[k], m_s[k]) != CUBLAS_STATUS_SUCCESS) {
                why = "periodic GPU exchange: stream/cuBLAS creation failed";
                return false;
            }
        m_emu = qmgpu_emu::decideEmulation(s.emulation, device, m_blas[0], m_emu_note);
        for (int k = 0; k < 2 && m_emu; ++k)
            if (!qmgpu_emu::setEmulation(m_blas[k])) m_emu = false;
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
            why = "periodic GPU exchange: cudaMemGetInfo failed";
            return false;
        }
        double free_mb = free_b / 1e6;
        if (s.max_device_mb > 0.0) free_mb = std::min(free_mb, s.max_device_mb);
        // per stream: chunk rows (nq x ncol), stacked dense blocks (nq n^2), X (nq n x r_max), K (n^2); r_max = n
        const double n2 = (double)m_n * m_n;
        const double fixed_mb = 8.0 * (4.0 * m_ncol + n2) / 1e6;  // column maps (2 ints), L, w and two jv
        auto per_q_mb = [&]() { return 8.0 * ((double)m_ncol + n2 + (double)m_n * m_n) / 1e6; };
        const double reserve_mb = 512.0;
        m_nq = 64;
        while (m_nq > 1 && fixed_mb + 2.0 * (m_nq * per_q_mb() + 8.0 * n2 / 1e6) + reserve_mb > free_mb) m_nq /= 2;
        if (fixed_mb + 2.0 * (m_nq * per_q_mb() + 8.0 * n2 / 1e6) + reserve_mb > free_mb) {
            char b[256];
            std::snprintf(b, sizeof b, "periodic GPU exchange needs %.0f MB device memory (n %d, %lld columns), %.0f MB free",
                          fixed_mb + 2.0 * (per_q_mb() + 8.0 * n2 / 1e6) + reserve_mb, m_n, m_ncol, free_mb);
            why = b;
            return false;
        }
        m_plan_mb = fixed_mb + 2.0 * (m_nq * per_q_mb() + 8.0 * n2 / 1e6);
        for (int k = 0; k < 2; ++k)
            if (cudaMalloc(&m_Bc[k], sizeof(double) * (size_t)m_nq * m_ncol) != cudaSuccess
                || cudaMalloc(&m_U[k], sizeof(double) * (size_t)m_nq * m_n * m_n) != cudaSuccess
                || cudaMalloc(&m_X[k], sizeof(double) * (size_t)m_nq * m_n * m_n) != cudaSuccess
                || cudaMalloc(&m_K[k], sizeof(double) * (size_t)m_n * m_n) != cudaSuccess
                || cudaMalloc(&m_jv[k], sizeof(double) * (size_t)m_ncol) != cudaSuccess || cudaMalloc(&m_g[k], sizeof(double) * (size_t)m_nq) != cudaSuccess) {
                why = "periodic GPU exchange: device allocation failed";
                return false;
            }
        if (cudaMalloc(&m_ci, sizeof(int) * (size_t)m_ncol) != cudaSuccess || cudaMalloc(&m_cj, sizeof(int) * (size_t)m_ncol) != cudaSuccess
            || cudaMalloc(&m_L, sizeof(double) * (size_t)m_n * m_n) != cudaSuccess
            || cudaMalloc(&m_w, sizeof(double) * (size_t)m_ncol) != cudaSuccess
            || cudaMemcpy(m_ci, s.col_i, sizeof(int) * (size_t)m_ncol, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_cj, s.col_j, sizeof(int) * (size_t)m_ncol, cudaMemcpyHostToDevice) != cudaSuccess) {
            why = "periodic GPU exchange: column map upload failed";
            return false;
        }
        // the tensor resident on the device when it fits beside the plan (no transfer per build); otherwise the host tensor
        // is pinned for asynchronous chunk uploads (pageable copies when that is refused)
        const size_t bbytes = sizeof(double) * (size_t)m_naux * m_ncol;
        size_t free2 = 0, total2 = 0;
        cudaMemGetInfo(&free2, &total2);
        double free2_mb = free2 / 1e6;
        if (s.max_device_mb > 0.0) free2_mb = std::min(free2_mb, s.max_device_mb - m_plan_mb);
        if (bbytes / 1e6 + reserve_mb < free2_mb && cudaMalloc(&m_Bres, bbytes) == cudaSuccess) {
            if (cudaMemcpy(m_Bres, m_B, bbytes, cudaMemcpyHostToDevice) != cudaSuccess) {
                why = "periodic GPU exchange: tensor upload failed";
                return false;
            }
            m_plan_mb += bbytes / 1e6;
            for (int k = 0; k < 2; ++k) {  // the chunk buffers are not needed
                cudaFree(m_Bc[k]);
                m_Bc[k] = nullptr;
                m_plan_mb -= 8.0 * m_nq * (double)m_ncol / 1e6;
            }
        } else {
            cudaGetLastError();
            m_Bres = nullptr;
            m_pinned = cudaHostRegister(const_cast<double*>(m_B), bbytes, cudaHostRegisterReadOnly) == cudaSuccess;
            if (!m_pinned) {
                cudaGetLastError();
                m_pinned = cudaHostRegister(const_cast<double*>(m_B), bbytes, cudaHostRegisterDefault) == cudaSuccess;
                if (!m_pinned) cudaGetLastError();
            }
        }
        char b[256];
        std::snprintf(b, sizeof b, "%s GEMMs, %d aux functions per chunk, tensor %s, device plan %.0f MB", m_emu_note.c_str(), m_nq,
                      m_Bres ? "resident" : m_pinned ? "streamed (pinned)" : "streamed (pageable)", m_plan_mb);
        m_note = b;
        return true;
    }

    std::string note() const override { return m_note; }

    bool build(const double* w, const double* L, int r, double* jv, double* K, std::string& why) override
    {
        if (m_device >= 0 && cudaSetDevice(m_device) != cudaSuccess) {
            why = "periodic GPU exchange: cudaSetDevice failed";
            return false;
        }
        const int n = m_n;
        const size_t n2 = (size_t)n * n;
        if (r > n) {
            why = "periodic GPU exchange: rank above n";
            return false;
        }
        // L row-major n x r = column-major r x n (L^T, ld r)
        bool ok = (r == 0 || cudaMemcpy(m_L, L, sizeof(double) * (size_t)n * r, cudaMemcpyHostToDevice) == cudaSuccess)
            && cudaMemcpy(m_w, w, sizeof(double) * (size_t)m_ncol, cudaMemcpyHostToDevice) == cudaSuccess;
        for (int k = 0; k < 2 && ok; ++k)
            ok = cudaMemsetAsync(m_K[k], 0, sizeof(double) * n2, m_s[k]) == cudaSuccess
                && cudaMemsetAsync(m_jv[k], 0, sizeof(double) * (size_t)m_ncol, m_s[k]) == cudaSuccess;
        const double one = 1.0, zero = 0.0;
        const int nchunk = (m_naux + m_nq - 1) / m_nq;
        for (int c = 0; c < nchunk && ok; ++c) {
            const int k = c & 1, q0 = c * m_nq, nq = std::min(m_nq, m_naux - q0);
            cudaStream_t s = m_s[k];
            const double* Bk = m_Bres ? m_Bres + (size_t)q0 * m_ncol : m_Bc[k];
            const int ldu = nq * n;
            ok = (m_Bres
                  || cudaMemcpyAsync(m_Bc[k], m_B + (size_t)q0 * m_ncol, sizeof(double) * (size_t)nq * m_ncol, cudaMemcpyHostToDevice, s)
                      == cudaSuccess)
                && cudaMemsetAsync(m_U[k], 0, sizeof(double) * (size_t)nq * n2, s) == cudaSuccess;
            if (!ok) break;
            {  // Coulomb GEMVs and X = U L in native FP64 (qmgpu_emu::NativeScope)
                qmgpu_emu::NativeScope native(m_blas[k], m_emu);
                // Coulomb: g = B_c w, jv += B_c^T g (B_c row-major nq x ncol = column-major ncol x nq; native FP64 GEMV)
                ok = cublasDgemv(m_blas[k], CUBLAS_OP_T, (int)m_ncol, nq, &one, Bk, (int)m_ncol, m_w, 1, &zero, m_g[k], 1) == CUBLAS_STATUS_SUCCESS
                    && cublasDgemv(m_blas[k], CUBLAS_OP_N, (int)m_ncol, nq, &one, Bk, (int)m_ncol, m_g[k], 1, &one, m_jv[k], 1)
                        == CUBLAS_STATUS_SUCCESS;
                if (!ok || r == 0) continue;
                const dim3 grid((unsigned)((m_ncol + 255) / 256), nq);
                unpackStack<<<grid, 256, 0, s>>>(nq, n, m_ncol, m_ci, m_cj, Bk, m_U[k]);
                if (cudaGetLastError() != cudaSuccess) {
                    ok = false;
                    break;
                }
                // X (nq n x r) = U L
                ok = cublasDgemm(m_blas[k], CUBLAS_OP_N, CUBLAS_OP_T, ldu, r, n, &one, m_U[k], ldu, m_L, r, &zero, m_X[k], ldu) == CUBLAS_STATUS_SUCCESS;
            }
            // Y = X as n x (nq r) (ld n);  K += Y Y^T (emulated when m_emu)
            ok = ok
                && cublasDgemm(m_blas[k], CUBLAS_OP_N, CUBLAS_OP_T, n, n, nq * r, &one, m_X[k], n, m_X[k], n, &one, m_K[k], n)
                    == CUBLAS_STATUS_SUCCESS;
        }
        std::vector<double> K1(n2), j1((size_t)m_ncol);
        ok = ok && cudaMemcpyAsync(K, m_K[0], sizeof(double) * n2, cudaMemcpyDeviceToHost, m_s[0]) == cudaSuccess
            && cudaMemcpyAsync(K1.data(), m_K[1], sizeof(double) * n2, cudaMemcpyDeviceToHost, m_s[1]) == cudaSuccess
            && cudaMemcpyAsync(jv, m_jv[0], sizeof(double) * (size_t)m_ncol, cudaMemcpyDeviceToHost, m_s[0]) == cudaSuccess
            && cudaMemcpyAsync(j1.data(), m_jv[1], sizeof(double) * (size_t)m_ncol, cudaMemcpyDeviceToHost, m_s[1]) == cudaSuccess
            && cudaStreamSynchronize(m_s[0]) == cudaSuccess && cudaStreamSynchronize(m_s[1]) == cudaSuccess
            && cudaGetLastError() == cudaSuccess;
        if (!ok) {
            cudaGetLastError();
            why = "periodic GPU exchange: device build failed";
            return false;
        }
        for (size_t i = 0; i < n2; ++i) K[i] += K1[i];  // fixed order: even chunks + odd chunks
        for (long long i = 0; i < m_ncol; ++i) jv[i] += j1[i];
        return true;
    }

private:
    int m_device = 0, m_n = 0, m_naux = 0, m_nq = 64;
    long long m_ncol = 0;
    const double* m_B = nullptr;
    bool m_emu = false, m_pinned = false;
    std::string m_emu_note, m_note;
    double m_plan_mb = 0.0;
    cudaStream_t m_s[2] = { nullptr, nullptr };
    cublasHandle_t m_blas[2] = { nullptr, nullptr };
    double *m_Bc[2] = { nullptr, nullptr }, *m_U[2] = { nullptr, nullptr }, *m_X[2] = { nullptr, nullptr }, *m_K[2] = { nullptr, nullptr };
    int *m_ci = nullptr, *m_cj = nullptr;
    double *m_L = nullptr, *m_w = nullptr, *m_Bres = nullptr;  // m_Bres: the tensor resident on the device when it fits
    double *m_jv[2] = { nullptr, nullptr }, *m_g[2] = { nullptr, nullptr };
};

// ---------------------------------------------------------------------------------------------------------------------
// Fit of the packed setup batches (qm_gpu_pbc_backend.h, QMGpuPbcFit). Claude Generated (Dec 2026).
//   Bt (ncol x nkept, column-major = host row-major nkept x ncol) = RP^T A_rec^T + J3^T fit^T - s (g0 f0)^T
// Host row-major arrays read as column-major transposes: RP (ng2 x ld) -> RP^T (ld x ng2), A_rec (nkept x ng2) ->
// A_rec^T (ng2 x nkept), J3 (naux x ld) -> J3^T, fit (nkept x naux) -> fit^T.
// ---------------------------------------------------------------------------------------------------------------------
class QmGpuPbcFitCuda final : public qmpbc::QMGpuPbcFit {
public:
    ~QmGpuPbcFitCuda() override
    {
        if (m_stream) cudaStreamSynchronize(m_stream);
        for (void* p : { (void*)m_A, (void*)m_F, (void*)m_f0, (void*)m_RP, (void*)m_J3, (void*)m_s, (void*)m_Bt })
            if (p) cudaFree(p);
        if (m_blas) cublasDestroy(m_blas);
        if (m_stream) cudaStreamDestroy(m_stream);
    }

    bool init(const qmpbc::GpuPbcFitSetup& s, int device, std::string& why)
    {
        m_device = device;
        m_nkept = s.nkept;
        m_naux = s.naux;
        m_ng2 = s.ng2;
        m_max = s.max_cols;
        if (cudaStreamCreateWithFlags(&m_stream, cudaStreamNonBlocking) != cudaSuccess || cublasCreate(&m_blas) != CUBLAS_STATUS_SUCCESS
            || cublasSetStream(m_blas, m_stream) != CUBLAS_STATUS_SUCCESS) {
            why = "periodic GPU setup: stream/cuBLAS creation failed";
            return false;
        }
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
            why = "periodic GPU setup: cudaMemGetInfo failed";
            return false;
        }
        double free_mb = free_b / 1e6;
        if (s.max_device_mb > 0.0) free_mb = std::min(free_mb, s.max_device_mb);
        m_plan_mb = 8.0 * ((double)m_nkept * m_ng2 + (double)m_nkept * m_naux + m_nkept + (double)m_max * (m_ng2 + m_naux + 1 + m_nkept)) / 1e6;
        if (m_plan_mb + 512.0 > free_mb) {
            char b[256];
            std::snprintf(b, sizeof b, "periodic GPU setup needs %.0f MB device memory, %.0f MB free", m_plan_mb + 512.0, free_mb);
            why = b;
            return false;
        }
        if (cudaMalloc(&m_A, sizeof(double) * (size_t)m_nkept * m_ng2) != cudaSuccess
            || cudaMalloc(&m_F, sizeof(double) * (size_t)m_nkept * m_naux) != cudaSuccess || cudaMalloc(&m_f0, sizeof(double) * m_nkept) != cudaSuccess
            || cudaMalloc(&m_RP, sizeof(double) * (size_t)m_max * m_ng2) != cudaSuccess
            || cudaMalloc(&m_J3, sizeof(double) * (size_t)m_max * m_naux) != cudaSuccess || cudaMalloc(&m_s, sizeof(double) * m_max) != cudaSuccess
            || cudaMalloc(&m_Bt, sizeof(double) * (size_t)m_max * m_nkept) != cudaSuccess) {
            why = "periodic GPU setup: device allocation failed";
            return false;
        }
        if (cudaMemcpy(m_A, s.Arec, sizeof(double) * (size_t)m_nkept * m_ng2, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_F, s.fit, sizeof(double) * (size_t)m_nkept * m_naux, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_f0, s.f0, sizeof(double) * m_nkept, cudaMemcpyHostToDevice) != cudaSuccess) {
            why = "periodic GPU setup: table upload failed";
            return false;
        }
        char b[256];
        // native FP64 for every call, whatever -qm.gpu_pbc_emulation says: emulated these GEMMs were slower (Dec 2026)
        std::snprintf(b, sizeof b, "native FP64 GEMMs, batches of %d columns, device plan %.0f MB", m_max, m_plan_mb);
        m_note = b;
        return true;
    }

    std::string note() const override { return m_note; }
    double deviceMs() const override { return m_ms; }

    bool flush(const double* RP, const double* J3, int ld, const double* s, int ncol, double* Bt, std::string& why) override
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        const auto t0 = std::chrono::steady_clock::now();
        bool ok = ncol > 0 && ncol <= m_max && ld <= m_max && (m_device < 0 || cudaSetDevice(m_device) == cudaSuccess);
        const double one = 1.0, mone = -1.0, zero = 0.0;
        // only the first ncol columns of the ld-wide host rows: 2D copies
        ok = ok
            && cudaMemcpy2DAsync(m_RP, sizeof(double) * ncol, RP, sizeof(double) * ld, sizeof(double) * ncol, (size_t)m_ng2,
                                 cudaMemcpyHostToDevice, m_stream) == cudaSuccess
            && cudaMemcpy2DAsync(m_J3, sizeof(double) * ncol, J3, sizeof(double) * ld, sizeof(double) * ncol, (size_t)m_naux,
                                 cudaMemcpyHostToDevice, m_stream) == cudaSuccess
            && cudaMemcpyAsync(m_s, s, sizeof(double) * ncol, cudaMemcpyHostToDevice, m_stream) == cudaSuccess
            && cublasDgemm(m_blas, CUBLAS_OP_N, CUBLAS_OP_N, ncol, m_nkept, m_ng2, &one, m_RP, ncol, m_A, m_ng2, &zero, m_Bt, ncol)
                == CUBLAS_STATUS_SUCCESS
            && cublasDgemm(m_blas, CUBLAS_OP_N, CUBLAS_OP_N, ncol, m_nkept, m_naux, &one, m_J3, ncol, m_F, m_naux, &one, m_Bt, ncol)
                == CUBLAS_STATUS_SUCCESS
            && cublasDger(m_blas, ncol, m_nkept, &mone, m_s, 1, m_f0, 1, m_Bt, ncol) == CUBLAS_STATUS_SUCCESS
            && cudaMemcpyAsync(Bt, m_Bt, sizeof(double) * (size_t)ncol * m_nkept, cudaMemcpyDeviceToHost, m_stream) == cudaSuccess
            && cudaStreamSynchronize(m_stream) == cudaSuccess && cudaGetLastError() == cudaSuccess;
        if (!ok) {
            cudaGetLastError();
            why = "periodic GPU setup: batch fit failed";
        }
        m_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return ok;
    }

private:
    std::mutex m_mutex;
    int m_device = 0, m_nkept = 0, m_naux = 0, m_ng2 = 0, m_max = 0;
    std::string m_note;
    double m_plan_mb = 0.0, m_ms = 0.0;
    cudaStream_t m_stream = nullptr;
    cublasHandle_t m_blas = nullptr;
    double *m_A = nullptr, *m_F = nullptr, *m_f0 = nullptr, *m_RP = nullptr, *m_J3 = nullptr, *m_s = nullptr, *m_Bt = nullptr;
};

// ---------------------------------------------------------------------------------------------------------------------
// Densities of the factorised gradient (qm_gpu_pbc_backend.h, GpuPbcDensityJob). Claude Generated (Dec 2026).
// ---------------------------------------------------------------------------------------------------------------------

/// Wc[q * wcols + woff + i r + k] = sx W_all(i, k nq + q)   (W_all: r x (nq r), column-major, ld r)
__global__ void gatherW(int nq, int r, int wcols, int woff, double sx, const double* __restrict__ W, double* __restrict__ Wc)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nq * r * r) return;
    const int q = e / (r * r), rem = e % (r * r), i = rem / r, k = rem % r;
    Wc[(size_t)q * wcols + woff + (size_t)i * r + k] = sx * W[(size_t)(k * nq + q) * r + i];
}

/// Zc[q * ncol + c] = X(q n + i, j), (i, j) = column c   (X: (nq n) x n column-major)
__global__ void gatherZ(int nq, int n, long long ncol, const int* __restrict__ ci, const int* __restrict__ cj, const double* __restrict__ X,
                        double* __restrict__ Zc)
{
    const long long c = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const int q = blockIdx.y;
    if (c >= ncol) return;
    Zc[(size_t)q * ncol + c] = X[(size_t)cj[c] * ((size_t)nq * n) + (size_t)q * n + ci[c]];
}

int densitiesImpl(const qmpbc::GpuPbcDensityJob& J, int device, std::string& why)
{
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) {
        why = "cudaSetDevice failed";
        return 0;
    }
    const int n = J.n, naux = J.naux, nkept = J.nkept;
    const long long ncol = J.ncol;
    const size_t n2 = (size_t)n * n;
    int rmax = 0, wcols = 0;
    for (int f = 0; f < J.nfac; ++f) {
        rmax = std::max(rmax, J.r[f]);
        wcols += J.r[f] * J.r[f];
    }
    cudaStream_t s = nullptr;
    cublasHandle_t h = nullptr;
    std::vector<void*> bufs;
    auto cleanup = [&]() {
        if (s) cudaStreamSynchronize(s);
        for (void* p : bufs)
            if (p) cudaFree(p);
        if (h) cublasDestroy(h);
        if (s) cudaStreamDestroy(s);
    };
    auto alloc = [&](double*& p, size_t count) {
        p = nullptr;
        if (cudaMalloc(&p, sizeof(double) * std::max<size_t>(count, 1)) != cudaSuccess) return false;
        bufs.push_back(p);
        return true;
    };
    if (cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking) != cudaSuccess || cublasCreate(&h) != CUBLAS_STATUS_SUCCESS
        || cublasSetStream(h, s) != CUBLAS_STATUS_SUCCESS) {
        why = "periodic GPU densities: stream/cuBLAS creation failed";
        cleanup();
        return 0;
    }
    std::string note;
    const bool emu = qmgpu_emu::decideEmulation(J.emulation, device, h, note) && qmgpu_emu::setEmulation(h);
    size_t free_b = 0, total_b = 0;
    cudaMemGetInfo(&free_b, &total_b);
    double free_mb = free_b / 1e6;
    if (J.max_device_mb > 0.0) free_mb = std::min(free_mb, J.max_device_mb);
    // phase 1 chunk: w columns of B and of Cfit; phase 2 chunk: nq rows (U, X: nq n^2; Y, Z1: nq n r; packed rows)
    long long w = 4096;
    int nq = 32;
    auto plan = [&]() {
        return 8.0 * ((double)nkept * naux + (double)w * (nkept + naux) + 2.0 * nq * n2 + 2.0 * nq * n * rmax + (double)rmax * nq * rmax
                      + 2.0 * nq * ncol + (double)nq * wcols + 2.0 * n * rmax + nkept + ncol + ncol / 2.0) / 1e6;
    };
    while (nq > 1 && plan() + 512.0 > free_mb) nq /= 2;
    while (w > 256 && plan() + 512.0 > free_mb) w /= 2;
    if (plan() + 512.0 > free_mb) {
        char b[200];
        std::snprintf(b, sizeof b, "periodic GPU densities need %.0f MB device memory, %.0f MB free", plan() + 512.0, free_mb);
        why = b;
        cleanup();
        return 0;
    }
    double *dF, *dB, *dC, *dw, *dg, *dRow, *dU, *dY, *dW, *dZ1, *dX, *dZc, *dWc, *dL[2] = { nullptr, nullptr };
    int *dci = nullptr, *dcj = nullptr;
    bool ok = alloc(dF, (size_t)nkept * naux) && alloc(dB, (size_t)w * nkept) && alloc(dC, (size_t)w * naux) && alloc(dw, (size_t)ncol)
        && alloc(dg, (size_t)nkept) && alloc(dRow, (size_t)nq * ncol) && alloc(dU, (size_t)nq * n2) && alloc(dY, (size_t)nq * n * rmax)
        && alloc(dW, (size_t)rmax * nq * rmax) && alloc(dZ1, (size_t)nq * n * rmax) && alloc(dX, (size_t)nq * n2)
        && alloc(dZc, (size_t)nq * ncol) && alloc(dWc, (size_t)nq * std::max(1, wcols));
    for (int f = 0; f < J.nfac && ok; ++f) ok = alloc(dL[f], (size_t)n * std::max(1, J.r[f]));
    if (ok) {
        ok = cudaMalloc(&dci, sizeof(int) * ncol) == cudaSuccess;
        if (ok) bufs.push_back(dci);
        ok = ok && cudaMalloc(&dcj, sizeof(int) * ncol) == cudaSuccess;
        if (ok) bufs.push_back(dcj);
    }
    if (!ok) {
        why = "periodic GPU densities: device allocation failed";
        cleanup();
        return 0;
    }
    const double one = 1.0, zero = 0.0;
    ok = cudaMemcpy(dF, J.fit, sizeof(double) * (size_t)nkept * naux, cudaMemcpyHostToDevice) == cudaSuccess
        && cudaMemcpy(dw, J.w, sizeof(double) * ncol, cudaMemcpyHostToDevice) == cudaSuccess
        && cudaMemcpy(dci, J.col_i, sizeof(int) * ncol, cudaMemcpyHostToDevice) == cudaSuccess
        && cudaMemcpy(dcj, J.col_j, sizeof(int) * ncol, cudaMemcpyHostToDevice) == cudaSuccess
        && cudaMemsetAsync(dg, 0, sizeof(double) * nkept, s) == cudaSuccess;
    for (int f = 0; f < J.nfac && ok; ++f)  // L row-major n x r = column-major r x n (L^T, ld r)
        ok = J.r[f] == 0 || cudaMemcpy(dL[f], J.L[f], sizeof(double) * (size_t)n * J.r[f], cudaMemcpyHostToDevice) == cudaSuccess;
    // phase 1: Cfit (row-major naux x ncol) column chunks = fit^T B_chunk; g += B_chunk w_chunk
    for (long long c0 = 0; c0 < ncol && ok; c0 += w) {
        const long long wc = std::min(w, ncol - c0);
        ok = cudaMemcpy2DAsync(dB, sizeof(double) * wc, J.B + c0, sizeof(double) * ncol, sizeof(double) * wc, (size_t)nkept,
                               cudaMemcpyHostToDevice, s) == cudaSuccess
            && cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, (int)wc, naux, nkept, &one, dB, (int)wc, dF, naux, &zero, dC, (int)wc) == CUBLAS_STATUS_SUCCESS;
        {
            qmgpu_emu::NativeScope native(h, emu);
            ok = ok && cublasDgemv(h, CUBLAS_OP_T, (int)wc, nkept, &one, dB, (int)wc, dw + c0, 1, &one, dg, 1) == CUBLAS_STATUS_SUCCESS;
        }
        ok = ok
            && cudaMemcpy2DAsync(J.Cfit + c0, sizeof(double) * ncol, dC, sizeof(double) * wc, sizeof(double) * wc, (size_t)naux,
                                 cudaMemcpyDeviceToHost, s) == cudaSuccess;
    }
    ok = ok && cudaMemcpyAsync(J.g, dg, sizeof(double) * nkept, cudaMemcpyDeviceToHost, s) == cudaSuccess && cudaStreamSynchronize(s) == cudaSuccess;
    // phase 2: per chunk of nq aux functions: U = [C^P] (stacked), per factor Y = U L, W = L^T Y', Z1 = L W, X += xs Z1 L^T
    for (int q0 = 0; q0 < naux && ok; q0 += nq) {
        const int nqc = std::min(nq, naux - q0), ldu = nqc * n;
        ok = cudaMemcpyAsync(dRow, J.Cfit + (size_t)q0 * ncol, sizeof(double) * (size_t)nqc * ncol, cudaMemcpyHostToDevice, s) == cudaSuccess
            && cudaMemsetAsync(dU, 0, sizeof(double) * (size_t)nqc * n2, s) == cudaSuccess;
        if (!ok) break;
        unpackStack<<<dim3((unsigned)((ncol + 255) / 256), nqc), 256, 0, s>>>(nqc, n, ncol, dci, dcj, dRow, dU);
        int woff = 0;
        qmgpu_emu::NativeScope native(h, emu);  // the factor products: one small dimension (r)
        for (int f = 0; f < J.nfac && ok; ++f) {
            const int r = J.r[f];
            if (r == 0) continue;
            ok = cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, ldu, r, n, &one, dU, ldu, dL[f], r, &zero, dY, ldu) == CUBLAS_STATUS_SUCCESS
                && cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, r, nqc * r, n, &one, dL[f], r, dY, n, &zero, dW, r) == CUBLAS_STATUS_SUCCESS
                && cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, n, nqc * r, r, &one, dL[f], r, dW, r, &zero, dZ1, n) == CUBLAS_STATUS_SUCCESS
                && cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, ldu, n, r, &J.xs, dZ1, ldu, dL[f], r, woff == 0 ? &zero : &one, dX, ldu)
                    == CUBLAS_STATUS_SUCCESS;
            if (!ok) break;
            gatherW<<<(nqc * r * r + 255) / 256, 256, 0, s>>>(nqc, r, wcols, woff, J.sx, dW, dWc);
            woff += r * r;
        }
        if (!ok) break;
        if (woff == 0) cudaMemsetAsync(dX, 0, sizeof(double) * (size_t)nqc * n2, s);
        gatherZ<<<dim3((unsigned)((ncol + 255) / 256), nqc), 256, 0, s>>>(nqc, n, ncol, dci, dcj, dX, dZc);
        ok = cudaGetLastError() == cudaSuccess
            && cudaMemcpyAsync(J.Zk + (size_t)q0 * ncol, dZc, sizeof(double) * (size_t)nqc * ncol, cudaMemcpyDeviceToHost, s) == cudaSuccess
            && (wcols == 0
                || cudaMemcpyAsync(J.Wm + (size_t)q0 * wcols, dWc, sizeof(double) * (size_t)nqc * wcols, cudaMemcpyDeviceToHost, s) == cudaSuccess)
            && cudaStreamSynchronize(s) == cudaSuccess;
    }
    ok = ok && cudaStreamSynchronize(s) == cudaSuccess && cudaGetLastError() == cudaSuccess;
    if (!ok) {
        cudaGetLastError();
        why = "periodic GPU densities: device computation failed";
    }
    (void)emu;
    cleanup();
    return ok ? 1 : 0;
}

void setWhyPbc(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

} // namespace

// Entry point of the reciprocal-space gradient object (Claude Generated, Dec 2026). nullptr with a reason.
extern "C" void* curcuma_cuda_create_qm_pbc_recip(const qmpbc::GpuPbcRecipSetup* s, int setup_size, int device, char* why, int whylen)
{
    if (!s || setup_size != (int)sizeof(qmpbc::GpuPbcRecipSetup)) {
        setWhyPbc(why, whylen, "periodic GPU setup layout differs from the plugin's");
        return nullptr;
    }
    if (!s->ra || !s->rn || !s->rnA || !s->Z || !s->Gv || !s->wt || s->nac <= 0 || s->ng <= 0 || s->natoms <= 0 || s->max_rows <= 0) {
        setWhyPbc(why, whylen, "periodic GPU gradient: empty tables");
        return nullptr;
    }
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) {
        setWhyPbc(why, whylen, "cudaSetDevice failed");
        return nullptr;
    }
    auto p = new QmGpuPbcRecipCuda();
    std::string err;
    if (!p->init(*s, device, err)) {
        delete p;
        cudaGetLastError();
        setWhyPbc(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmpbc::QMGpuPbcRecip*>(p);
}

// Entry point of the factorised periodic SCF exchange (Claude Generated, Dec 2026). nullptr with a reason.
extern "C" void* curcuma_cuda_create_qm_pbc_exchange(const qmpbc::GpuPbcExchangeSetup* s, int setup_size, int device, char* why, int whylen)
{
    if (!s || setup_size != (int)sizeof(qmpbc::GpuPbcExchangeSetup)) {
        setWhyPbc(why, whylen, "periodic GPU exchange setup layout differs from the plugin's");
        return nullptr;
    }
    if (!s->B || !s->col_i || !s->col_j || s->n <= 0 || s->naux <= 0 || s->ncol <= 0) {
        setWhyPbc(why, whylen, "periodic GPU exchange: empty tensor");
        return nullptr;
    }
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) {
        setWhyPbc(why, whylen, "cudaSetDevice failed");
        return nullptr;
    }
    auto p = new QmGpuPbcExchangeCuda();
    std::string err;
    if (!p->init(*s, device, err)) {
        delete p;
        cudaGetLastError();
        setWhyPbc(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmpbc::QMGpuPbcExchange*>(p);
}

// Entry point of the gradient densities (Claude Generated, Dec 2026). 1 = done, 0 with a reason (outputs undefined).
extern "C" int curcuma_cuda_qm_pbc_densities(const qmpbc::GpuPbcDensityJob* j, int job_size, int device, char* why, int whylen)
{
    if (!j || job_size != (int)sizeof(qmpbc::GpuPbcDensityJob)) {
        setWhyPbc(why, whylen, "periodic GPU density job layout differs from the plugin's");
        return 0;
    }
    if (!j->B || !j->fit || !j->w || !j->col_i || !j->col_j || !j->g || !j->Cfit || !j->Zk || j->n <= 0 || j->naux <= 0 || j->nkept <= 0
        || j->ncol <= 0 || j->nfac < 1 || j->nfac > 2) {
        setWhyPbc(why, whylen, "periodic GPU densities: incomplete job");
        return 0;
    }
    std::string err;
    const int ok = densitiesImpl(*j, device, err);
    if (!ok) setWhyPbc(why, whylen, err);
    return ok;
}

// Entry point of the packed-setup batch fit (Claude Generated, Dec 2026). nullptr with a reason.
extern "C" void* curcuma_cuda_create_qm_pbc_fit(const qmpbc::GpuPbcFitSetup* s, int setup_size, int device, char* why, int whylen)
{
    if (!s || setup_size != (int)sizeof(qmpbc::GpuPbcFitSetup)) {
        setWhyPbc(why, whylen, "periodic GPU setup layout differs from the plugin's");
        return nullptr;
    }
    if (!s->Arec || !s->fit || !s->f0 || s->nkept <= 0 || s->naux <= 0 || s->ng2 <= 0 || s->max_cols <= 0) {
        setWhyPbc(why, whylen, "periodic GPU setup: empty tables");
        return nullptr;
    }
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) {
        setWhyPbc(why, whylen, "cudaSetDevice failed");
        return nullptr;
    }
    auto p = new QmGpuPbcFitCuda();
    std::string err;
    if (!p->init(*s, device, err)) {
        delete p;
        cudaGetLastError();
        setWhyPbc(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmpbc::QMGpuPbcFit*>(p);
}
