/*
 * < CUDA Kohn-Sham exchange-correlation of the native QM engine: AO values, density, V_xc, E_xc, XC gradient >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Oct 2026, GPU KS-DFT G1/G3 of docs/QM_GPU_ROADMAP.md section 4). AI-generated, machine-tested
// (RTX 5090 only).
//
// Device version of qmxc::buildVxc, qmxc::buildXCGradient and qmgrid::gridWeightGradient (formulas: qm_xc.h,
// qm_grid.h). The point kernels (functionals, Becke polynomials, one AO component) are the inline functions of
// qm_xc_kernels.h, the same source the CPU compiles. Per streamed block of B grid points:
//
//   AO        phi, d phi, d2 phi (B x nbf, column-major, point index fastest)   aoKernel, one thread per (point, shell)
//   density   X = phi P (cublasDgemm), rho = sum_m phi X, grad rho = 2 sum_m d phi X        densityXCKernel
//   XC        eps_x, eps_c, v_rho, v_sigma per point (qmxc::kern::evaluatePoint)            densityXCKernel
//   V_xc      Y = (w v_rho / 2) phi + 2 w v_sigma (grad rho . grad phi),  W += phi^T Y (DGEMM), V = W + W^T
//   gradient  Z = w v_rho phi + sum_j v_j d_j phi,  ZP = Z P (GEMM),
//             T_k = d_k phi o ZP + (GGA) sum_j v_j d_k d_j phi o (phi P);  basis part -2 sum_q T_k per function,
//             point part -2 sum_m T_k per point (grid response: points move with their atom)
//
// The grid (points, weights) stays on the device for the lifetime of the object (one geometry); AO values exist
// only per block (memory O(B nbf)). E_xc, N and the point counts are summed from per-point arrays over the WHOLE grid
// in fixed 256-point chunks (independent of B); V_xc is accumulated block by block (fixed order for a fixed B). No
// floating-point atomics: repeated runs are bitwise identical for the same B and device (checked on the RTX 5090,
// docs/QM_GPU_ROADMAP.md section 4). The Becke weight derivative runs one thread block per point at a time with
// O(natoms^2) scratch per block in global memory; per-block partial gradients are summed in block order.
//
// AO screening (Oct 2026, -qm.xc_ao_threshold > 0): the host sorts the grid into compact blocks and lists the
// shells that reach each block (qmgrid::BlockScreen, qm_grid.cpp; the one radius formula is
// AOEvaluator::shellRadii). Here consecutive blocks are merged into streamed groups (<= kScreenGroupPoints or
// block_points points) with the union S of their shells: AO values only for S (compact columns; zeros for a shell
// that the point's own host block does not keep, so each point sees the CPU's functions), P_SS gathered,
// X = phi_S P_SS, W_SS = phi_S^T Y_S (DGEMM) scattered into W(S, S) group by group (one stream, no atomics), the
// gradient columns scattered into gfun(S). Without screening the kernels run as before (shell list nullptr).
//
// Weight derivative (Oct 2026): no natoms limit any more. The old kernel kept 8 natoms doubles in shared memory
// (48 KB: natoms <= 700) and S, dS, mu, "P without one factor" (4 natoms^2) in global scratch per block. Now all
// per-point vectors are in global scratch, mu is recomputed from the distances (the same expression, so the same
// bits), S and dS are stored as one triangle of h and h' (2 natoms^2 in total with EX); a fixed number of virtual
// blocks (4 per SM, independent of the free memory) is launched in waves that fit the memory, so the summation
// order and the result do not depend on the free memory.
//
// Meta-GGA (Oct 2026, WP11 stage 3; TPSS, SCAN): device version of buildVxcMeta / buildXCGradientMeta (qm_xc.cpp).
// The point functional is qmxc::kern::evaluatePointMGGA (dual numbers, qm_xc_kernels.h), the same source as the CPU.
// Per block one strided-batched GEMM forms [X, DP_x, DP_y, DP_z] = [phi, d_x phi, d_y phi, d_z phi] P (four
// consecutive planes), tau_q = 1/2 sum_k sum_m d_k phi_qm (DP_k)_qm, then
//   V_xc      W += phi^T Y + sum_k (d_k phi)^T diag(w v_tau / 4) (d_k phi)   (V = W + W^T doubles the tau part to
//             sum_k (d_k phi)^T diag(w v_tau / 2) (d_k phi), the term of buildVxcMeta; four DGEMMs, fixed order)
//   gradient  T_k += (w v_tau / 2) sum_j d_k d_j phi o DP_j                    (AO deriv 2, as for a GGA)
// The LDA/GGA kernels are untouched (separate kernels; the gradient kernels are templates, <false> = the old code).
//
// Double hybrids (Oct 31 2026, WP12 stage 3): P86 (PZ81 / VWN5 local part) and B95 need no code here, they come in
// through evaluatePoint / evaluatePointMGGA of qm_xc_kernels.h (GGA and meta-GGA paths). For the double-hybrid
// gradient the object (QMGpuXCSetup::fxc) also forms F_xc[D] and the P2-directional XC gradient with the second
// derivatives of qm_xc_fxc_kernels.h: separate kernels (densityPairKernel, respRowKernel, respColKernel), so the
// LDA/GGA/meta-GGA kernels and, without the flag, their block sizes are unchanged.
//
// Open-shell Kohn-Sham (Nov 2026, stage 6a; QMGpuXCSetup::spin): device version of qmxc::buildVxcSpin /
// qmxc::buildXCGradientSpin (qm_xc_spin.cpp). Per block X_s = phi P_s (two DGEMMs), densitySpinKernel forms rho_s,
// grad rho_s, sigma_aa/ab/bb and calls qmxc::kern::evaluatePointSpinTerms (qm_xc_spin_kernels.h, the CPU source), then
//   V_xc,s    Y_s = (w v_rho_s / 2) phi + u_s . grad phi,  u_s = w (2 v_sigma_ss grad rho_s + v_sigma_ab grad rho_s'),
//             W_s += phi^T Y_s (DGEMM), V_s = W_s + W_s^T
//   gradient  Z_s = w v_rho_s phi + u_s . grad phi, ZP_s = Z_s P_s; gradColKernel per spin, gradRowSpinKernel sums the
//             point part of both spins; the Becke weight derivative takes e_x + e_c per point.
// Unscreened blocks only (as the CPU UKS path); separate kernels, so the closed-shell kernels are untouched.

#include "../qm_gpu_xc_backend.h"
#include "../qm_xc_fxc_kernels.h"
#include "../qm_xc_kernels.h"
#include "../qm_xc_spin_kernels.h"

#include "qm_gpu_emulation.cuh"
#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kMaxTerms = 8;
constexpr int kMaxPrim = 32;      // primitives per shell
constexpr int kMaxComp = 15;      // cartesian components per shell (L <= 4; 10 until Nov 2026)
constexpr int kChunk = 256;       // points per energy-reduction chunk (fixed, independent of B)
#ifdef USE_SYCL
constexpr double kWgradPairsPerLaunch = 4.0e6;   // natoms^2 x points per block and launch of weightGradKernel
#else
constexpr double kWgradPairsPerLaunch = 0.0;     // 0 = all points in one launch
#endif
constexpr int kScreenGroupPoints = 2048;  // AO screening: points per streamed group (measured, QM_GPU_ROADMAP section 4)

struct DevTerms {
    int n = 0;
    qmxc::XCTerm t[kMaxTerms];
};

struct DevShells {
    const double *xyz, *amin, *exps, *coef, *T;
    const int *nprim, *prim_off, *ncomp, *comp_off, *coef_off, *lmn, *out_first, *out_width, *T_off;
};

/// AO values (and derivatives) of shell blockIdx.y at points [begin, begin + count): ao[(k nbf + mu) B + q].
/// Same arithmetic as AOEvaluator::evaluate (qm_grid.cpp): radial sums R0, R1, R2 in primitive order, components via
/// qmgrid::kern::aoComponent, active functions as sum over the nonzero T entries in component order.
// AO screening: shl[blockIdx.y] is the shell and col[blockIdx.y] its first (compact) column; nbf is then the number
// of kept functions. The group consists of nblk host blocks starting at bstart[k] (relative to begin); a point of
// block k gets the values of shell blockIdx.y only when mask[k nsh + blockIdx.y] is set, else zeros: every point
// sees exactly the functions the CPU uses for it. shl == nullptr: every shell, columns out_first (unscreened layout).
__global__ void aoKernel(DevShells s, const double* __restrict__ pts, int begin, int count, int deriv, int nbf, int B,
                         double* __restrict__ ao, const int* __restrict__ shl, const int* __restrict__ col,
                         const int* __restrict__ bstart, const unsigned char* __restrict__ mask, int nblk)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const int sh = shl ? shl[blockIdx.y] : blockIdx.y;
    const int nder = deriv >= 2 ? 10 : (deriv >= 1 ? 4 : 1);
    const int p = begin + q;
    const double x = pts[3 * p] - s.xyz[3 * sh], y = pts[3 * p + 1] - s.xyz[3 * sh + 1], z = pts[3 * p + 2] - s.xyz[3 * sh + 2];
    const double r2 = x * x + y * y + z * z;
    const int nc = s.ncomp[sh], first = shl ? col[blockIdx.y] : s.out_first[sh], width = s.out_width[sh], toff = s.T_off[sh];
    const size_t plane = (size_t)nbf * B;
    bool keep = true;
    if (mask) {
        int k = 0;
        while (k + 1 < nblk && bstart[k + 1] <= q) ++k;
        keep = mask[(size_t)k * gridDim.y + blockIdx.y] != 0;
    }
    if (!keep || s.amin[sh] * r2 > 80.0) {
        for (int k = 0; k < nder; ++k)
            for (int w = 0; w < width; ++w) ao[k * plane + (size_t)(first + w) * B + q] = 0.0;
        return;
    }
    const int np = s.nprim[sh], po = s.prim_off[sh];
    double e[kMaxPrim], ae[kMaxPrim], aae[kMaxPrim];
    for (int k = 0; k < np; ++k) {
        const double a = s.exps[po + k];
        e[k] = exp(-a * r2);
        ae[k] = a * e[k];
        aae[k] = a * ae[k];
    }
    double cart[kMaxComp][10];
    for (int c = 0; c < nc; ++c) {
        const int ci = s.comp_off[sh] + c;
        const double* cc = s.coef + s.coef_off[ci];
        double R0 = 0.0, R1 = 0.0, R2 = 0.0;
        for (int k = 0; k < np; ++k) {
            R0 += cc[k] * e[k];
            R1 += cc[k] * ae[k];
        }
        if (deriv >= 2)
            for (int k = 0; k < np; ++k) R2 += cc[k] * aae[k];
        qmgrid::kern::aoComponent(s.lmn[3 * ci], s.lmn[3 * ci + 1], s.lmn[3 * ci + 2], x, y, z, R0, R1, R2, deriv, cart[c]);
    }
    if (toff < 0) {
        for (int k = 0; k < nder; ++k)
            for (int c = 0; c < nc; ++c) ao[k * plane + (size_t)(first + c) * B + q] = cart[c][k];
        return;
    }
    const double* T = s.T + toff;
    for (int k = 0; k < nder; ++k)
        for (int w = 0; w < width; ++w) {
            double acc = 0.0;
            for (int c = 0; c < nc; ++c) {
                const double t = T[c * width + w];
                if (t != 0.0) acc += t * cart[c][k];
            }
            ao[k * plane + (size_t)(first + w) * B + q] = acc;
        }
}

/// The sums of densityXCKernel over functions [c chunk, (c+1) chunk), one work item per (point, chunk), so that a block of
/// points keeps the whole card busy: part[(4c + k) B + q] = sum_m plane_k(q,m) X(q,m), k = 0..3 (phi, dx, dy, dz).
/// Opt-in CURCUMA_QM_GPU_XC_CHUNKS=<functions per chunk>. Claude Generated (Jan 2027).
__global__ void densityPartKernel(const double* __restrict__ ao, const double* __restrict__ X, int nbf, int B, int count,
                                  int chunk, int gga, double* __restrict__ part)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const int c = blockIdx.y;
    const int m1 = (c + 1) * chunk < nbf ? (c + 1) * chunk : nbf;
    const size_t plane = (size_t)nbf * B;
    double r = 0.0, x = 0.0, y = 0.0, z = 0.0;
    for (int m = c * chunk; m < m1; ++m) {
        const size_t i = (size_t)m * B + q;
        const double xv = X[i];
        r += ao[i] * xv;
        if (gga) {
            x += ao[plane + i] * xv;
            y += ao[2 * plane + i] * xv;
            z += ao[3 * plane + i] * xv;
        }
    }
    double* out = part + 4 * (size_t)c * B + q;
    out[0] = r;
    out[B] = x;
    out[2 * (size_t)B] = y;
    out[3 * (size_t)B] = z;
}

/// Per point: rho, grad rho (from X = phi P), the functional, and the coefficient vectors of V_xc (mode 0) or of
/// the gradient (mode 1). Writes the whole-grid arrays exw, ecw, ne, used (energy sums) and, mode 1, edens.
///   mode 0: c0 = w v_rho / 2, cj = 2 w v_sigma d_j rho          (Y = c0 phi + sum_j cj d_j phi, buildVxc)
///   mode 1: c0 = w v_rho,     cj = 2 w v_sigma d_j rho if used   (Z, buildXCGradient)
__global__ void densityXCKernel(const double* __restrict__ ao, const double* __restrict__ X, int nbf, int B, int count,
                                int begin, const double* __restrict__ wgt, DevTerms terms, int gga, double rho_min,
                                int mode, double* __restrict__ c0, double* __restrict__ cx, double* __restrict__ cy,
                                double* __restrict__ cz, double* __restrict__ exw, double* __restrict__ ecw,
                                double* __restrict__ ne, double* __restrict__ used, double* __restrict__ edens,
                                double* __restrict__ ref, int npts, int incr, const double* __restrict__ part, int nchunk)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    for (int c = 0; c < nchunk; ++c) {  // chunk sums of densityPartKernel (nchunk = 0: sum here)
        const double* in = part + 4 * (size_t)c * B + q;
        rho += in[0];
        gx += in[B];
        gy += in[2 * (size_t)B];
        gz += in[3 * (size_t)B];
    }
    for (int m = 0; m < (nchunk ? 0 : nbf); ++m) {
        const size_t i = (size_t)m * B + q;
        const double xv = X[i];
        rho += ao[i] * xv;
        if (gga) {
            gx += ao[plane + i] * xv;
            gy += ao[2 * plane + i] * xv;
            gz += ao[3 * plane + i] * xv;
        }
    }
    gx *= 2.0;
    gy *= 2.0;
    gz *= 2.0;
    // ref (8 arrays of npts: rho, d rho, c0, cj): incr adds the reference density to that of dP and returns c - c_ref
    const int p = begin + q;
    const size_t N = (size_t)npts;
    if (ref) {
        if (incr) {
            rho += ref[p];
            gx += ref[N + p];
            gy += ref[2 * N + p];
            gz += ref[3 * N + p];
        }
        ref[p] = rho;
        ref[N + p] = gx;
        ref[2 * N + p] = gy;
        ref[3 * N + p] = gz;
    }
    const double sigma = gx * gx + gy * gy + gz * gz;
    double ex = 0.0, ec = 0.0, vr = 0.0, vs = 0.0;
    const bool ok = qmxc::kern::evaluatePoint(terms.t, terms.n, gga != 0, rho_min, rho, sigma, ex, ec, vr, vs);
    const double w = wgt[p];
    const double wv = w * vr;
    ne[p] = w * rho;
    exw[p] = ok ? w * rho * ex : 0.0;
    ecw[p] = ok ? w * rho * ec : 0.0;
    used[p] = ok ? 1.0 : 0.0;
    const double w2s = 2.0 * w * vs;
    if (mode == 0) {
        c0[q] = 0.5 * wv;
        cx[q] = w2s * gx;
        cy[q] = w2s * gy;
        cz[q] = w2s * gz;
        if (ref) {
            double* rc = ref + 4 * N;
            const double o0 = rc[p], o1 = rc[N + p], o2 = rc[2 * N + p], o3 = rc[3 * N + p];
            rc[p] = c0[q];
            rc[N + p] = cx[q];
            rc[2 * N + p] = cy[q];
            rc[3 * N + p] = cz[q];
            if (incr) {
                c0[q] -= o0;
                cx[q] -= o1;
                cy[q] -= o2;
                cz[q] -= o3;
            }
        }
    } else {
        c0[q] = wv;
        cx[q] = ok && gga ? w2s * gx : 0.0;
        cy[q] = ok && gga ? w2s * gy : 0.0;
        cz[q] = ok && gga ? w2s * gz : 0.0;
        edens[p] = ok ? rho * (ex + ec) : 0.0;
    }
}

/// Y = c0 phi (+ cx dx + cy dy + cz dz for a GGA), B x nbf column-major (rows q < count used).
__global__ void combineKernel(const double* __restrict__ ao, int nbf, int B, int count, int gga, const double* __restrict__ c0,
                              const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
                              double* __restrict__ Y)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    const size_t plane = (size_t)nbf * B;
    if (k >= plane) return;
    const int q = (int)(k % B);
    if (q >= count) {
        Y[k] = 0.0;
        return;
    }
    double y = c0[q] * ao[k];
    if (gga) {
        y += cx[q] * ao[plane + k];
        y += cy[q] * ao[2 * plane + k];
        y += cz[q] * ao[3 * plane + k];
    }
    Y[k] = y;
}

/// Meta-GGA version of densityXCKernel (WP11 stage 3): X holds four planes [phi P, d_x phi P, d_y phi P, d_z phi P]
/// (plane = nbf B); tau = 1/2 sum_k sum_m d_k phi (d_k phi P), the functional is qmxc::kern::evaluatePointMGGA.
///   mode 0: c0 = w v_rho / 2, cj = 2 w v_sigma d_j rho, ct = w v_tau / 4   (W += phi^T Y + sum_k d_k^T ct d_k)
///   mode 1: c0 = w v_rho, cj = 2 w v_sigma d_j rho, ct = w v_tau / 2 if used, else zero (buildXCGradientMeta)
/// Claude Generated (Oct 2026).
__global__ void densityXCMetaKernel(const double* __restrict__ ao, const double* __restrict__ X, int nbf, int B, int count,
                                    int begin, const double* __restrict__ wgt, DevTerms terms, double rho_min, int mode,
                                    double* __restrict__ c0, double* __restrict__ cx, double* __restrict__ cy,
                                    double* __restrict__ cz, double* __restrict__ ct, double* __restrict__ exw,
                                    double* __restrict__ ecw, double* __restrict__ ne, double* __restrict__ used,
                                    double* __restrict__ edens)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, tau = 0.0;
    for (int m = 0; m < nbf; ++m) {
        const size_t i = (size_t)m * B + q;
        const double xv = X[i];
        const double dx = ao[plane + i], dy = ao[2 * plane + i], dz = ao[3 * plane + i];
        rho += ao[i] * xv;
        gx += dx * xv;
        gy += dy * xv;
        gz += dz * xv;
        tau += dx * X[plane + i] + dy * X[2 * plane + i] + dz * X[3 * plane + i];
    }
    gx *= 2.0;
    gy *= 2.0;
    gz *= 2.0;
    tau *= 0.5;
    const double sigma = gx * gx + gy * gy + gz * gz;
    double ex = 0.0, ec = 0.0, vr = 0.0, vs = 0.0, vt = 0.0;
    const bool ok = qmxc::kern::evaluatePointMGGA(terms.t, terms.n, rho_min, rho, sigma, tau, ex, ec, vr, vs, vt);
    const int p = begin + q;
    const double w = wgt[p];
    ne[p] = w * rho;
    exw[p] = ok ? w * rho * ex : 0.0;
    ecw[p] = ok ? w * rho * ec : 0.0;
    used[p] = ok ? 1.0 : 0.0;
    const double w2s = 2.0 * w * vs;
    if (mode == 0) {
        c0[q] = 0.5 * w * vr;
        cx[q] = w2s * gx;
        cy[q] = w2s * gy;
        cz[q] = w2s * gz;
        ct[q] = 0.25 * w * vt;
    } else {
        c0[q] = w * vr;
        cx[q] = ok ? w2s * gx : 0.0;
        cy[q] = ok ? w2s * gy : 0.0;
        cz[q] = ok ? w2s * gz : 0.0;
        ct[q] = ok ? 0.5 * w * vt : 0.0;
        edens[p] = ok ? rho * (ex + ec) : 0.0;
    }
}

/// Meta-GGA V_xc: Y_j = ct o d_j phi for j = x, y, z (planes 1..3 of ao into planes 1..3 of Y, B x nbf column-major
/// each; zero rows beyond count). Claude Generated (Oct 2026).
__global__ void combineTauKernel(const double* __restrict__ ao, int nbf, int B, int count, const double* __restrict__ ct,
                                 double* __restrict__ Y)
{
    const size_t plane = (size_t)nbf * B;
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= 3 * plane) return;
    const int q = (int)(k % B);
    Y[plane + k] = q < count ? ct[q] * ao[plane + k] : 0.0;
}

/// T_k(q, m) of buildXCGradient (k = 0, 1, 2); kMeta (meta-GGA, planes DP_x, DP_y, DP_z) also the tau term
/// wt sum_j d_k d_j phi (DP_j) of buildXCGradientMeta, added last as on the CPU. A template parameter, not a runtime
/// branch: with a runtime branch the LDA/GGA gradient changed in the last bits (1.7e-15 Eh/A, other FMA contraction).
template <bool kMeta>
__device__ inline void gradTerms(const double* ao, const double* ZP, const double* X, size_t plane, size_t i, int gga,
                                 double vx, double vy, double vz, double t[3], const double* DP, double wt)
{
    const double zp = ZP[i];
    t[0] = ao[plane + i] * zp;
    t[1] = ao[2 * plane + i] * zp;
    t[2] = ao[3 * plane + i] * zp;
    if (gga) {
        const double px = X[i];
        const double xx = ao[4 * plane + i], xy = ao[5 * plane + i], xz = ao[6 * plane + i];
        const double yy = ao[7 * plane + i], yz = ao[8 * plane + i], zz = ao[9 * plane + i];
        t[0] += (vx * xx + vy * xy + vz * xz) * px;
        t[1] += (vx * xy + vy * yy + vz * yz) * px;
        t[2] += (vx * xz + vy * yz + vz * zz) * px;
        if constexpr (kMeta) {
            const double p0 = DP[i], p1 = DP[plane + i], p2 = DP[2 * plane + i];
            t[0] += wt * (xx * p0 + xy * p1 + xz * p2);
            t[1] += wt * (xy * p0 + yy * p1 + yz * p2);
            t[2] += wt * (xz * p0 + yz * p1 + zz * p2);
        }
    }
}

/// Point part: spoint[(begin + q) 3 + k] = -2 sum_m T_k(q, m).
template <bool kMeta>
__global__ void gradRowKernel(const double* __restrict__ ao, const double* __restrict__ ZP, const double* __restrict__ X,
                              int nbf, int B, int count, int begin, int gga, const double* __restrict__ cx,
                              const double* __restrict__ cy, const double* __restrict__ cz, double* __restrict__ spoint,
                              const double* __restrict__ DP, const double* __restrict__ ct)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    const double wt = kMeta ? ct[q] : 0.0;
    double s[3] = { 0.0, 0.0, 0.0 };
    for (int m = 0; m < nbf; ++m) {
        double t[3];
        gradTerms<kMeta>(ao, ZP, X, plane, (size_t)m * B + q, gga, cx[q], cy[q], cz[q], t, DP, wt);
        s[0] += t[0];
        s[1] += t[1];
        s[2] += t[2];
    }
    for (int k = 0; k < 3; ++k) spoint[3 * (size_t)(begin + q) + k] = -2.0 * s[k];
}

/// Basis part: gfun[3 m' + k] += sum_q T_k(q, m) (one block per function, fixed tree order); m' = idx[m] with AO
/// screening (compact column m of the group), else m.
template <bool kMeta>
__global__ void gradColKernel(const double* __restrict__ ao, const double* __restrict__ ZP, const double* __restrict__ X,
                              int nbf, int B, int count, int gga, const double* __restrict__ cx, const double* __restrict__ cy,
                              const double* __restrict__ cz, double* __restrict__ gfun, const int* __restrict__ idx,
                              const double* __restrict__ DP, const double* __restrict__ ct)
{
    __shared__ double sh[3][256];
    const int m = blockIdx.x;
    const size_t plane = (size_t)nbf * B;
    double s[3] = { 0.0, 0.0, 0.0 };
    for (int q = threadIdx.x; q < count; q += blockDim.x) {
        double t[3];
        gradTerms<kMeta>(ao, ZP, X, plane, (size_t)m * B + q, gga, cx[q], cy[q], cz[q], t, DP, kMeta ? ct[q] : 0.0);
        s[0] += t[0];
        s[1] += t[1];
        s[2] += t[2];
    }
    for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] = s[k];
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o)
            for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] += sh[k][threadIdx.x + o];
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        const int mg = idx ? idx[m] : m;
        for (int k = 0; k < 3; ++k) gfun[3 * mg + k] += sh[k][0];
    }
}

/// Orbital products (Dec 30, 2026): Wg(i, j) = Wf(idx[i], j), ns x r column-major from Wf (n x r column-major).
__global__ void gatherRowsKernel(const double* __restrict__ Wf, int n, const int* __restrict__ idx, int ns, int r,
                                 double* __restrict__ Wg)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)ns * r) return;
    const int i = (int)(k % ns), j = (int)(k / ns);
    Wg[k] = Wf[(size_t)idx[i] + (size_t)j * n];
}

/// Orbital products: Wf = s C (n x r, column-major) from the occupied orbitals of the resident SCF loop.
__global__ void scaleCopyKernel(const double* __restrict__ C, double s, double* __restrict__ Wf, long long count)
{
    const long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < count) Wf[k] = s * C[k];
}

/// Rank factor of a symmetric positive semidefinite P (row-major n x n): P = W W^T by pivoted Cholesky on the largest
/// remaining diagonal element, W (n x r, column-major) with r ~ n_occ. False when r would exceed rmax or the factor does not
/// reproduce P to 1e-11 (indefinite P): the caller keeps the full products. Same method as qmxc::factorDensityRank on the
/// host (qm_xc.cpp); the plugin cannot call it. Claude Generated (Dec 30, 2026).
static bool factorDensityRankHost(const double* P, int n, int rmax, std::vector<double>& W, int& r)
{
    std::vector<double> diag(n);
    double dmax = 0.0;
    for (int i = 0; i < n; ++i) {
        diag[i] = P[(size_t)i * n + i];
        dmax = std::max(dmax, diag[i]);
    }
    if (!(dmax > 0.0)) return false;
    W.assign((size_t)n * rmax, 0.0);
    r = 0;
    std::vector<double> col(n);
    while (r < rmax) {
        int p = 0;
        for (int i = 1; i < n; ++i)
            if (diag[i] > diag[p]) p = i;
        const double dp = diag[p];
        if (dp <= 1.0e-13 * dmax) break;
        for (int i = 0; i < n; ++i) col[i] = P[(size_t)i * n + p];
        for (int k = 0; k < r; ++k) {
            const double lp = W[(size_t)k * n + p];
            const double* Lk = &W[(size_t)k * n];
            for (int i = 0; i < n; ++i) col[i] -= Lk[i] * lp;
        }
        const double piv = std::sqrt(dp);
        double* Lr = &W[(size_t)r * n];
        for (int i = 0; i < n; ++i) {
            Lr[i] = col[i] / piv;
            diag[i] -= Lr[i] * Lr[i];
        }
        diag[p] = 0.0;
        ++r;
    }
    if (r >= rmax) return false;
    double pmax = 1.0, res = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            double a = 0.0;
            for (int k = 0; k < r; ++k) a += W[(size_t)k * n + i] * W[(size_t)k * n + j];
            res = std::max(res, std::abs(a - P[(size_t)i * n + j]));
            pmax = std::max(pmax, std::abs(P[(size_t)i * n + j]));
        }
    return res <= 1.0e-11 * pmax;
}

/// AO screening: Ps(i, j) = P(idx[i], idx[j]) (ns x ns, column-major; P n x n symmetric).
__global__ void gatherKernel(const double* __restrict__ P, int n, const int* __restrict__ idx, int ns, double* __restrict__ Ps)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)ns * ns) return;
    const int i = (int)(k % ns), j = (int)(k / ns);
    Ps[k] = P[(size_t)idx[i] + (size_t)idx[j] * n];
}

/// AO screening: W(idx[i], idx[j]) += Ws(i, j); the indices of one group are distinct, groups run one after the
/// other on one stream: no atomics, fixed order.
__global__ void scatterAddKernel(const double* __restrict__ Ws, int ns, const int* __restrict__ idx, int n, double* __restrict__ W)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)ns * ns) return;
    const int i = (int)(k % ns), j = (int)(k / ns);
    W[(size_t)idx[i] + (size_t)idx[j] * n] += Ws[k];
}

/// Sum of `n` values per chunk of kChunk points (fixed tree order): part[c * narr + j] for arrays a0..a3.
__global__ void chunkSumKernel(const double* __restrict__ a0, const double* __restrict__ a1, const double* __restrict__ a2,
                               const double* __restrict__ a3, int n, double* __restrict__ part)
{
    __shared__ double sh[4][kChunk];
    const int p = blockIdx.x * kChunk + threadIdx.x;
    const double* a[4] = { a0, a1, a2, a3 };
    for (int j = 0; j < 4; ++j) sh[j][threadIdx.x] = p < n ? a[j][p] : 0.0;
    __syncthreads();
    for (int o = kChunk / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o)
            for (int j = 0; j < 4; ++j) sh[j][threadIdx.x] += sh[j][threadIdx.x + o];
        __syncthreads();
    }
    if (threadIdx.x == 0)
        for (int j = 0; j < 4; ++j) part[4 * (size_t)blockIdx.x + j] = sh[j][0];
}

/// out[j] = sum over chunks of part[c * 4 + j] (one block of 256 threads, strided then tree).
__global__ void finalSumKernel(const double* __restrict__ part, int nchunk, int narr, double* __restrict__ out)
{
    __shared__ double sh[256];
    for (int j = 0; j < narr; ++j) {
        double s = 0.0;
        for (int c = threadIdx.x; c < nchunk; c += blockDim.x) s += part[(size_t)c * narr + j];
        sh[threadIdx.x] = s;
        __syncthreads();
        for (int o = blockDim.x / 2; o > 0; o >>= 1) {
            if (threadIdx.x < o) sh[threadIdx.x] += sh[threadIdx.x + o];
            __syncthreads();
        }
        if (threadIdx.x == 0) out[j] = sh[0];
        __syncthreads();
    }
}

/// Point part per atom: gpts[3 A + k] = - sum_{p of A} spoint[3 p + k] (one block per atom, fixed order).
__global__ void atomPointSumKernel(const double* __restrict__ spoint, const int* __restrict__ atom_offset, double* __restrict__ gpts)
{
    __shared__ double sh[3][256];
    const int A = blockIdx.x;
    double s[3] = { 0.0, 0.0, 0.0 };
    for (int p = atom_offset[A] + threadIdx.x; p < atom_offset[A + 1]; p += blockDim.x)
        for (int k = 0; k < 3; ++k) s[k] += spoint[3 * (size_t)p + k];
    for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] = s[k];
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o)
            for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] += sh[k][threadIdx.x + o];
        __syncthreads();
    }
    if (threadIdx.x == 0)
        for (int k = 0; k < 3; ++k) gpts[3 * A + k] = -sh[k][0];
}

/// Becke weight derivative (qmgrid::gridWeightGradient, formulas in qm_grid.cpp section WP8): virtual block
/// v = v0 + blockIdx.x of G handles the points v, v + G, v + 2G, ... one at a time; cell functions h, h' per pair
/// (lower triangle, tri(i, j) = i (i - 1)/2 + j for j < i) and "P without one factor" EX (full, prefix/suffix
/// products as on the CPU) in this block's global scratch, the per-point vectors there too (no shared-memory limit
/// on natoms); d w_p / d R_A for A != owner by thread A, the owner from translational invariance; accumulated into
/// slice v of bgrad (natoms x 3), no atomics. S(i, j) = 1/2 (1 - h), S(j, i) = 1/2 (1 + h), dS = -h'/2 both ways,
/// mu(A, D) recomputed as the CPU stores it (j < i: 1/R_ij (d_i - d_j), mu(j, i) = -mu(i, j)): the same bits as the
/// previous kernel with stored matrices. Claude Generated (Oct 2026).
/// One launch handles the points r0 <= r < r1 of every block (p = v + r G); consecutive ranges add up in the same order as one
/// launch over all points, so the result has the same bits (Dec 2026).
__global__ void weightGradKernel(const double* __restrict__ pts, const double* __restrict__ quadw, const int* __restrict__ patom,
                                 const double* __restrict__ f, int npts, int na, const double* __restrict__ axyz,
                                 const double* __restrict__ invd, const double* __restrict__ aadj, int stratmann, int G, int v0,
                                 int r0, int r1, size_t per_block, double* __restrict__ scratch, double* __restrict__ bgrad)
{
    __shared__ double zsum;
    const int v = v0 + blockIdx.x;
    if (v >= G) return;
    const size_t nn = (size_t)na * na, nt = (size_t)na * (na - 1) / 2;
    double* EX = scratch + (size_t)blockIdx.x * per_block;
    double* H = EX + nn;
    double* DH = H + nt;
    double* dist = DH + nt;
    double *ux = dist + na, *uy = ux + na, *uz = uy + na, *Pv = uz + na, *dwA = Pv + na;
    double* bg = bgrad + (size_t)v * na * 3;
    for (int r = r0; r < r1; ++r) {
        const int p = v + r * G;
        if (p >= npts) break;
        if (f[p] == 0.0) continue;  // uniform over the block
        const int B = patom[p];
        for (int A = threadIdx.x; A < na; A += blockDim.x) {
            const double dx = pts[3 * p] - axyz[3 * A], dy = pts[3 * p + 1] - axyz[3 * A + 1], dz = pts[3 * p + 2] - axyz[3 * A + 2];
            dist[A] = sqrt(dx * dx + dy * dy + dz * dz);
            const double inv = dist[A] > 0.0 ? 1.0 / dist[A] : 0.0;
            ux[A] = dx * inv;
            uy[A] = dy * inv;
            uz[A] = dz * inv;
        }
        __syncthreads();
        for (size_t t = threadIdx.x; t < nt; t += blockDim.x) {
            // t -> (i, j), j < i: i = floor((1 + sqrt(1 + 8 t)) / 2), corrected for rounding
            int i = (int)((1.0 + sqrt(1.0 + 8.0 * (double)t)) * 0.5);
            while ((size_t)i * (i - 1) / 2 > t) --i;
            while ((size_t)(i + 1) * i / 2 <= t) ++i;
            const int j = (int)(t - (size_t)i * (i - 1) / 2);
            const size_t idx = (size_t)i * na + j;
            const double mu = invd[idx] * (dist[i] - dist[j]);
            const double nu = mu + aadj[idx] * (1.0 - mu * mu);
            H[t] = stratmann ? qmgrid::kern::stratmannIterate(nu) : qmgrid::kern::beckeIterate(nu);
            DH[t] = (stratmann ? qmgrid::kern::stratmannIterateDerivative(nu) : qmgrid::kern::beckeIterateDerivative(nu))
                * (1.0 - 2.0 * aadj[idx] * mu);
        }
        __syncthreads();
        for (int i = threadIdx.x; i < na; i += blockDim.x) {
            double* row = EX + (size_t)i * na;
            double pre = 1.0;
            for (int j = 0; j < na; ++j) {
                row[j] = pre;
                const double Sij = j == i ? 1.0
                    : (j < i ? 0.5 * (1.0 - H[(size_t)i * (i - 1) / 2 + j]) : 0.5 * (1.0 + H[(size_t)j * (j - 1) / 2 + i]));
                pre = pre * Sij;
            }
            Pv[i] = pre;
            double suf = 1.0;
            for (int j = na - 1; j >= 0; --j) {
                row[j] = (j == i) ? 0.0 : row[j] * suf;
                const double Sij = j == i ? 1.0
                    : (j < i ? 0.5 * (1.0 - H[(size_t)i * (i - 1) / 2 + j]) : 0.5 * (1.0 + H[(size_t)j * (j - 1) / 2 + i]));
                suf = suf * Sij;
            }
        }
        __syncthreads();
        if (threadIdx.x == 0) {
            double zs = 0.0;
            for (int i = 0; i < na; ++i) zs += Pv[i];
            zsum = zs;
        }
        __syncthreads();
        const double Zs = zsum;
        if (!(Zs > 0.0)) {
            __syncthreads();
            continue;
        }
        const double fw = f[p] * quadw[p];
        const double invZ = 1.0 / Zs, PB = Pv[B];
        for (int A = threadIdx.x; A < na; A += blockDim.x) {
            if (A == B) {
                dwA[3 * A] = dwA[3 * A + 1] = dwA[3 * A + 2] = 0.0;
                continue;
            }
            const double uA[3] = { ux[A], uy[A], uz[A] };
            double sa[3] = { 0.0, 0.0, 0.0 }, dPB[3] = { 0.0, 0.0, 0.0 };
            for (int D = 0; D < na; ++D) {
                if (D == A) continue;
                const size_t ad = (size_t)A * na + D, da = (size_t)D * na + A;
                const double iR = invd[ad];
                const double mu = A > D ? invd[ad] * (dist[A] - dist[D]) : -(invd[da] * (dist[D] - dist[A]));
                const double dS = -0.5 * (A > D ? DH[(size_t)A * (A - 1) / 2 + D] : DH[(size_t)D * (D - 1) / 2 + A]);
                const double cA = EX[ad] * dS, cD = -EX[da] * dS;
                for (int k = 0; k < 3; ++k) {
                    const double dmu = -uA[k] * iR - mu * (axyz[3 * A + k] - axyz[3 * D + k]) * iR * iR;
                    sa[k] += cA * dmu + cD * dmu;
                    if (D == B) dPB[k] += cD * dmu;
                }
            }
            for (int k = 0; k < 3; ++k) {
                const double dw = fw * (dPB[k] * invZ - PB * invZ * invZ * sa[k]);
                bg[3 * A + k] += dw;
                dwA[3 * A + k] = dw;
            }
        }
        __syncthreads();
        if (threadIdx.x < 3) {
            double sb = 0.0;
            for (int A = 0; A < na; ++A) sb += dwA[3 * A + threadIdx.x];
            bg[3 * B + threadIdx.x] -= sb;
        }
        __syncthreads();
    }
}

/// V = W + W^T (n x n), exactly symmetric.
/// out = a + s b, element-wise. Claude Generated (Jan 2027).
__global__ void addScaledKernel(const double* __restrict__ a, const double* __restrict__ b, double s, double* out,
                                long long count)
{
    const long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < count) out[k] = a[k] + s * b[k];
}

__global__ void symmetrizeKernel(const double* __restrict__ W, double* __restrict__ V, int n)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)n * n) return;
    const size_t i = k % n, j = k / n;
    V[k] = W[k] + W[j + i * n];
}

// ---------------------------------------------------------------------------------------------------------------
// Double-hybrid gradient parts (WP12 stage 3, Claude Generated, Oct 31 2026): XC kernel response F_xc[D] of the
// Z-vector equations and the P2-directional derivative of the XC gradient, device versions of qmxc::buildFxc and
// qmxc::buildXCResponseGradient (qm_xc_response.cpp, formulas in qm_xc_fxc.h). The second derivatives come from
// qmxc::fxc::evaluatePointFxc (qm_xc_fxc_kernels.h, the host source). Two densities per block: Xa = phi P (the KS
// density) and Xb = phi D (or phi P2), each with the d_k phi planes for a meta-GGA. No FP atomics; the block sizes are
// those of the object (fixed for a fixed setup), so a repeated call gives the same bits.
// ---------------------------------------------------------------------------------------------------------------

/// Per point: rho, grad rho, tau of the density a (KS density P) and b (D or P2), first and second functional
/// derivatives (v, H) at a, the directional derivatives dv_x = sum_y H_xy y_b, and the coefficient vectors:
///   mode 0 (F_xc):     c0 = w dv_rho / 2, cj = 2 w (dv_sigma d_j rho_a + v_sigma d_j rho_b), ct = w dv_tau / 4
///                      (W += phi^T Y + sum_k d_k phi^T diag(ct) d_k phi, V = W + W^T: the X + X^T + tau term of buildFxc)
///   mode 1 (gradient): c0 = w v_rho, cj = 2 w v_sigma d_j rho_a, ct = w v_tau / 2 (Z and wt of the CPU),
///                      d0 = w dv_rho, dj = 2 w (dv_sigma d_j rho_a + v_sigma d_j rho_b), dt = w dv_tau / 2 (dZ, dwt),
///                      edens = v_rho rho_b + v_sigma sigma_b + v_tau tau_b, used = 1 (sigma_b = 2 grad rho_a . grad rho_b)
/// Points below the threshold get zeros (as the CPU skips them). Claude Generated (Oct 31 2026).
__global__ void densityPairKernel(const double* __restrict__ ao, const double* __restrict__ Xa, const double* __restrict__ Xb,
                                  int nbf, int B, int count, int begin, const double* __restrict__ wgt, DevTerms terms, int gga,
                                  int mgga, double rho_min, int mode, double* __restrict__ c0, double* __restrict__ cx,
                                  double* __restrict__ cy, double* __restrict__ cz, double* __restrict__ ct,
                                  double* __restrict__ d0, double* __restrict__ dx, double* __restrict__ dy,
                                  double* __restrict__ dz, double* __restrict__ dt, double* __restrict__ used,
                                  double* __restrict__ edens)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double ra = 0.0, rb = 0.0, ga[3] = { 0.0, 0.0, 0.0 }, gb[3] = { 0.0, 0.0, 0.0 }, ta = 0.0, tb = 0.0;
    for (int m = 0; m < nbf; ++m) {
        const size_t i = (size_t)m * B + q;
        const double phi = ao[i], xa = Xa[i], xb = Xb[i];
        ra += phi * xa;
        rb += phi * xb;
        if (gga) {
            for (int k = 0; k < 3; ++k) {
                const double d = ao[(k + 1) * plane + i];
                ga[k] += d * xa;
                gb[k] += d * xb;
                if (mgga) {
                    ta += d * Xa[(k + 1) * plane + i];
                    tb += d * Xb[(k + 1) * plane + i];
                }
            }
        }
    }
    for (int k = 0; k < 3; ++k) {
        ga[k] *= 2.0;
        gb[k] *= 2.0;
    }
    ta *= 0.5;
    tb *= 0.5;
    const double sigma = gga ? ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2] : 0.0;
    double v[3], H[6];
    const bool ok = qmxc::fxc::evaluatePointFxc(terms.t, terms.n, rho_min, ra, sigma, ta, v, H);
    const int p = begin + q;
    if (!ok) {
        c0[q] = cx[q] = cy[q] = cz[q] = 0.0;
        if (mgga) ct[q] = 0.0;
        if (mode == 1) {
            d0[q] = dx[q] = dy[q] = dz[q] = 0.0;
            if (mgga) dt[q] = 0.0;
            used[p] = 0.0;
            edens[p] = 0.0;
        }
        return;
    }
    const double w = wgt[p];
    const double s1 = gga ? 2.0 * (ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2]) : 0.0;
    const double dvr = H[0] * rb + H[1] * s1 + H[2] * tb;
    const double dvs = H[1] * rb + H[3] * s1 + H[4] * tb;
    const double dvt = H[2] * rb + H[4] * s1 + H[5] * tb;
    double* cj[3] = { cx, cy, cz };
    if (mode == 0) {
        c0[q] = 0.5 * (w * dvr);
        for (int k = 0; k < 3; ++k) cj[k][q] = 2.0 * w * (dvs * ga[k] + v[1] * gb[k]);
        if (mgga) ct[q] = 0.25 * w * dvt;
        return;
    }
    double* dj[3] = { dx, dy, dz };
    c0[q] = w * v[0];
    d0[q] = w * dvr;
    for (int k = 0; k < 3; ++k) {
        cj[k][q] = 2.0 * w * v[1] * ga[k];
        dj[k][q] = 2.0 * w * (dvs * ga[k] + v[1] * gb[k]);
    }
    if (mgga) {
        ct[q] = 0.5 * w * v[2];
        dt[q] = 0.5 * w * dvt;
    }
    used[p] = 1.0;
    edens[p] = v[0] * rb + v[1] * s1 + v[2] * tb;
}

/// T_k(q, m) of buildXCResponseGradient: d_k phi o ZP + sum_j d_k d_j phi o (vj (phi P2) + dvj (phi P))
/// (+ meta-GGA: sum_j d_k d_j phi o (wt (d_j phi P2) + dwt (d_j phi P))), ZP = Z P2 + dZ P. Xa = phi P planes,
/// Xb = phi P2 planes (each [phi, d_x phi, d_y phi, d_z phi] X for a meta-GGA). Claude Generated (Oct 31 2026).
__device__ inline void respTerms(const double* ao, const double* ZP, const double* Xa, const double* Xb, size_t plane,
                                 size_t i, int gga, int mgga, const double vj[3], const double dvj[3], double wt, double dwt,
                                 double t[3])
{
    const double zp = ZP[i];
    t[0] = ao[plane + i] * zp;
    t[1] = ao[2 * plane + i] * zp;
    t[2] = ao[3 * plane + i] * zp;
    if (!gga) return;
    const double a = Xb[i], b = Xa[i];
    const double u0 = vj[0] * a + dvj[0] * b, u1 = vj[1] * a + dvj[1] * b, u2 = vj[2] * a + dvj[2] * b;
    const double xx = ao[4 * plane + i], xy = ao[5 * plane + i], xz = ao[6 * plane + i];
    const double yy = ao[7 * plane + i], yz = ao[8 * plane + i], zz = ao[9 * plane + i];
    t[0] += xx * u0 + xy * u1 + xz * u2;
    t[1] += xy * u0 + yy * u1 + yz * u2;
    t[2] += xz * u0 + yz * u1 + zz * u2;
    if (mgga) {
        const double s0 = wt * Xb[plane + i] + dwt * Xa[plane + i];
        const double s1 = wt * Xb[2 * plane + i] + dwt * Xa[2 * plane + i];
        const double s2 = wt * Xb[3 * plane + i] + dwt * Xa[3 * plane + i];
        t[0] += xx * s0 + xy * s1 + xz * s2;
        t[1] += xy * s0 + yy * s1 + yz * s2;
        t[2] += xz * s0 + yz * s1 + zz * s2;
    }
}

/// Response gradient, point part: spoint[(begin + q) 3 + k] = -2 sum_m T_k(q, m). Claude Generated (Oct 31 2026).
__global__ void respRowKernel(const double* __restrict__ ao, const double* __restrict__ ZP, const double* __restrict__ Xa,
                              const double* __restrict__ Xb, int nbf, int B, int count, int begin, int gga, int mgga,
                              const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
                              const double* __restrict__ dx, const double* __restrict__ dy, const double* __restrict__ dz,
                              const double* __restrict__ ct, const double* __restrict__ dt, double* __restrict__ spoint)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    const double vj[3] = { cx[q], cy[q], cz[q] }, dvj[3] = { dx[q], dy[q], dz[q] };
    const double wt = mgga ? ct[q] : 0.0, dwt = mgga ? dt[q] : 0.0;
    double s[3] = { 0.0, 0.0, 0.0 };
    for (int m = 0; m < nbf; ++m) {
        double t[3];
        respTerms(ao, ZP, Xa, Xb, plane, (size_t)m * B + q, gga, mgga, vj, dvj, wt, dwt, t);
        s[0] += t[0];
        s[1] += t[1];
        s[2] += t[2];
    }
    for (int k = 0; k < 3; ++k) spoint[3 * (size_t)(begin + q) + k] = -2.0 * s[k];
}

/// Response gradient, basis part: gfun[3 m' + k] += sum_q T_k(q, m) (one block per function, fixed tree order).
/// Claude Generated (Oct 31 2026).
__global__ void respColKernel(const double* __restrict__ ao, const double* __restrict__ ZP, const double* __restrict__ Xa,
                              const double* __restrict__ Xb, int nbf, int B, int count, int gga, int mgga,
                              const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
                              const double* __restrict__ dx, const double* __restrict__ dy, const double* __restrict__ dz,
                              const double* __restrict__ ct, const double* __restrict__ dt, double* __restrict__ gfun,
                              const int* __restrict__ idx)
{
    __shared__ double sh[3][256];
    const int m = blockIdx.x;
    const size_t plane = (size_t)nbf * B;
    double s[3] = { 0.0, 0.0, 0.0 };
    for (int q = threadIdx.x; q < count; q += blockDim.x) {
        const double vj[3] = { cx[q], cy[q], cz[q] }, dvj[3] = { dx[q], dy[q], dz[q] };
        double t[3];
        respTerms(ao, ZP, Xa, Xb, plane, (size_t)m * B + q, gga, mgga, vj, dvj, mgga ? ct[q] : 0.0, mgga ? dt[q] : 0.0, t);
        s[0] += t[0];
        s[1] += t[1];
        s[2] += t[2];
    }
    for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] = s[k];
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o)
            for (int k = 0; k < 3; ++k) sh[k][threadIdx.x] += sh[k][threadIdx.x + o];
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        const int mg = idx ? idx[m] : m;
        for (int k = 0; k < 3; ++k) gfun[3 * mg + k] += sh[k][0];
    }
}

inline unsigned g1(size_t n, int t = 256) { return (unsigned)((n + t - 1) / t); }

/// Open shell (stage 6a): per point rho_s, grad rho_s (from X_s = phi P_s), the spin functional
/// (qmxc::kern::evaluatePointSpinTerms) and the coefficient vectors of both spins.
///   mode 0 (V_xc):     c0_s = w v_rho_s / 2, c_s = u_s          (Y_s = c0_s phi + c_s . grad phi, buildVxcSpin)
///   mode 1 (gradient): c0_s = w v_rho_s,     c_s = u_s          (Z_s, buildXCGradientSpin), edens = e_x + e_c
/// Points the functional skips get zero coefficients (as the CPU, which leaves them out). exw/ecw are w e (e per
/// volume), ne = w (rho_a + rho_b). Claude Generated (Nov 2026).
__global__ void densitySpinKernel(const double* __restrict__ ao, const double* __restrict__ Xa, const double* __restrict__ Xb,
                                  int nbf, int B, int count, int begin, const double* __restrict__ wgt, DevTerms terms, int gga,
                                  double rho_min, int mode, double* __restrict__ ca0, double* __restrict__ cax,
                                  double* __restrict__ cay, double* __restrict__ caz, double* __restrict__ cb0,
                                  double* __restrict__ cbx, double* __restrict__ cby, double* __restrict__ cbz,
                                  double* __restrict__ exw, double* __restrict__ ecw, double* __restrict__ ne,
                                  double* __restrict__ used, double* __restrict__ edens)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double ra = 0.0, rb = 0.0, ga[3] = { 0.0, 0.0, 0.0 }, gb[3] = { 0.0, 0.0, 0.0 };
    for (int m = 0; m < nbf; ++m) {
        const size_t i = (size_t)m * B + q;
        const double xa = Xa[i], xb = Xb[i];
        ra += ao[i] * xa;
        rb += ao[i] * xb;
        if (gga)
            for (int k = 0; k < 3; ++k) {
                ga[k] += ao[(k + 1) * plane + i] * xa;
                gb[k] += ao[(k + 1) * plane + i] * xb;
            }
    }
    for (int k = 0; k < 3; ++k) {
        ga[k] *= 2.0;
        gb[k] *= 2.0;
    }
    double saa = 0.0, sab = 0.0, sbb = 0.0;
    if (gga) {
        saa = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
        sbb = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
        sab = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
    }
    double ex = 0.0, ec = 0.0, v[5];
    const bool ok = qmxc::kern::evaluatePointSpinTerms(terms.t, terms.n, gga != 0, rho_min, ra, rb, saa, sab, sbb, ex, ec, v);
    const int p = begin + q;
    const double w = wgt[p];
    ne[p] = w * (ra + rb);
    exw[p] = ok ? w * ex : 0.0;
    ecw[p] = ok ? w * ec : 0.0;
    used[p] = ok ? 1.0 : 0.0;
    const double f0 = mode == 0 ? 0.5 : 1.0;
    ca0[q] = ok ? f0 * w * v[0] : 0.0;
    cb0[q] = ok ? f0 * w * v[1] : 0.0;
    double ua[3] = { 0.0, 0.0, 0.0 }, ub[3] = { 0.0, 0.0, 0.0 };
    if (ok && gga)
        for (int k = 0; k < 3; ++k) {
            ua[k] = w * (2.0 * v[2] * ga[k] + v[3] * gb[k]);
            ub[k] = w * (2.0 * v[4] * gb[k] + v[3] * ga[k]);
        }
    cax[q] = ua[0];
    cay[q] = ua[1];
    caz[q] = ua[2];
    cbx[q] = ub[0];
    cby[q] = ub[1];
    cbz[q] = ub[2];
    if (mode == 1) edens[p] = ok ? ex + ec : 0.0;
}

/// Open-shell meta-GGA (GQC-Rxn-3c, Dec 30, 2026): densitySpinKernel with tau_s = 1/2 sum_k d_k phi (d_k phi P_s) from the four
/// planes of Xa and Xb, the functional qmxc::kern::evaluatePointSpinMetaTerms (v = d e / d (ra, rb, saa, sab, sbb, ta, tb)), mode 0
/// only: c0_s = w v_rho_s / 2, c_s = w (2 v_sigma_ss grad rho_s + v_sigma_ab grad rho_s'), ct_s = w v_tau_s / 4.
__global__ void densitySpinMetaKernel(const double* __restrict__ ao, const double* __restrict__ Xa, const double* __restrict__ Xb,
                                      int nbf, int B, int count, int begin, const double* __restrict__ wgt, DevTerms terms,
                                      double rho_min, double* __restrict__ ca0, double* __restrict__ cax, double* __restrict__ cay,
                                      double* __restrict__ caz, double* __restrict__ cb0, double* __restrict__ cbx,
                                      double* __restrict__ cby, double* __restrict__ cbz, double* __restrict__ cta,
                                      double* __restrict__ ctb, double* __restrict__ exw, double* __restrict__ ecw,
                                      double* __restrict__ ne, double* __restrict__ used)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double ra = 0.0, rb = 0.0, ga[3] = { 0.0, 0.0, 0.0 }, gb[3] = { 0.0, 0.0, 0.0 }, ta = 0.0, tb = 0.0;
    for (int m = 0; m < nbf; ++m) {
        const size_t i = (size_t)m * B + q;
        const double xa = Xa[i], xb = Xb[i];
        ra += ao[i] * xa;
        rb += ao[i] * xb;
        for (int k = 0; k < 3; ++k) {
            const double d = ao[(k + 1) * plane + i];
            ga[k] += d * xa;
            gb[k] += d * xb;
            ta += d * Xa[(k + 1) * plane + i];
            tb += d * Xb[(k + 1) * plane + i];
        }
    }
    for (int k = 0; k < 3; ++k) {
        ga[k] *= 2.0;
        gb[k] *= 2.0;
    }
    ta *= 0.5;
    tb *= 0.5;
    const double saa = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
    const double sbb = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
    const double sab = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
    double ex = 0.0, ec = 0.0, v[7];
    const bool ok = qmxc::kern::evaluatePointSpinMetaTerms(terms.t, terms.n, rho_min, ra, rb, saa, sbb, ta, tb, ex, ec, v);
    const int p = begin + q;
    const double w = wgt[p];
    ne[p] = w * (ra + rb);
    exw[p] = ok ? w * ex : 0.0;
    ecw[p] = ok ? w * ec : 0.0;
    used[p] = ok ? 1.0 : 0.0;
    ca0[q] = ok ? 0.5 * w * v[0] : 0.0;
    cb0[q] = ok ? 0.5 * w * v[1] : 0.0;
    double ua[3] = { 0.0, 0.0, 0.0 }, ub[3] = { 0.0, 0.0, 0.0 };
    if (ok)
        for (int k = 0; k < 3; ++k) {
            ua[k] = w * (2.0 * v[2] * ga[k] + v[3] * gb[k]);
            ub[k] = w * (2.0 * v[4] * gb[k] + v[3] * ga[k]);
        }
    cax[q] = ua[0];
    cay[q] = ua[1];
    caz[q] = ua[2];
    cbx[q] = ub[0];
    cby[q] = ub[1];
    cbz[q] = ub[2];
    cta[q] = ok ? 0.25 * w * v[5] : 0.0;
    ctb[q] = ok ? 0.25 * w * v[6] : 0.0;
}

/// Open shell (stage 6a): point part of both spins, spoint[(begin + q) 3 + k] = -2 sum_s sum_m T^s_k(q, m) (gradTerms of
/// the closed-shell kernels per spin, alpha summed first as on the CPU). Claude Generated (Nov 2026).
__global__ void gradRowSpinKernel(const double* __restrict__ ao, const double* __restrict__ ZPa, const double* __restrict__ Xa,
                                  const double* __restrict__ ZPb, const double* __restrict__ Xb, int nbf, int B, int count,
                                  int begin, int gga, const double* __restrict__ cax, const double* __restrict__ cay,
                                  const double* __restrict__ caz, const double* __restrict__ cbx,
                                  const double* __restrict__ cby, const double* __restrict__ cbz, double* __restrict__ spoint)
{
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const size_t plane = (size_t)nbf * B;
    double sa[3] = { 0.0, 0.0, 0.0 }, sb[3] = { 0.0, 0.0, 0.0 };
    for (int m = 0; m < nbf; ++m) {
        double t[3];
        gradTerms<false>(ao, ZPa, Xa, plane, (size_t)m * B + q, gga, cax[q], cay[q], caz[q], t, nullptr, 0.0);
        for (int k = 0; k < 3; ++k) sa[k] += t[k];
        gradTerms<false>(ao, ZPb, Xb, plane, (size_t)m * B + q, gga, cbx[q], cby[q], cbz[q], t, nullptr, 0.0);
        for (int k = 0; k < 3; ++k) sb[k] += t[k];
    }
    for (int k = 0; k < 3; ++k) spoint[3 * (size_t)(begin + q) + k] = -2.0 * (sa[k] + sb[k]);
}

/// b[k] = a[k] (FP64 <-> FP32), k < count.
template <typename A, typename B>
__global__ void castKernel(const A* __restrict__ a, B* __restrict__ b, long long count)
{
    const long long k = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < count) b[k] = (B)a[k];
}


#if !defined(USE_SYCL) && defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
#define QMXC_INT8 1
// ---------------------------------------------------------------------------------------------------------------------
// Own integer-tensor-core products (-qm.gpu_xc_int8). Claude Generated (Dec 31, 2026). AI-generated, machine-tested on one RTX 5090.
// The cuBLAS fixed-point emulation of DGEMM splits both operands on the FP64 units of the card (1/64 of FP32 on a consumer card):
// in the meta-GGA V_xc that splitting was 48 % of the device time. Here the same scheme (error-free slicing of the operands into
// 7-bit digits, products of digit pairs on the int8 tensor cores with int32 accumulation, recombination in FP64) with the digits
// cut from the IEEE bit pattern by integer operations only.
//   A_ik = 2^eA_i * sum_s a_s,ik 2^(-7(s+1)),  eA_i: exponent of the row maximum (inner index k), digits |a_s| <= 127 (sign-magnitude)
//   (A B)_ij = 2^(eA_i + eB_j) * sum_g 2^(-7(g+2)) C_g,ij,   C_g = sum_{s+t=g} A_s B_t (int32),  g = 0 .. d-1 (pairs s+t >= d dropped)
// For group g the pairs s = 0..g, t = g..0 are one GEMM over the concatenated inner index (B digits stored in reverse order).
// Slicing scheme of Ozaki, Ogita, Oishi, Rump, Numer. Algorithms 59, 95-118 (2012), doi:10.1007/s11075-011-9478-1 (authors, title,
// journal and pages checked against Crossref; the paper itself was not read, the code follows the scheme as described in the cuBLAS
// documentation of the emulation and was verified numerically against native DGEMM).
constexpr int kDigitBits = 7;

__device__ __forceinline__ void digitsOf(double x, int e, int d, int8_t* dig)
{
    const uint64_t b = (uint64_t)__double_as_longlong(x);
    const bool neg = (b >> 63) != 0;
    const unsigned ex = (unsigned)((b >> 52) & 0x7ff);
    const uint64_t m = ex == 0 ? 0ULL : ((b & 0xfffffffffffffULL) | (1ULL << 52));
    const int sh = (int)ex - 1023 - 52 - e + kDigitBits * d;   // M = x 2^(-e) 2^(7d)
    uint64_t M;
    if (sh >= 0) M = sh > 10 ? ((1ULL << (kDigitBits * d)) - 1) : (m << sh);
    else if (-sh >= 64) M = 0;
    else M = (m + (1ULL << (-sh - 1))) >> (-sh);
    const uint64_t cap = (1ULL << (kDigitBits * d)) - 1;
    if (M > cap) M = cap;
    for (int s = 0; s < d; ++s) {
        const int v = (int)((M >> (kDigitBits * (d - 1 - s))) & 127);
        dig[s] = (int8_t)(neg ? -v : v);
    }
}

__device__ __forceinline__ int expOfMax(double amax)   // smallest e with amax < 2^e
{
    if (amax == 0.0) return 0;
    int e;
    frexp(amax, &e);
    return e;
}

/// A of one plane (blockIdx.y): m rows (points), inner index k, element (i, kk) at A[i + kk lda]; out [plane][row][s][kpad].
/// One block = 32 rows; coalesced reads over the rows, 4-byte writes of the digit tiles.
__global__ void ozSplitRows(const double* A, int lda, long long planeStrideA, int m, int k, int kpad, int d, int8_t* out,
                            long long planeStrideOut, int* expo, int expStride, int rowsLimit)
{
    __shared__ double smax[8][32];
    __shared__ int8_t tile[8][32][36];
    __shared__ int e_s[32];
    const int tx = threadIdx.x & 31, ty = threadIdx.x >> 5;
    const int row = blockIdx.x * 32 + tx;
    const double* Ap = A + (size_t)blockIdx.y * planeStrideA;
    int8_t* op = out + (size_t)blockIdx.y * planeStrideOut;
    double mx = 0.0;
    if (row < m) for (int kk = ty; kk < k; kk += 8) mx = fmax(mx, fabs(Ap[row + (size_t)kk * lda]));
    smax[ty][tx] = mx;
    __syncthreads();
    if (ty == 0) {
        double v = 0;
        for (int t = 0; t < 8; ++t) v = fmax(v, smax[t][tx]);
        e_s[tx] = expOfMax(v);
        if (row < m) expo[(size_t)blockIdx.y * expStride + row] = e_s[tx];
    }
    __syncthreads();
    const int e = e_s[tx];
    for (int kk0 = 0; kk0 < kpad; kk0 += 32) {
        for (int c = ty; c < 32; c += 8) {
            const int kk = kk0 + c;
            int8_t dig[8];
            digitsOf((row < m && kk < k) ? Ap[row + (size_t)kk * lda] : 0.0, e, d, dig);
            for (int s = 0; s < d; ++s) tile[s][tx][c] = dig[s];
        }
        __syncthreads();
        const int r = threadIdx.x >> 3, c4 = (threadIdx.x & 7) * 4;
        const int rr = blockIdx.x * 32 + r;
        if (rr < rowsLimit)
            for (int s = 0; s < d; ++s) {
                const int w = (int)(uint8_t)tile[s][r][c4] | ((int)(uint8_t)tile[s][r][c4 + 1] << 8)
                    | ((int)(uint8_t)tile[s][r][c4 + 2] << 16) | ((int)(uint8_t)tile[s][r][c4 + 3] << 24);
                *(int*)(op + ((size_t)rr * d + s) * kpad + kk0 + c4) = w;
            }
        __syncthreads();
    }
}

/// Columns j (inner index contiguous: element (kk, j) at B[kk + j ldb + plane planeStride]); nplanes planes appended along the inner
/// index (plane pl at kk' = pl kpl + kk, kpl >= k, multiple of 32); out [j][s][nplanes kpl], reverse: digit s stored at d-1-s.
/// One block of 256 threads per column (a warp per column left the card idle: 300 columns = 300 warps).
__global__ void ozSplitCols(const double* B, int ldb, long long planeStride, int nplanes, int n, int k, int kpl, int d, int8_t* out,
                            int* expo, int reverse)
{
    __shared__ double red[8];
    const int j = blockIdx.x;
    if (j >= n) return;
    const int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    double mx = 0.0;
    for (int pl = 0; pl < nplanes; ++pl) {
        const double* col = B + (size_t)pl * planeStride + (size_t)j * ldb;
        for (int kk = threadIdx.x; kk < k; kk += blockDim.x) mx = fmax(mx, fabs(col[kk]));
    }
    for (int o = 16; o; o >>= 1) mx = fmax(mx, __shfl_xor_sync(0xffffffff, mx, o));
    if (lane == 0) red[wid] = mx;
    __syncthreads();
    mx = 0.0;
    for (int w = 0; w < (int)(blockDim.x >> 5); ++w) mx = fmax(mx, red[w]);
    const int e = expOfMax(mx);
    if (threadIdx.x == 0) expo[j] = e;
    const int K = nplanes * kpl;
    for (int pl = 0; pl < nplanes; ++pl) {
        const double* col = B + (size_t)pl * planeStride + (size_t)j * ldb;
        for (int kk = 4 * threadIdx.x; kk < kpl; kk += 4 * blockDim.x) {   // kpl is a multiple of 32: 4 elements, one word per digit
            int8_t dig[4][8];
            for (int q = 0; q < 4; ++q) digitsOf(kk + q < k ? col[kk + q] : 0.0, e, d, dig[q]);
            for (int s = 0; s < d; ++s) {
                const int w = (int)(uint8_t)dig[0][s] | ((int)(uint8_t)dig[1][s] << 8) | ((int)(uint8_t)dig[2][s] << 16)
                    | ((int)(uint8_t)dig[3][s] << 24);
                *(int*)(out + ((size_t)j * d + (reverse ? d - 1 - s : s)) * K + pl * kpl + kk) = w;
            }
        }
    }
}

/// C(i, j) (+)= 2^(eA_i + eB_j) sum_g 2^(-7(g+2)) C32[g][plane][i + j ldc32]; plane = blockIdx.y.
__global__ void ozCombine(const int* C32, size_t groupStride, size_t planeStride32, int d, int m, int n, int ldc32, const int* ea,
                          int rowsAlloc, const int* eb, double* C, int ldc, long long planeStrideC, int accumulate)
{
    const size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)m * n) return;
    const int i = (int)(idx % m), j = (int)(idx / m);
    const int* c = C32 + (size_t)blockIdx.y * planeStride32 + i + (size_t)j * ldc32;
    double acc = 0.0;
    // 2^(-7(g+2)) are exact powers of two: built from the exponent field, one multiplication each
    for (int g = d - 1; g >= 0; --g)
        acc += (double)c[g * groupStride] * __longlong_as_double((long long)(1023 - kDigitBits * (g + 2)) << 52);
    acc = ldexp(acc, ea[(size_t)blockIdx.y * rowsAlloc + i] + eb[j]);
    double* out = C + (size_t)blockIdx.y * planeStrideC + i + (size_t)j * ldc;
    *out = accumulate ? *out + acc : acc;
}
#else
#define QMXC_INT8 0
#endif

class QmGpuXCCuda final : public qmint::QMGpuXC {
public:
    ~QmGpuXCCuda() override
    {
        dropAOCache();
        for (void* p : m_owned) cudaFree(p);
        if (m_cublas) cublasDestroy(m_cublas);
    }

    bool init(const qmint::QMGpuXCSetup& s, int device, std::string& why)
    {
        m_nbf = s.nbf;
        m_npts = s.npts;
        m_na = s.natoms;
        m_gga = s.gga;
        m_rho_min = s.rho_min;
        m_nshell = s.nshell;
        m_stratmann = s.stratmann;
        m_max_device_mb = s.max_device_mb;
        m_mgga = s.mgga;
        m_cache_share = s.ao_cache_share;
        m_incr_thr = s.incremental;
#ifndef USE_SYCL
        cudaDeviceGetAttribute(&m_fp32_ratio, cudaDevAttrSingleToDoublePrecisionPerfRatio, device >= 0 ? device : 0);
#endif
        if (m_incr_thr < 0.0) m_incr_thr = m_fp32_ratio >= 16 && m_nbf >= 150 ? 1.0e-3 : 0.0;   // auto (Jan 2027): as the FP32 phase
        m_fxc = s.fxc;
        m_spin = s.spin;
        if (m_nbf <= 0 || m_npts <= 0 || m_na <= 0) { why = "empty grid or basis"; return false; }
        if (m_spin && (m_fxc || s.screen_nblocks > 0)) {
            why = "open-shell XC setup with the double-hybrid buffers or AO screening (not implemented)";
            return false;
        }
        if (m_mgga && !m_gga) { why = "meta-GGA setup without the GGA flag"; return false; }
        if (s.nterms <= 0 || s.nterms > kMaxTerms) { why = "functional with more than 8 terms"; return false; }
        if (s.max_ncomp > kMaxComp) { why = "shells above g (more than 15 cartesian components) not supported"; return false; }
        for (int i = 0; i < m_nshell; ++i)
            if (s.sh_nprim[i] > kMaxPrim) { why = "shell with more than 32 primitives"; return false; }
        m_terms.n = s.nterms;
        for (int t = 0; t < s.nterms; ++t) {
            m_terms.t[t].kernel = static_cast<qmxc::XCKernel>(s.term_kernel[t]);
            m_terms.t[t].weight = s.term_weight[t];
        }
        // basis function -> atom (host, for the basis part of the gradient)
        m_bf_atom.assign(m_nbf, 0);
        for (int sh = 0; sh < m_nshell; ++sh)
            for (int w = 0; w < s.sh_out_width[sh]; ++w) m_bf_atom[s.sh_out_first[sh] + w] = s.sh_atom[sh];
        if (cublasCreate(&m_cublas) != CUBLAS_STATUS_SUCCESS) { why = "cublasCreate failed"; return false; }
#if !defined(USE_SYCL)
        // Claude Generated (Dec 31, 2026): -qm.gpu_xc_emulation. FP64 products of cuBLAS by fixed-point emulation on the integer tensor
        // cores (CUDA 13; consumer cards run FP64 at 1/64 of FP32). Fixed 44 mantissa bits: E_elec equals the native value to 1e-11 Eh
        // (ED10, ED14; 32 bits 6e-9 Eh, 24 bits 1.6e-6 Eh); the cuBLAS dynamic choice needs many slices on AO data and is slower
        // than native FP64.
        if (s.fp64_emulation != 0) {
            std::string note;
            // auto of the XC products also takes Ampere (compute capability 8.x, measured on an RTX A4500, Jan 2027)
            int request = s.fp64_emulation;
            if (request == 2 && m_fp32_ratio > 4) request = 1;
            if (qmgpu_emu::decideEmulation(request, device, m_cublas, note) && qmgpu_emu::setEmulation(m_cublas)) {
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
                cublasSetFixedPointEmulationMantissaControl(m_cublas, CUDA_EMULATION_MANTISSA_CONTROL_FIXED);
                cublasSetFixedPointEmulationMaxMantissaBitCount(m_cublas, std::max(24, std::min(60, s.fp64_emulation_bits)));
                m_emu_bits = std::max(24, std::min(60, s.fp64_emulation_bits));
#endif
                m_emulated = true;
            }
        }
#endif
        cudaDeviceProp prop{};
        cudaGetDeviceProperties(&prop, device >= 0 ? device : 0);
        m_name = std::string("cuda:") + prop.name;
        m_cc_major = prop.major;
        m_sms = prop.multiProcessorCount > 0 ? prop.multiProcessorCount : 16;

        const size_t np = (size_t)m_npts, nb = (size_t)m_nbf;
        m_nchunk = (int)((np + kChunk - 1) / kChunk);
        bool ok = up(&m_pts, s.points, 3 * np) && up(&m_w, s.weights, np) && up(&m_qw, s.quad_weights, np)
            && up(&m_patom, s.point_atom, np) && up(&m_aoff, s.atom_offset, (size_t)m_na + 1)
            && up(&m_axyz, s.atom_xyz, 3 * (size_t)m_na) && up(&m_invd, s.inv_dist, (size_t)m_na * m_na)
            && up(&m_aadj, s.a_adjust, (size_t)m_na * m_na)
            && up(const_cast<double**>(&m_sh.xyz), s.sh_xyz, 3 * (size_t)m_nshell)
            && up(const_cast<double**>(&m_sh.amin), s.sh_amin, (size_t)m_nshell)
            && up(const_cast<double**>(&m_sh.exps), s.exps, (size_t)std::max(1, s.nexps))
            && up(const_cast<double**>(&m_sh.coef), s.coef, (size_t)std::max(1, s.ncoef))
            && up(const_cast<double**>(&m_sh.T), s.T, (size_t)std::max(1, s.nT))
            && up(const_cast<int**>(&m_sh.nprim), s.sh_nprim, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.prim_off), s.sh_prim_off, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.ncomp), s.sh_ncomp, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.comp_off), s.sh_comp_off, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.coef_off), s.coef_off, (size_t)std::max(1, s.ncomp_total))
            && up(const_cast<int**>(&m_sh.lmn), s.lmn, (size_t)std::max(3, s.nlmn))
            && up(const_cast<int**>(&m_sh.out_first), s.sh_out_first, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.out_width), s.sh_out_width, (size_t)m_nshell)
            && up(const_cast<int**>(&m_sh.T_off), s.sh_T_off, (size_t)m_nshell)
            && alloc(&m_exw, np) && alloc(&m_ecw, np) && alloc(&m_ne, np) && alloc(&m_used, np) && alloc(&m_edens, np)
            && alloc(&m_part, 4 * (size_t)m_nchunk) && alloc(&m_red, 8) && alloc(&m_P, nb * nb) && alloc(&m_V, nb * nb) && alloc(&m_W, nb * nb)
            && alloc(&m_gfun, 3 * nb) && alloc(&m_gpts, 3 * (size_t)m_na);
        if (!ok) { why = "device allocation / upload of the grid failed"; return false; }

        // AO screening: merge consecutive host blocks into groups of <= target points, union of their shells
        if (s.screen_nblocks > 0 && !buildGroups(s, why)) return false;

        // Block size from the memory budget: AO values for the gradient (deriv 2 for a GGA: 10 planes, else 4),
        // X, Y, ZP (3 planes; meta-GGA: 3 more each for d_k phi P and ct d_k phi), 5 point vectors (meta-GGA: 6);
        // whole-grid arrays and the n^2 matrices are already allocated.
        size_t free_b = 0, total_b = 0;
        cudaMemGetInfo(&free_b, &total_b);
        double budget = 0.6 * (double)free_b;
        if (s.max_device_mb > 0.0) budget = std::min(budget, s.max_device_mb * 1.0e6 - (double)m_bytes);
        m_nder = m_gga ? 10 : 4;
        const bool screened = !m_groups.empty();
        const size_t ncol = screened ? (size_t)std::max(1, m_sub_max) : nb;  // columns of the per-block planes
        const int nxp = m_mgga ? 4 : 1;  // planes of X: phi P (+ d_k phi P for a meta-GGA)
        // WP12 stage 3: with fxc the second density (nxp planes), the dZ plane and five more point vectors; without it
        // the expression (and with it the block size of LDA/GGA/meta-GGA) is the one of before
        // stage 6a: with spin the beta X and ZP planes and four coefficient vectors more
        const double per_point = m_fxc ? 8.0 * ((double)ncol * (m_nder + 1 + 2 * nxp + nxp + 1) + (m_mgga ? 9.0 : 8.0) + 5.0)
                               : m_spin ? 8.0 * ((double)ncol * (m_nder + 1 + 2 * nxp + 2 + (m_mgga ? nxp - 1 : 0)) + 8.0 + 4.0)
                                        : 8.0 * ((double)ncol * (m_nder + 1 + 2 * nxp) + (m_mgga ? 9.0 : 8.0));
        long long B = s.block_points > 0 ? s.block_points : (long long)(budget / per_point);
        B = std::min<long long>(B, ((long long)np + 127) / 128 * 128);
        if (s.block_points <= 0) B = std::min<long long>(B, 32768);
        B = B / 32 * 32;
        if (screened) B = (m_group_max + 31) / 32 * 32;  // the leading dimension holds the largest group
        if (B < 32 || ((s.block_points > 0 || screened) && (double)B * per_point > budget)) {
            char buf[200];
            std::snprintf(buf, sizeof buf, "not enough device memory for a block of grid points (budget %.1f MB, %.3f MB per 32 points)",
                          budget / 1.0e6, 32.0 * per_point / 1.0e6);
            why = buf;
            return false;
        }
        m_B = (int)B;
        const size_t plane = (size_t)m_B * ncol;
        m_xcol = (int)ncol;
        ok = alloc(&m_ao, plane * m_nder) && alloc(&m_X, plane * nxp) && alloc(&m_Y, plane * nxp) && alloc(&m_ZP, plane)
            && alloc(&m_c0, (size_t)m_B) && alloc(&m_cx, (size_t)m_B) && alloc(&m_cy, (size_t)m_B) && alloc(&m_cz, (size_t)m_B)
            && alloc(&m_spoint, 3 * np) && (!m_mgga || alloc(&m_ct, (size_t)m_B));
        if (ok && m_fxc)  // WP12 stage 3: second density, dZ and the directional coefficients
            ok = alloc(&m_X2, plane * nxp) && alloc(&m_Y2, plane) && alloc(&m_P2, nb * nb) && alloc(&m_d0, (size_t)m_B)
                && alloc(&m_dx, (size_t)m_B) && alloc(&m_dy, (size_t)m_B) && alloc(&m_dz, (size_t)m_B)
                && (!m_mgga || alloc(&m_dt, (size_t)m_B));
        if (ok && m_spin)  // stage 6a: beta density, its accumulator and V, X and ZP planes, coefficient vectors
            ok = alloc(&m_Pb, nb * nb) && alloc(&m_Wb, nb * nb) && alloc(&m_Vb, nb * nb) && alloc(&m_Xb, plane * nxp) && (!m_mgga || alloc(&m_ctb, (size_t)m_B))
                && alloc(&m_ZPb, plane) && alloc(&m_b0, (size_t)m_B) && alloc(&m_bx, (size_t)m_B) && alloc(&m_by, (size_t)m_B)
                && alloc(&m_bz, (size_t)m_B);
        if (ok && screened) {
            const size_t ms = (size_t)m_sub_max * m_sub_max;
            ok = alloc(&m_Ps, std::max<size_t>(1, ms)) && alloc(&m_Ws, std::max<size_t>(1, ms))
                && (!m_fxc || alloc(&m_P2s, std::max<size_t>(1, ms)))
                && up(&m_g_shells, m_h_shells.data(), m_h_shells.size()) && up(&m_g_cols, m_h_cols.data(), m_h_cols.size())
                && up(&m_g_idx, m_h_idx.data(), m_h_idx.size()) && up(&m_g_bstart, m_h_bstart.data(), m_h_bstart.size())
                && up(&m_g_mask, m_h_mask.data(), m_h_mask.size());
        }
        if (!ok) { why = "device allocation of the grid blocks failed"; return false; }
#if QMXC_INT8
        // -qm.gpu_xc_int8 on|auto (auto: with the emulation): meta-GGA only, compute capability >= 8 (int8 tensor cores)
        if (m_mgga && !m_spin && !m_fxc && (s.fp64_int8 == 1 || (s.fp64_int8 == 2 && m_emulated)) && m_cc_major >= 8) {
            if (allocInt8((s.fp64_emulation_bits + 5) / 6)) m_int8 = true;
        }
#endif
        return cudaGetLastError() == cudaSuccess;
    }

    std::string name() const override { return m_name; }
    int nbf() const override { return m_nbf; }
    int blockPoints() const override { return m_B; }

    bool vxc(const double* P, double* V, qmint::QMGpuXCScalars& out) override
    {
        const size_t bytes = (size_t)m_nbf * m_nbf * sizeof(double);
        if (cudaMemcpy(m_P, P, bytes, cudaMemcpyHostToDevice) != cudaSuccess) return false;
        m_factor_r = 0;
        prepareOrbitalProducts(P);
        struct OrbOff { int& r; ~OrbOff() { r = 0; } } orb_off { m_orb_r };
        if (!vxcDevice(m_P, m_V, out)) return false;
        return cudaMemcpy(V, m_V, bytes, cudaMemcpyDeviceToHost) == cudaSuccess;
    }

    /// Orbital products of the V_xc (Dec 30, 2026, CURCUMA_QM_GPU_XC_ORB=0 switches it off): from the host density
    /// P = W W^T (rank r ~ n_occ) the forward products run as [phi, d_k phi] W (n x r) instead of [phi, d_k phi] P (n x n);
    /// rho, grad rho, tau are the same sums over r orbitals (densityXCMetaKernel with ao = X = the orbital planes). The
    /// result equals the P form to rounding. The resident loop hands its factor over instead (setOrbitalFactor). LDA/GGA
    /// use the factor for X only, X = (phi W) W^T. The meta-GGA FP32 phase keeps the P form.
    void prepareOrbitalProducts(const double* P)
    {
        m_orb_r = 0;
        if (orbitalsOff() || (m_mgga && m_low) || m_fxc || m_spin) return;
        const int n = m_nbf;
        const int rmax = (3 * n) / 5;
        std::vector<double> W;
        int r = 0;
        if (rmax < 8 || !factorDensityRankHost(P, n, rmax, W, r)) return;
        if (r > m_xcol) return;  // the orbital planes must fit the X buffer (screened groups keep fewer columns)
        if (!m_Wf && (!alloc(&m_Wf, (size_t)n * rmax) || !alloc(&m_Wg, (size_t)n * rmax))) return;
        if (cudaMemcpy(m_Wf, W.data(), (size_t)n * r * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) return;
        m_orb_r = r;
        m_orb_rmax = rmax;
    }

    /// The density of the NEXT vxcDevice call is P = (s C)(s C)^T, C = n x r occupied orbitals on the device (column-major).
    /// The resident SCF loop knows them, so no factorisation is needed. Claude Generated (Dec 30, 2026).
    void setOrbitalFactor(const double* dC, int r, double s) override
    {
        m_factor_r = 0;
        const int n = m_nbf;
        const int rmax = (3 * n) / 5;
        if (orbitalsOff() || m_fxc || m_spin || r < 1 || r >= rmax || r > m_xcol) return;
        if (!m_Wf && (!alloc(&m_Wf, (size_t)n * rmax) || !alloc(&m_Wg, (size_t)n * rmax))) return;
        const long long count = (long long)n * r;
        scaleCopyKernel<<<g1((size_t)count), 256>>>(dC, s, m_Wf, count);
        if (cudaGetLastError() != cudaSuccess) return;
        m_factor_r = r;
        m_orb_rmax = rmax;
    }

    /// Buffers of the incremental V_xc; false (full builds) if the card has no room. Claude Generated (Jan 2027).
    bool allocRef()
    {
        if (m_ref) return true;
        const size_t n2 = (size_t)m_nbf * m_nbf;
        double* ref = nullptr;
        if (!alloc(&m_Wref, n2) || !alloc(&m_Pref, n2) || !alloc(&m_D, n2) || !alloc(&ref, 8 * (size_t)m_npts)) return false;
        m_ref = ref;
        return true;
    }

    static bool orbitalsOff()
    {
        static const bool off = [] { const char* e = std::getenv("CURCUMA_QM_GPU_XC_ORB"); return e && e[0] == '0'; }();
        return off;
    }

    /// Whether a block of ns functions takes the orbital products: meta-GGA 4 r columns against 4 ns (kept below 0.6 ns,
    /// as the host), LDA/GGA X = (phi W) W^T with 2 r ns against ns^2.
    bool useOrbitals(int ns, int mode) const
    {
        if (m_orb_r <= 0 || mode != 0) return false;
        return m_mgga ? !m_low && 5 * m_orb_r < 3 * ns : 2 * m_orb_r < ns;
    }

    bool vxcDevice(const double* dP, double* dV, qmint::QMGpuXCScalars& out) override
    {
        const auto t0 = std::chrono::steady_clock::now();
        if (m_factor_r > 0) m_orb_r = m_factor_r;
        struct FactorOff { int &r, &f; bool own; ~FactorOff() { if (own) r = 0; f = 0; } } factor_off { m_orb_r, m_factor_r, m_factor_r > 0 };
        const int n = m_nbf;
        const int deriv = m_gga ? 1 : 0;
        const double one = 1.0, zero = 0.0;
        // Claude Generated (Jan 2027): incremental V_xc, -qm.gpu_xc_incremental <max |dP|> (0: off). An FP64 build
        // keeps rho, grad rho, the coefficients, P and W; later builds form W_ref + phi^T dY with the products of dP = P -
        // P_ref and dY in FP32 (density sums, functional and energy stay FP64).
        const double* P_in = dP;
        const bool ref_build = m_incr_thr > 0.0 && !m_low && !m_mgga && !m_fxc && !m_spin && !m_groups.empty() && allocRef();
        bool incr = false;
        if (ref_build && m_ref_valid) {
            addScaledKernel<<<g1((size_t)n * n), 256>>>(dP, m_Pref, -1.0, m_D, (long long)n * n);
            m_hD.resize((size_t)n * n);
            if (cudaMemcpy(m_hD.data(), m_D, m_hD.size() * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) return false;
            double dmax = 0.0;
            for (double v : m_hD) dmax = std::max(dmax, std::abs(v));
            incr = dmax < m_incr_thr && setFP32(true);
            if (incr) {
                dP = m_D;
                m_orb_r = 0;  // dP has no low-rank factor
            }
        }
        struct RefOff { double*& ref; int& incr; bool& low; bool was; ~RefOff() { ref = nullptr; incr = 0; low = was; } }
            ref_off { m_ref_now, m_incr, m_low, m_low && !incr };
        m_ref_now = ref_build ? m_ref : nullptr;
        m_incr = incr ? 1 : 0;
        if (!m_groups.empty()) {  // AO screening
            if (!clearPointArrays() || cudaMemsetAsync(m_W, 0, (size_t)n * n * sizeof(double), 0) != cudaSuccess) return false;
            planAOCache(deriv > 0 ? 4 : 1);
            struct Restore { double*& p; double* v; ~Restore() { p = v; } } restore { m_ao, m_ao };
            for (Group& g : m_groups) {
                if (g.ns == 0) continue;
                m_ao = g.cache ? g.cache : restore.v;
                if (!groupDensity(dP, g, deriv, 0, g.cached)) return false;
                g.cached = g.cache != nullptr;
                combineKernel<<<g1((size_t)m_B * g.ns), 256>>>(m_ao, g.ns, m_B, g.count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
                if (m_mgga) {
                    if (!metaVxcProduct(g.ns, g.count, m_Ws, false)) return false;
                } else if (!blockProduct(CUBLAS_OP_T, g.ns, g.ns, g.count, m_ao, m_Y, m_B, 1, m_Ws, g.ns))
                    return false;
                scatterAddKernel<<<g1((size_t)g.ns * g.ns), 256>>>(m_Ws, g.ns, m_g_idx + g.idx_off, n, m_W);
                profile(3);
            }
        }
        for (int begin = 0; m_groups.empty() && begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!blockDensity(dP, begin, count, deriv, 0)) return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            // W += phi^T Y (cublasDsyr2k was ~40 ms per call for n = 24, k = 29000 on the RTX 5090; DGEMM is not)
            if (m_mgga) {
                if (!metaVxcProduct(n, count, m_W, begin != 0)) return false;
            } else if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, count, &one, m_ao, m_B, m_Y, m_B,
                                   begin == 0 ? &zero : &one, m_W, n) != CUBLAS_STATUS_SUCCESS)
                return false;
            profile(3);
        }
        const double* W = m_W;
        if (ref_build) {
            if (incr) {
                addScaledKernel<<<g1((size_t)n * n), 256>>>(m_Wref, m_W, 1.0, m_Wref, (long long)n * n);
                W = m_Wref;
                ++m_nincr;
            } else
                scaleCopyKernel<<<g1((size_t)n * n), 256>>>(m_W, 1.0, m_Wref, (long long)n * n);
            scaleCopyKernel<<<g1((size_t)n * n), 256>>>(P_in, 1.0, m_Pref, (long long)n * n);
            m_ref_valid = true;
        }
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(W, dV, n);  // V = W + W^T (CPU: V += X + X^T per block)
        if (!energySums(out)) return false;
        profile(4);
        ++m_nvxc;
        if (m_low) ++m_nlow;
        m_t_vxc += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return cudaGetLastError() == cudaSuccess;
    }

    bool gradient(const double* P, bool response, double* g_basis, double* g_points, double* g_weights,
                  long long& points_used) override
    {
        const auto t0 = std::chrono::steady_clock::now();
        const int n = m_nbf;
        if (cudaMemcpy(m_P, P, (size_t)n * n * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        cudaMemsetAsync(m_gfun, 0, 3 * (size_t)n * sizeof(double), 0);
        const int deriv = m_gga ? 2 : 1;
        const double one = 1.0, zero = 0.0;
        dropAOCache();
        if (!m_groups.empty()) {  // AO screening
            if (!clearPointArrays()) return false;
            for (const Group& g : m_groups) {
                if (g.ns == 0) continue;
                if (!groupDensity(m_P, g, deriv, 1)) return false;
                combineKernel<<<g1((size_t)m_B * g.ns), 256>>>(m_ao, g.ns, m_B, g.count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
                if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, g.count, g.ns, g.ns, &one, m_Y, m_B, m_Ps, g.ns, &zero, m_ZP,
                                m_B) != CUBLAS_STATUS_SUCCESS)
                    return false;
                const double* DPg = m_X + (size_t)g.ns * m_B;  // meta-GGA: planes d_k phi P
                if (m_mgga) {
                    gradRowKernel<true><<<g1(g.count, 128), 128>>>(m_ao, m_ZP, m_X, g.ns, m_B, g.count, g.begin, m_gga, m_cx, m_cy,
                                                                   m_cz, m_spoint, DPg, m_ct);
                    gradColKernel<true><<<g.ns, 256>>>(m_ao, m_ZP, m_X, g.ns, m_B, g.count, m_gga, m_cx, m_cy, m_cz, m_gfun,
                                                       m_g_idx + g.idx_off, DPg, m_ct);
                } else {
                    gradRowKernel<false><<<g1(g.count, 128), 128>>>(m_ao, m_ZP, m_X, g.ns, m_B, g.count, g.begin, m_gga, m_cx, m_cy,
                                                                    m_cz, m_spoint, nullptr, nullptr);
                    gradColKernel<false><<<g.ns, 256>>>(m_ao, m_ZP, m_X, g.ns, m_B, g.count, m_gga, m_cx, m_cy, m_cz, m_gfun,
                                                        m_g_idx + g.idx_off, nullptr, nullptr);
                }
            }
        }
        for (int begin = 0; m_groups.empty() && begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!blockDensity(m_P, begin, count, deriv, 1)) return false;
            // Z = w v_rho phi + sum_j v_j d_j phi (zero rows beyond count), ZP = Z P
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_Y, m_B, m_P, n, &zero, m_ZP, m_B)
                != CUBLAS_STATUS_SUCCESS)
                return false;
            const double* DPb = m_X + (size_t)n * m_B;  // meta-GGA: planes d_k phi P
            if (m_mgga) {
                gradRowKernel<true><<<g1(count, 128), 128>>>(m_ao, m_ZP, m_X, n, m_B, count, begin, m_gga, m_cx, m_cy, m_cz,
                                                             m_spoint, DPb, m_ct);
                gradColKernel<true><<<n, 256>>>(m_ao, m_ZP, m_X, n, m_B, count, m_gga, m_cx, m_cy, m_cz, m_gfun, nullptr, DPb, m_ct);
            } else {
                gradRowKernel<false><<<g1(count, 128), 128>>>(m_ao, m_ZP, m_X, n, m_B, count, begin, m_gga, m_cx, m_cy, m_cz,
                                                              m_spoint, nullptr, nullptr);
                gradColKernel<false><<<n, 256>>>(m_ao, m_ZP, m_X, n, m_B, count, m_gga, m_cx, m_cy, m_cz, m_gfun, nullptr, nullptr,
                                                 nullptr);
            }
        }
        if (cudaGetLastError() != cudaSuccess) return false;
        qmint::QMGpuXCScalars sc;
        if (!energySums(sc)) return false;
        points_used = sc.points_used;
        std::vector<double> gfun(3 * (size_t)n);
        if (cudaMemcpy(gfun.data(), m_gfun, gfun.size() * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) return false;
        for (int k = 0; k < 3 * m_na; ++k) g_basis[k] = g_points[k] = g_weights[k] = 0.0;
        for (int m = 0; m < n; ++m)
            for (int k = 0; k < 3; ++k) g_basis[3 * m_bf_atom[m] + k] += -2.0 * gfun[3 * (size_t)m + k];
        const auto t1 = std::chrono::steady_clock::now();
        if (response) {
            atomPointSumKernel<<<m_na, 256>>>(m_spoint, m_aoff, m_gpts);
            if (cudaMemcpy(g_points, m_gpts, 3 * (size_t)m_na * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
                return false;
            if (m_na >= 2 && !weightGradientDevice(g_weights)) return false;
        }
        const auto t2 = std::chrono::steady_clock::now();
        m_t_grad += std::chrono::duration<double, std::milli>(t1 - t0).count();
        m_t_wgrad += std::chrono::duration<double, std::milli>(t2 - t1).count();
        ++m_ngrad;
        return cudaGetLastError() == cudaSuccess;
    }

    int fp32Ratio() const override { return m_fp32_ratio; }

    bool setFP32(bool on) override
    {
        m_low = false;
        if (!on || m_groups.empty()) return false;
        const size_t plane = std::max((size_t)m_B, (size_t)m_sub_max) * m_sub_max;
        if (!m_fA && !(alloc(&m_fA, plane) && alloc(&m_fB, plane) && alloc(&m_fC, plane))) return false;
        m_low = m_fA && m_fB && m_fC;
        return m_low;
    }

    std::string stats() const override
    {
        char buf[320];
        std::snprintf(buf, sizeof buf,
                      "%d grid points in blocks of %d, %d V_xc builds %.1f ms, %d XC gradients %.1f ms (weight derivative %.1f ms), "
                      "device memory %.1f MB",
                      m_npts, m_B, m_nvxc, m_t_vxc, m_ngrad, m_t_grad, m_t_wgrad, m_bytes / 1.0e6);
        std::string out = buf;
        if (m_fxc) {
            char fx[160];
            std::snprintf(fx, sizeof fx, "; %d F_xc builds %.1f ms, %d XC response gradients %.1f ms", m_nfxc, m_t_fxc, m_nresp,
                          m_t_resp);
            out += fx;
        }
        if (!m_groups.empty()) {
            char sc[200];
            std::snprintf(sc, sizeof sc, "; AO screening: %d groups (<= %d points), %.1f %% of the functions kept on average",
                          (int)m_groups.size(), m_group_max, 100.0 * m_kept_frac);
            out += sc;
        }
        if (m_nlow > 0) out += "; " + std::to_string(m_nlow) + " builds with FP32 products";
        if (m_nincr > 0) out += "; " + std::to_string(m_nincr) + " incremental builds";
        if (m_emulated) out += "; FP64 products emulated (" + std::to_string(m_emu_bits) + " bits)";
        if (m_int8) out += "; own int8 products (" + std::to_string(m_digits) + " digits of 7 bits)";
        if (m_cache_groups > 0) {
            char ca[96];
            std::snprintf(ca, sizeof ca, "; AO values of %d groups kept (%.1f MB)", m_cache_groups, m_cache_bytes / 1.0e6);
            out += ca;
        }
        if (m_wgrad_waves > 0) {
            char wg[160];
            std::snprintf(wg, sizeof wg, "; weight derivative: %d virtual blocks in %d wave(s), scratch %.1f MB", m_wgrad_G,
                          m_wgrad_waves, m_wgrad_scratch_mb);
            out += wg;
        }
        if (!m_prof_on) return out;
        char p[200];
        std::snprintf(p, sizeof p, "; V_xc stages (synchronised): AO %.1f ms, X = phi P %.1f ms, density+XC %.1f ms, "
                      "W = phi^T Y %.1f ms, sums %.1f ms", m_prof[0], m_prof[1], m_prof[2], m_prof[3], m_prof[4]);
        return out + p;
    }

    // WP12 stage 3 (Claude Generated, Oct 31 2026): F_xc[D] of the double-hybrid Z-vector, the device version of
    // qmxc::buildFxc. Blocks/groups as vxcDevice (AO deriv 1 for a GGA), two densities per block, then the V_xc
    // assembly of that path (combineKernel, phi^T Y, meta-GGA tau products, V = W + W^T).
    bool fxc(const double* P, const double* D, double* V) override
    {
        if (!m_fxc) return false;
        const auto t0 = std::chrono::steady_clock::now();
        const int n = m_nbf;
        const size_t bytes = (size_t)n * n * sizeof(double);
        if (cudaMemcpy(m_P, P, bytes, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_P2, D, bytes, cudaMemcpyHostToDevice) != cudaSuccess)
            return false;
        const int deriv = m_gga ? 1 : 0;
        const double one = 1.0, zero = 0.0;
        if (!m_groups.empty()) {  // AO screening
            if (cudaMemsetAsync(m_W, 0, bytes, 0) != cudaSuccess) return false;
            for (const Group& g : m_groups) {
                if (g.ns == 0) continue;
                if (!groupPair(g, deriv, 0)) return false;
                combineKernel<<<g1((size_t)m_B * g.ns), 256>>>(m_ao, g.ns, m_B, g.count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
                if (m_mgga) {
                    if (!metaVxcProduct(g.ns, g.count, m_Ws, false)) return false;
                } else if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, g.ns, g.ns, g.count, &one, m_ao, m_B, m_Y, m_B, &zero,
                                       m_Ws, g.ns) != CUBLAS_STATUS_SUCCESS)
                    return false;
                scatterAddKernel<<<g1((size_t)g.ns * g.ns), 256>>>(m_Ws, g.ns, m_g_idx + g.idx_off, n, m_W);
            }
        }
        for (int begin = 0; m_groups.empty() && begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!blockPair(begin, count, deriv, 0)) return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            if (m_mgga) {
                if (!metaVxcProduct(n, count, m_W, begin != 0)) return false;
            } else if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, count, &one, m_ao, m_B, m_Y, m_B,
                                   begin == 0 ? &zero : &one, m_W, n) != CUBLAS_STATUS_SUCCESS)
                return false;
        }
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(m_W, m_V, n);
        if (cudaGetLastError() != cudaSuccess || cudaMemcpy(V, m_V, bytes, cudaMemcpyDeviceToHost) != cudaSuccess) return false;
        ++m_nfxc;
        m_t_fxc += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return true;
    }

    // WP12 stage 3 (Claude Generated, Oct 31 2026): the P2-directional XC gradient, the device version of
    // qmxc::buildXCResponseGradient plus the Becke weight part of its energy density (weightGradientDevice).
    bool responseGradient(const double* P, const double* P2, bool response, double* g_basis, double* g_points,
                          double* g_weights, long long& points_used) override
    {
        if (!m_fxc) return false;
        const auto t0 = std::chrono::steady_clock::now();
        const int n = m_nbf;
        const size_t bytes = (size_t)n * n * sizeof(double);
        if (cudaMemcpy(m_P, P, bytes, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_P2, P2, bytes, cudaMemcpyHostToDevice) != cudaSuccess)
            return false;
        if (cudaMemsetAsync(m_gfun, 0, 3 * (size_t)n * sizeof(double), 0) != cudaSuccess || !clearPointArrays()) return false;
        const int deriv = m_gga ? 2 : 1;
        const double one = 1.0, zero = 0.0;
        // ZP = Z P2 + dZ P (Z in plane 0 of m_Y, dZ in m_Y2), then the T_k row and column sums
        auto contract = [&](int ns, int count, int begin, const double* Pa, const double* Pb, const int* idx) {
            combineKernel<<<g1((size_t)m_B * ns), 256>>>(m_ao, ns, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            combineKernel<<<g1((size_t)m_B * ns), 256>>>(m_ao, ns, m_B, count, m_gga, m_d0, m_dx, m_dy, m_dz, m_Y2);
            if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, ns, ns, &one, m_Y, m_B, Pb, ns, &zero, m_ZP, m_B)
                    != CUBLAS_STATUS_SUCCESS
                || cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, ns, ns, &one, m_Y2, m_B, Pa, ns, &one, m_ZP, m_B)
                    != CUBLAS_STATUS_SUCCESS)
                return false;
            respRowKernel<<<g1(count, 128), 128>>>(m_ao, m_ZP, m_X, m_X2, ns, m_B, count, begin, m_gga, m_mgga, m_cx, m_cy, m_cz,
                                                   m_dx, m_dy, m_dz, m_ct, m_dt, m_spoint);
            respColKernel<<<ns, 256>>>(m_ao, m_ZP, m_X, m_X2, ns, m_B, count, m_gga, m_mgga, m_cx, m_cy, m_cz, m_dx, m_dy, m_dz,
                                       m_ct, m_dt, m_gfun, idx);
            return cudaGetLastError() == cudaSuccess;
        };
        if (!m_groups.empty()) {  // AO screening
            for (const Group& g : m_groups) {
                if (g.ns == 0) continue;
                if (!groupPair(g, deriv, 1) || !contract(g.ns, g.count, g.begin, m_Ps, m_P2s, m_g_idx + g.idx_off)) return false;
            }
        }
        for (int begin = 0; m_groups.empty() && begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!blockPair(begin, count, deriv, 1) || !contract(n, count, begin, m_P, m_P2, nullptr)) return false;
        }
        qmint::QMGpuXCScalars sc;
        if (!energySums(sc)) return false;  // exw/ecw/ne are zero here; only the point count is read
        points_used = sc.points_used;
        std::vector<double> gfun(3 * (size_t)n);
        if (cudaMemcpy(gfun.data(), m_gfun, gfun.size() * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) return false;
        for (int k = 0; k < 3 * m_na; ++k) g_basis[k] = g_points[k] = g_weights[k] = 0.0;
        for (int m = 0; m < n; ++m)
            for (int k = 0; k < 3; ++k) g_basis[3 * m_bf_atom[m] + k] += -2.0 * gfun[3 * (size_t)m + k];
        if (response) {
            atomPointSumKernel<<<m_na, 256>>>(m_spoint, m_aoff, m_gpts);
            if (cudaMemcpy(g_points, m_gpts, 3 * (size_t)m_na * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
                return false;
            if (m_na >= 2 && !weightGradientDevice(g_weights)) return false;
        }
        ++m_nresp;
        m_t_resp += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return cudaGetLastError() == cudaSuccess;
    }

    // Stage 6a (Claude Generated, Nov 2026): spin V_xc, the device version of qmxc::buildVxcSpin (see the file header).
    bool vxcSpin(const double* Pa, const double* Pb, double* Va, double* Vb, qmint::QMGpuXCScalars& out) override
    {
        if (!m_spin) return false;
        const auto t0 = std::chrono::steady_clock::now();
        const int n = m_nbf;
        const size_t bytes = (size_t)n * n * sizeof(double);
        if (cudaMemcpy(m_P, Pa, bytes, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_Pb, Pb, bytes, cudaMemcpyHostToDevice) != cudaSuccess)
            return false;
        const int deriv = m_gga ? 1 : 0;
        const double one = 1.0, zero = 0.0;
        if (m_mgga) return vxcSpinMeta(Va, Vb, out, t0);
        for (int begin = 0; begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!spinDensity(begin, count, deriv, 0)) return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, count, &one, m_ao, m_B, m_Y, m_B, begin == 0 ? &zero : &one,
                            m_W, n) != CUBLAS_STATUS_SUCCESS)
                return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_b0, m_bx, m_by, m_bz, m_Y);
            if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, count, &one, m_ao, m_B, m_Y, m_B, begin == 0 ? &zero : &one,
                            m_Wb, n) != CUBLAS_STATUS_SUCCESS)
                return false;
        }
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(m_W, m_V, n);
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(m_Wb, m_Vb, n);
        if (!energySums(out)) return false;
        if (cudaMemcpy(Va, m_V, bytes, cudaMemcpyDeviceToHost) != cudaSuccess
            || cudaMemcpy(Vb, m_Vb, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        ++m_nvxc;
        m_t_vxc += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return cudaGetLastError() == cudaSuccess;
    }

    /// Open-shell meta-GGA V_xc (GQC-Rxn-3c, Dec 30, 2026): per block the AO values with first derivatives, [phi, d_k phi] Pa and Pb
    /// (strided-batched, four planes each), densitySpinMetaKernel, then per spin the same four DGEMMs as the closed-shell
    /// metaVxcProduct (Y plane 0 from combineKernel, planes 1..3 ct_s d_k phi), V_s = W_s + W_s^T. No orbital products, no
    /// screening, FP64 only. Claude Generated.
    bool vxcSpinMeta(double* Va, double* Vb, qmint::QMGpuXCScalars& out, std::chrono::steady_clock::time_point t0)
    {
        const int n = m_nbf;
        const size_t bytes = (size_t)n * n * sizeof(double);
        const double one = 1.0, zero = 0.0;
        const long long plane = (long long)n * m_B;
        for (int begin = 0; begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            aoKernel<<<dim3(g1(count, 128), m_nshell), 128>>>(m_sh, m_pts, begin, count, 1, n, m_B, m_ao, nullptr, nullptr, nullptr,
                                                              nullptr, 0);
            if (cudaGetLastError() != cudaSuccess) return false;
            if (cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_ao, m_B, plane, m_P, n, 0, &zero,
                                          m_X, m_B, plane, 4) != CUBLAS_STATUS_SUCCESS
                || cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_ao, m_B, plane, m_Pb, n, 0,
                                             &zero, m_Xb, m_B, plane, 4) != CUBLAS_STATUS_SUCCESS)
                return false;
            densitySpinMetaKernel<<<g1(count, 128), 128>>>(m_ao, m_X, m_Xb, n, m_B, count, begin, m_w, m_terms, m_rho_min, m_c0, m_cx,
                                                           m_cy, m_cz, m_b0, m_bx, m_by, m_bz, m_ct, m_ctb, m_exw, m_ecw, m_ne,
                                                           m_used);
            for (int s = 0; s < 2; ++s) {
                combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, 1, s ? m_b0 : m_c0, s ? m_bx : m_cx, s ? m_by : m_cy,
                                                            s ? m_bz : m_cz, m_Y);
                if (!metaVxcProduct(n, count, s ? m_Wb : m_W, begin != 0, s ? m_ctb : m_ct)) return false;
            }
        }
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(m_W, m_V, n);
        symmetrizeKernel<<<g1((size_t)n * n), 256>>>(m_Wb, m_Vb, n);
        if (!energySums(out)) return false;
        if (cudaMemcpy(Va, m_V, bytes, cudaMemcpyDeviceToHost) != cudaSuccess
            || cudaMemcpy(Vb, m_Vb, bytes, cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        ++m_nvxc;
        m_t_vxc += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return cudaGetLastError() == cudaSuccess;
    }

    // Stage 6a (Claude Generated, Nov 2026): spin XC gradient, the device version of qmxc::buildXCGradientSpin plus the
    // grid response (point part and Becke weight derivative of e_x + e_c), see the file header.
    bool gradientSpin(const double* Pa, const double* Pb, bool response, double* g_basis, double* g_points,
                      double* g_weights, long long& points_used) override
    {
        if (!m_spin || m_mgga) return false;  // the spin meta-GGA gradient runs on the host
        const auto t0 = std::chrono::steady_clock::now();
        const int n = m_nbf;
        const size_t bytes = (size_t)n * n * sizeof(double);
        if (cudaMemcpy(m_P, Pa, bytes, cudaMemcpyHostToDevice) != cudaSuccess
            || cudaMemcpy(m_Pb, Pb, bytes, cudaMemcpyHostToDevice) != cudaSuccess)
            return false;
        if (cudaMemsetAsync(m_gfun, 0, 3 * (size_t)n * sizeof(double), 0) != cudaSuccess || !clearPointArrays()) return false;
        const int deriv = m_gga ? 2 : 1;
        const double one = 1.0, zero = 0.0;
        for (int begin = 0; begin < m_npts; begin += m_B) {
            const int count = std::min(m_B, m_npts - begin);
            if (!spinDensity(begin, count, deriv, 1)) return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_c0, m_cx, m_cy, m_cz, m_Y);
            if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_Y, m_B, m_P, n, &zero, m_ZP, m_B)
                != CUBLAS_STATUS_SUCCESS)
                return false;
            combineKernel<<<g1((size_t)m_B * n), 256>>>(m_ao, n, m_B, count, m_gga, m_b0, m_bx, m_by, m_bz, m_Y);
            if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_Y, m_B, m_Pb, n, &zero, m_ZPb, m_B)
                != CUBLAS_STATUS_SUCCESS)
                return false;
            gradRowSpinKernel<<<g1(count, 128), 128>>>(m_ao, m_ZP, m_X, m_ZPb, m_Xb, n, m_B, count, begin, m_gga, m_cx, m_cy, m_cz,
                                                       m_bx, m_by, m_bz, m_spoint);
            gradColKernel<false><<<n, 256>>>(m_ao, m_ZP, m_X, n, m_B, count, m_gga, m_cx, m_cy, m_cz, m_gfun, nullptr, nullptr,
                                             nullptr);
            gradColKernel<false><<<n, 256>>>(m_ao, m_ZPb, m_Xb, n, m_B, count, m_gga, m_bx, m_by, m_bz, m_gfun, nullptr, nullptr,
                                             nullptr);
        }
        if (cudaGetLastError() != cudaSuccess) return false;
        qmint::QMGpuXCScalars sc;
        if (!energySums(sc)) return false;
        points_used = sc.points_used;
        std::vector<double> gfun(3 * (size_t)n);
        if (cudaMemcpy(gfun.data(), m_gfun, gfun.size() * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) return false;
        for (int k = 0; k < 3 * m_na; ++k) g_basis[k] = g_points[k] = g_weights[k] = 0.0;
        for (int m = 0; m < n; ++m)
            for (int k = 0; k < 3; ++k) g_basis[3 * m_bf_atom[m] + k] += -2.0 * gfun[3 * (size_t)m + k];
        const auto t1 = std::chrono::steady_clock::now();
        if (response) {
            atomPointSumKernel<<<m_na, 256>>>(m_spoint, m_aoff, m_gpts);
            if (cudaMemcpy(g_points, m_gpts, 3 * (size_t)m_na * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
                return false;
            if (m_na >= 2 && !weightGradientDevice(g_weights)) return false;
        }
        const auto t2 = std::chrono::steady_clock::now();
        m_t_grad += std::chrono::duration<double, std::milli>(t1 - t0).count();
        m_t_wgrad += std::chrono::duration<double, std::milli>(t2 - t1).count();
        ++m_ngrad;
        return cudaGetLastError() == cudaSuccess;
    }

    bool weightGradient(const double* f, double* g) override
    {
        const auto t0 = std::chrono::steady_clock::now();
        for (int k = 0; k < 3 * m_na; ++k) g[k] = 0.0;
        if (cudaMemcpy(m_edens, f, (size_t)m_npts * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        const bool ok = m_na < 2 || weightGradientDevice(g);
        m_t_wgrad += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return ok && cudaGetLastError() == cudaSuccess;
    }

private:
    /// AO screening: one streamed group of consecutive host blocks, its kept shells (with compact first columns)
    /// and functions.
    struct Group {
        int begin = 0, count = 0, ns = 0, nsh = 0, sh_off = 0, idx_off = 0;
        int nblk = 0, bstart_off = 0, mask_off = 0;  // host blocks of the group, their starts, shell masks
        double* cache = nullptr;                     // AO values of the V_xc builds kept on the device (planAOCache)
        bool cached = false;                         // ... and already computed
    };

    /// The grid does not move during an SCF, so the AO values of a group are the same in every V_xc build. Keep them for as many
    /// groups as fit into the share ao_cache_share of the free device memory (and into -qm.gpu_xc_max_memory_mb); the others are
    /// evaluated per build as before. Same values, same results. Planned at the first build, when the J/K builder already
    /// has its memory; freed by dropAOCache() before the gradient. Claude Generated (Dec 2026).
    void planAOCache(int nder)
    {
        if (m_cache_planned) return;
        m_cache_planned = true;
        size_t free_b = 0, total_b = 0;
        cudaMemGetInfo(&free_b, &total_b);
        double budget = m_cache_share * (double)free_b;
        if (m_max_device_mb > 0.0) budget = std::min(budget, m_max_device_mb * 1.0e6 - (double)m_bytes);
        size_t count = 0, ng = 0;
        for (const Group& g : m_groups) {
            const size_t c = (size_t)g.ns * m_B * nder;
            if ((double)(count + c) * sizeof(double) > budget) break;
            count += c;
            ++ng;
        }
        if (count == 0 || cudaMalloc(&m_ao_cache, count * sizeof(double)) != cudaSuccess) { m_ao_cache = nullptr; return; }
        m_cache_bytes = count * sizeof(double);
        m_cache_groups = (int)ng;
        double* q = m_ao_cache;
        for (size_t k = 0; k < ng; ++k) {
            m_groups[k].cache = q;
            q += (size_t)m_groups[k].ns * m_B * nder;
        }
    }

    void dropAOCache()
    {
        if (m_ao_cache) cudaFree(m_ao_cache);
        m_ao_cache = nullptr;
        for (Group& g : m_groups) g.cache = nullptr, g.cached = false;
    }

    /// Groups of <= target points from the host blocks (union of their shell lists, ascending). Claude Generated.
    bool buildGroups(const qmint::QMGpuXCSetup& s, std::string& why)
    {
        int target = s.block_points > 0 ? s.block_points : kScreenGroupPoints;
        for (int b = 0; b < s.screen_nblocks; ++b) target = std::max(target, s.screen_count[b]);  // one host block fits
        std::vector<char> mark(m_nshell, 0);
        std::vector<int> width(m_nshell), first(m_nshell);
        for (int i = 0; i < m_nshell; ++i) {
            width[i] = s.sh_out_width[i];
            first[i] = s.sh_out_first[i];
        }
        long long kept = 0, total = 0;
        int b = 0;
        while (b < s.screen_nblocks) {
            Group g;
            g.begin = s.screen_begin[b];
            int e = b;
            while (e < s.screen_nblocks && g.count + s.screen_count[e] <= target && s.screen_begin[e] == g.begin + g.count) {
                g.count += s.screen_count[e];
                for (int k = s.screen_shell_off[e]; k < s.screen_shell_off[e + 1]; ++k) mark[s.screen_shells[k]] = 1;
                ++e;
            }
            if (e == b) {
                why = "AO screening: a block of the host screen is larger than the device group";
                return false;
            }
            g.sh_off = (int)m_h_shells.size();
            g.idx_off = (int)m_h_idx.size();
            std::vector<int> gsh;
            for (int sh = 0; sh < m_nshell; ++sh) {
                if (!mark[sh]) continue;
                mark[sh] = 0;
                gsh.push_back(sh);
                m_h_shells.push_back(sh);
                m_h_cols.push_back(g.ns);
                for (int w = 0; w < width[sh]; ++w) m_h_idx.push_back(first[sh] + w);
                g.ns += width[sh];
                ++g.nsh;
            }
            // per host block of the group: which of the group's shells it keeps (the AO kernel writes zeros for the
            // others, so every point sees exactly the functions of its own block, as on the CPU)
            g.nblk = e - b;
            g.bstart_off = (int)m_h_bstart.size();
            g.mask_off = (int)m_h_mask.size();
            for (int k = b; k < e; ++k) {
                m_h_bstart.push_back(s.screen_begin[k] - g.begin);
                std::vector<char> in(m_nshell, 0);
                for (int t = s.screen_shell_off[k]; t < s.screen_shell_off[k + 1]; ++t) in[s.screen_shells[t]] = 1;
                for (int sh : gsh) m_h_mask.push_back((unsigned char)in[sh]);
            }
            m_h_bstart.push_back(g.count);
            m_group_max = std::max(m_group_max, g.count);
            m_sub_max = std::max(m_sub_max, g.ns);
            kept += (long long)g.ns * g.count;
            total += (long long)m_nbf * g.count;
            m_groups.push_back(g);
            b = e;
        }
        m_kept_frac = total > 0 ? (double)kept / (double)total : 1.0;
        if (m_h_shells.empty()) m_h_shells.push_back(0), m_h_cols.push_back(0);  // non-empty uploads
        if (m_h_idx.empty()) m_h_idx.push_back(0);
        if (m_h_mask.empty()) m_h_mask.push_back(0);
        return true;
    }

    /// The two products of a V_xc block, C = A B (op N: A = nk planes of phi, m_B x k; B = P, k x k) or C = A^T B (op T:
    /// A = phi, B = Y, both m_B x k). In the FP32 phase of the SCF (setFP32) the factors are rounded to FP32, multiplied
    /// and the product widened: the density, the functional and all sums stay FP64. Claude Generated (Dec 2026).
    bool blockProduct(cublasOperation_t op, int m, int n, int k, const double* A, const double* B, int ldb, int nk, double* C, int ldc,
                      cublasOperation_t opB = CUBLAS_OP_N)
    {
        const double one = 1.0, zero = 0.0;
        const size_t plane = (size_t)m_B * n;
        if (!m_low) {
            for (int s = 0; s < nk; ++s)
                if (cublasDgemm(m_cublas, op, opB, m, n, k, &one, A + s * plane, m_B, B, ldb, &zero, C + s * plane, ldc)
                    != CUBLAS_STATUS_SUCCESS)
                    return false;
            return true;
        }
        const float onef = 1.0f, zerof = 0.0f;
        const size_t nB = (size_t)ldb * (opB == CUBLAS_OP_N ? n : k), nC = (size_t)ldc * n;
        const size_t nA = (size_t)m_B * (op == CUBLAS_OP_N ? k : m);
        castKernel<double, float><<<g1(nB), 256>>>(B, m_fB, (long long)nB);
        for (int s = 0; s < nk; ++s) {
            castKernel<double, float><<<g1(nA), 256>>>(A + s * plane, m_fA, (long long)nA);
            if (cublasSgemm(m_cublas, op, opB, m, n, k, &onef, m_fA, m_B, m_fB, ldb, &zerof, m_fC, ldc) != CUBLAS_STATUS_SUCCESS)
                return false;
            castKernel<float, double><<<g1(nC), 256>>>(m_fC, C + s * plane, (long long)nC);
        }
        return true;
    }

    /// Per-point arrays of the whole grid to zero (AO screening: groups without a shell write nothing).
    bool clearPointArrays()
    {
        const size_t b = (size_t)m_npts * sizeof(double);
        return cudaMemsetAsync(m_exw, 0, b, 0) == cudaSuccess && cudaMemsetAsync(m_ecw, 0, b, 0) == cudaSuccess
            && cudaMemsetAsync(m_ne, 0, b, 0) == cudaSuccess && cudaMemsetAsync(m_used, 0, b, 0) == cudaSuccess
            && cudaMemsetAsync(m_edens, 0, b, 0) == cudaSuccess && cudaMemsetAsync(m_spoint, 0, 3 * b, 0) == cudaSuccess;
    }

    /// AO screening: AO values of the kept shells of group g, P_SS (m_Ps), X = phi_S P_SS, per-point functional.
    /// have_ao: m_ao already holds the values of this group.
    bool groupDensity(const double* dP, const Group& g, int deriv, int mode, bool have_ao = false)
    {
        profile(-1);
        if (!have_ao)
            aoKernel<<<dim3(g1(g.count, 128), g.nsh), 128>>>(m_sh, m_pts, g.begin, g.count, deriv, g.ns, m_B, m_ao,
                                                         m_g_shells + g.sh_off, m_g_cols + g.sh_off, m_g_bstart + g.bstart_off,
                                                         m_g_mask + g.mask_off, g.nblk);
        const bool orb = useOrbitals(g.ns, mode);
        if (orb)
            m_orb_idx = m_g_idx + g.idx_off;
        else
            gatherKernel<<<g1((size_t)g.ns * g.ns), 256>>>(dP, m_nbf, m_g_idx + g.idx_off, g.ns, m_Ps);
        if (cudaGetLastError() != cudaSuccess) return false;
        profile(0);
        if (m_mgga) return metaDensity(m_Ps, g.ns, g.begin, g.count, mode);
        if (orb) {  // X = (phi Wg) Wg^T; m_Y is free until combineKernel
            gatherRowsKernel<<<g1((size_t)g.ns * m_orb_r), 256>>>(m_Wf, m_nbf, m_orb_idx, g.ns, m_orb_r, m_Wg);
            if (cudaGetLastError() != cudaSuccess || !blockProduct(CUBLAS_OP_N, g.count, m_orb_r, g.ns, m_ao, m_Wg, g.ns, 1, m_Y, m_B)
                || !blockProduct(CUBLAS_OP_N, g.count, g.ns, m_orb_r, m_Y, m_Wg, g.ns, 1, m_X, m_B, CUBLAS_OP_T))
                return false;
        } else if (!blockProduct(CUBLAS_OP_N, g.count, g.ns, g.ns, m_ao, m_Ps, g.ns, 1, m_X, m_B))
            return false;
        profile(1);
        const int nchunk = densityChunks(g.ns, g.count);
        densityXCKernel<<<g1(g.count, 128), 128>>>(m_ao, m_X, g.ns, m_B, g.count, g.begin, m_w, m_terms, m_gga, m_rho_min, mode,
                                                   m_c0, m_cx, m_cy, m_cz, m_exw, m_ecw, m_ne, m_used, m_edens, mode == 0 ? m_ref_now : nullptr, m_npts, m_incr,
                                                   m_dpart, nchunk);
        profile(2);
        return cudaGetLastError() == cudaSuccess;
    }

    /// Launches densityPartKernel for m_X / m_ao of ns functions; returns the number of chunks, 0 = densityXCKernel sums
    /// itself (switch off, or no room for the buffer). Claude Generated (Jan 2027).
    int densityChunks(int ns, int count)
    {
        static const int chunk = [] { const char* e = std::getenv("CURCUMA_QM_GPU_XC_CHUNKS"); return e ? std::atoi(e) : 0; }();
        if (chunk <= 0 || ns <= chunk) return 0;
        if (!m_dpart && !alloc(&m_dpart, 4 * (size_t)m_B * ((m_nbf + chunk - 1) / chunk))) return 0;
        const int nchunk = (ns + chunk - 1) / chunk;
        densityPartKernel<<<dim3(g1(count, 128), nchunk), 128>>>(m_ao, m_X, ns, m_B, count, chunk, m_gga, m_dpart);
        return nchunk;
    }

    /// AO values of the block, X = phi P, per-point functional and coefficient vectors (mode 0: V_xc, 1: gradient).
    bool blockDensity(const double* dP, int begin, int count, int deriv, int mode)
    {
        const int n = m_nbf;
        const double one = 1.0, zero = 0.0;
        profile(-1);
        aoKernel<<<dim3(g1(count, 128), m_nshell), 128>>>(m_sh, m_pts, begin, count, deriv, n, m_B, m_ao, nullptr, nullptr,
                                                          nullptr, nullptr, 0);
        if (cudaGetLastError() != cudaSuccess) return false;
        profile(0);
        if (m_mgga) return metaDensity(dP, n, begin, count, mode);
        if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_ao, m_B, dP, n, &zero, m_X, m_B)
            != CUBLAS_STATUS_SUCCESS)
            return false;
        profile(1);
        const int nchunk = densityChunks(n, count);
        densityXCKernel<<<g1(count, 128), 128>>>(m_ao, m_X, n, m_B, count, begin, m_w, m_terms, m_gga, m_rho_min, mode, m_c0,
                                                 m_cx, m_cy, m_cz, m_exw, m_ecw, m_ne, m_used, m_edens, nullptr, 0, 0, m_dpart, nchunk);
        profile(2);
        return cudaGetLastError() == cudaSuccess;
    }

    /// Stage 6a: AO values of the block [begin, begin + count) (all functions), X = phi Pa (m_X), Xb = phi Pb (m_Xb),
    /// densitySpinKernel into the alpha (m_c*) and beta (m_b*) coefficient vectors. Claude Generated (Nov 2026).
    bool spinDensity(int begin, int count, int deriv, int mode)
    {
        const int n = m_nbf;
        const double one = 1.0, zero = 0.0;
        aoKernel<<<dim3(g1(count, 128), m_nshell), 128>>>(m_sh, m_pts, begin, count, deriv, n, m_B, m_ao, nullptr, nullptr,
                                                          nullptr, nullptr, 0);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_ao, m_B, m_P, n, &zero, m_X, m_B)
                != CUBLAS_STATUS_SUCCESS
            || cublasDgemm(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, n, n, &one, m_ao, m_B, m_Pb, n, &zero, m_Xb, m_B)
                != CUBLAS_STATUS_SUCCESS)
            return false;
        densitySpinKernel<<<g1(count, 128), 128>>>(m_ao, m_X, m_Xb, n, m_B, count, begin, m_w, m_terms, m_gga, m_rho_min, mode,
                                                   m_c0, m_cx, m_cy, m_cz, m_b0, m_bx, m_by, m_bz, m_exw, m_ecw, m_ne, m_used,
                                                   m_edens);
        return cudaGetLastError() == cudaSuccess;
    }

    /// WP12 stage 3: Xa = phi Pa, Xb = phi Pb (meta-GGA: the four planes each, one strided-batched GEMM per density),
    /// then densityPairKernel. ns columns (n or the kept functions of a group). Claude Generated (Oct 31 2026).
    bool pairDensity(const double* Pa, const double* Pb, int ns, int begin, int count, int mode)
    {
        const double one = 1.0, zero = 0.0;
        const long long plane = (long long)ns * m_B;
        const int nxp = m_mgga ? 4 : 1;
        if (cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, ns, ns, &one, m_ao, m_B, plane, Pa, ns, 0, &zero,
                                      m_X, m_B, plane, nxp) != CUBLAS_STATUS_SUCCESS
            || cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, ns, ns, &one, m_ao, m_B, plane, Pb, ns, 0,
                                         &zero, m_X2, m_B, plane, nxp) != CUBLAS_STATUS_SUCCESS)
            return false;
        densityPairKernel<<<g1(count, 128), 128>>>(m_ao, m_X, m_X2, ns, m_B, count, begin, m_w, m_terms, m_gga, m_mgga, m_rho_min,
                                                   mode, m_c0, m_cx, m_cy, m_cz, m_ct, m_d0, m_dx, m_dy, m_dz, m_dt, m_used,
                                                   m_edens);
        return cudaGetLastError() == cudaSuccess;
    }

    /// WP12 stage 3: AO values of group g, P and the second density (m_P, m_P2) gathered to the kept functions, the
    /// pair densities. Claude Generated (Oct 31 2026).
    bool groupPair(const Group& g, int deriv, int mode)
    {
        aoKernel<<<dim3(g1(g.count, 128), g.nsh), 128>>>(m_sh, m_pts, g.begin, g.count, deriv, g.ns, m_B, m_ao,
                                                         m_g_shells + g.sh_off, m_g_cols + g.sh_off, m_g_bstart + g.bstart_off,
                                                         m_g_mask + g.mask_off, g.nblk);
        gatherKernel<<<g1((size_t)g.ns * g.ns), 256>>>(m_P, m_nbf, m_g_idx + g.idx_off, g.ns, m_Ps);
        gatherKernel<<<g1((size_t)g.ns * g.ns), 256>>>(m_P2, m_nbf, m_g_idx + g.idx_off, g.ns, m_P2s);
        if (cudaGetLastError() != cudaSuccess) return false;
        return pairDensity(m_Ps, m_P2s, g.ns, g.begin, g.count, mode);
    }

    /// WP12 stage 3: AO values of the block [begin, begin + count) (all functions) and the pair densities of m_P, m_P2.
    bool blockPair(int begin, int count, int deriv, int mode)
    {
        aoKernel<<<dim3(g1(count, 128), m_nshell), 128>>>(m_sh, m_pts, begin, count, deriv, m_nbf, m_B, m_ao, nullptr, nullptr,
                                                          nullptr, nullptr, 0);
        if (cudaGetLastError() != cudaSuccess) return false;
        return pairDensity(m_P, m_P2, m_nbf, begin, count, mode);
    }

#if QMXC_INT8
    /// C_p = A_p B for p < planes (A_p: m x k, ld m_B, plane stride planeStrideA; B: k x n, ld ldb; C_p: ld ldc, plane stride
    /// planeStrideC) by the integer pipeline of ozSplitRows/ozSplitCols/ozCombine. Claude Generated (Dec 31, 2026).
    bool ozProductNN(const double* A, long long planeStrideA, int planes, int m, int k, const double* B, int ldb, int n, double* C,
                     int ldc, long long planeStrideC)
    {
        const int d = m_digits, kpad = (k + 31) / 32 * 32, m4 = (m + 3) / 4 * 4, n4 = (n + 3) / 4 * 4;
        const long long cs = (long long)m4 * n4, strideA = (long long)m_B * d * kpad;
        ozSplitRows<<<dim3((m4 + 31) / 32, planes), 256>>>(A, m_B, planeStrideA, m, k, kpad, d, m_oz_As, strideA, m_oz_ea, m_B, m4);
        ozSplitCols<<<n, 256>>>(B, ldb, 0, 1, n, k, kpad, d, m_oz_Bs, m_oz_eb, 1);
        const int one32 = 1, zero32 = 0;
        for (int g = 0; g < d; ++g)
            if (cublasGemmStridedBatchedEx(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, m4, n4, (g + 1) * kpad, &one32, m_oz_As, CUDA_R_8I,
                                           d * kpad, strideA, m_oz_Bs + (size_t)(d - 1 - g) * kpad, CUDA_R_8I, d * kpad, 0, &zero32,
                                           m_oz_C32 + (size_t)g * planes * cs, CUDA_R_32I, m4, cs, planes, CUBLAS_COMPUTE_32I,
                                           CUBLAS_GEMM_DEFAULT) != CUBLAS_STATUS_SUCCESS)
                return false;
        ozCombine<<<dim3(g1((size_t)m * n), planes), 256>>>(m_oz_C32, (size_t)planes * cs, (size_t)cs, d, m, n, m4, m_oz_ea, m_B,
                                                            m_oz_eb, C, ldc, planeStrideC, 0);
        return cudaGetLastError() == cudaSuccess;
    }

    /// The four-plane V_xc sum of metaVxcProduct needs int32 headroom: d slices x 4 m_B inner terms of at most 127^2.
    bool ozApplicableTN() const { return (double)m_digits * 4.0 * m_B * 16129.0 < 2.0e9; }

    /// W (ns x ns) (+)= sum_p A_p^T Y_p over four planes (A_p, Y_p: count x ns, ld m_B, plane stride planeStride); the planes are
    /// appended along the inner index. Claude Generated (Dec 31, 2026).
    bool ozProductTN(const double* A, const double* Y, long long planeStride, int count, int ns, double* W, bool accumulate)
    {
        const int d = m_digits, kpl = (count + 31) / 32 * 32, K = 4 * kpl, n4 = (ns + 3) / 4 * 4;
        const long long cs = (long long)n4 * n4;
        ozSplitCols<<<ns, 256>>>(A, m_B, planeStride, 4, ns, count, kpl, d, m_oz_As, m_oz_ea, 0);
        ozSplitCols<<<ns, 256>>>(Y, m_B, planeStride, 4, ns, count, kpl, d, m_oz_Bs, m_oz_eb, 1);
        const int one32 = 1, zero32 = 0;
        for (int g = 0; g < d; ++g)
            if (cublasGemmEx(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, n4, n4, (g + 1) * K, &one32, m_oz_As, CUDA_R_8I, d * K,
                             m_oz_Bs + (size_t)(d - 1 - g) * K, CUDA_R_8I, d * K, &zero32, m_oz_C32 + (size_t)g * cs, CUDA_R_32I, n4,
                             CUBLAS_COMPUTE_32I, CUBLAS_GEMM_DEFAULT) != CUBLAS_STATUS_SUCCESS)
                return false;
        ozCombine<<<dim3(g1((size_t)ns * ns), 1), 256>>>(m_oz_C32, (size_t)cs, 0, d, ns, ns, n4, m_oz_ea, 0, m_oz_eb, W, ns, 0,
                                                         accumulate ? 1 : 0);
        return cudaGetLastError() == cudaSuccess;
    }

    /// Buffers of the integer products for the largest block (X products and the four-plane sum share them).
    bool allocInt8(int digits)
    {
        m_digits = std::max(4, std::min(8, digits));
        const size_t ncol = (size_t)std::max(1, m_xcol), kx = (ncol + 31) / 32 * 32, n4 = (ncol + 3) / 4 * 4, B = (size_t)m_B;
        const size_t d = (size_t)m_digits;
        const size_t a_bytes = std::max(4 * B * d * kx, n4 * d * 4 * B), b_bytes = std::max(n4 * d * kx, n4 * d * 4 * B);
        const size_t c_ints = std::max(4 * d * B * n4, d * n4 * n4);
        m_oz_As = nullptr; m_oz_Bs = nullptr; m_oz_ea = nullptr; m_oz_eb = nullptr; m_oz_C32 = nullptr;
        const bool ok = alloc(&m_oz_As, a_bytes) && alloc(&m_oz_Bs, b_bytes) && alloc(&m_oz_ea, std::max(4 * B, n4))
            && alloc(&m_oz_eb, n4) && alloc(&m_oz_C32, c_ints);
        return ok;
    }
#endif

    /// Meta-GGA (WP11 stage 3): [X, DP_x, DP_y, DP_z] = [phi, d_x phi, d_y phi, d_z phi] P (one strided-batched
    /// GEMM over the four consecutive AO planes, P (ns x ns) shared), then the per-point functional with tau.
    /// ns = columns of the block (n, or the kept functions of a screened group). Claude Generated (Oct 2026).
    bool metaDensity(const double* P, int ns, int begin, int count, int mode)
    {
        const double one = 1.0, zero = 0.0;
        const long long plane = (long long)ns * m_B;
        if (useOrbitals(ns, mode)) {  // orbital products: Psi = [phi, d_k phi] Wg, r columns per plane
            const int r = m_orb_r;
            const double* Wg = nullptr;
            if (ns == m_nbf && m_groups.empty())
                Wg = m_Wf;
            else {
                gatherRowsKernel<<<g1((size_t)ns * r), 256>>>(m_Wf, m_nbf, m_orb_idx, ns, r, m_Wg);
                Wg = m_Wg;
            }
#if QMXC_INT8
            if (m_int8) {
                if (!ozProductNN(m_ao, plane, 4, count, ns, Wg, ns, r, m_X, m_B, (long long)r * m_B)) return false;
            } else
#endif
            if (cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, r, ns, &one, m_ao, m_B, plane, Wg, ns, 0,
                                          &zero, m_X, m_B, (long long)r * m_B, 4) != CUBLAS_STATUS_SUCCESS)
                return false;
            profile(1);
            densityXCMetaKernel<<<g1(count, 128), 128>>>(m_X, m_X, r, m_B, count, begin, m_w, m_terms, m_rho_min, mode, m_c0, m_cx,
                                                         m_cy, m_cz, m_ct, m_exw, m_ecw, m_ne, m_used, m_edens);
            profile(2);
            return cudaGetLastError() == cudaSuccess;
        }
        if (m_low) {
            if (!blockProduct(CUBLAS_OP_N, count, ns, ns, m_ao, P, ns, 4, m_X, m_B)) return false;
#if QMXC_INT8
        } else if (m_int8) {
            if (!ozProductNN(m_ao, plane, 4, count, ns, P, ns, ns, m_X, m_B, plane)) return false;
#endif
        } else if (cublasDgemmStridedBatched(m_cublas, CUBLAS_OP_N, CUBLAS_OP_N, count, ns, ns, &one, m_ao, m_B, plane, P, ns, 0,
                                             &zero, m_X, m_B, plane, 4) != CUBLAS_STATUS_SUCCESS)
            return false;
        profile(1);
        densityXCMetaKernel<<<g1(count, 128), 128>>>(m_ao, m_X, ns, m_B, count, begin, m_w, m_terms, m_rho_min, mode, m_c0, m_cx,
                                                     m_cy, m_cz, m_ct, m_exw, m_ecw, m_ne, m_used, m_edens);
        profile(2);
        return cudaGetLastError() == cudaSuccess;
    }

    /// Meta-GGA V_xc of one block: Wb (ns x ns) (+)= phi^T Y + sum_k (d_k phi)^T diag(ct) (d_k phi), ct = w v_tau / 4
    /// (densityXCMetaKernel mode 0; Y in plane 0 of m_Y from combineKernel, the planes ct d_k phi from
    /// combineTauKernel): four DGEMMs accumulated in fixed order on one stream. A strided-batched GEMM into scratch
    /// plus a sum was 3x slower on the RTX 5090 (benzene 150x974: 9.2 s instead of 3.1 s for 13 builds).
    /// Claude Generated (Oct 2026).
    bool metaVxcProduct(int ns, int count, double* Wb, bool accumulate, const double* ct = nullptr)
    {
        const double one = 1.0, zero = 0.0;
        const size_t plane = (size_t)ns * m_B;
        combineTauKernel<<<g1(3 * plane), 256>>>(m_ao, ns, m_B, count, ct ? ct : m_ct, m_Y);
        if (m_low && !accumulate) {  // early SCF steps (setFP32): as blockProduct, the four terms summed in FP32 (Dec 2026)
            const float onef = 1.0f, zerof = 0.0f;
            for (int k = 0; k < 4; ++k) {
                castKernel<double, float><<<g1(plane), 256>>>(m_ao + k * plane, m_fA, (long long)plane);
                castKernel<double, float><<<g1(plane), 256>>>(m_Y + k * plane, m_fB, (long long)plane);
                if (cublasSgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, ns, ns, count, &onef, m_fA, m_B, m_fB, m_B, k == 0 ? &zerof : &onef,
                                m_fC, ns) != CUBLAS_STATUS_SUCCESS)
                    return false;
            }
            castKernel<float, double><<<g1((size_t)ns * ns), 256>>>(m_fC, Wb, (long long)ns * ns);
            return cudaGetLastError() == cudaSuccess;
        }
#if QMXC_INT8
        if (m_int8 && ozApplicableTN()) return ozProductTN(m_ao, m_Y, (long long)plane, count, ns, Wb, accumulate);
#endif
        for (int k = 0; k < 4; ++k)
            if (cublasDgemm(m_cublas, CUBLAS_OP_T, CUBLAS_OP_N, ns, ns, count, &one, m_ao + k * plane, m_B, m_Y + k * plane, m_B,
                            (k == 0 && !accumulate) ? &zero : &one, Wb, ns) != CUBLAS_STATUS_SUCCESS)
                return false;
        return cudaGetLastError() == cudaSuccess;
    }

    /// CURCUMA_QM_GPU_XC_PROFILE=1: synchronise after each stage and accumulate its time (stage -1 = start mark);
    /// printed by stats(). Diagnostic only, the numbers do not change.
    void profile(int stage)
    {
        if (!m_prof_on) return;
        cudaDeviceSynchronize();
        const auto t = std::chrono::steady_clock::now();
        if (stage >= 0 && stage < 5) m_prof[stage] += std::chrono::duration<double, std::milli>(t - m_prof_t).count();
        m_prof_t = t;
    }

    /// E_x, E_c, N, points used over the whole grid (fixed chunks), synchronous download.
    bool energySums(qmint::QMGpuXCScalars& out)
    {
        chunkSumKernel<<<m_nchunk, kChunk>>>(m_exw, m_ecw, m_ne, m_used, m_npts, m_part);
        finalSumKernel<<<1, 256>>>(m_part, m_nchunk, 4, m_red);
        double r[4];
        if (cudaGetLastError() != cudaSuccess || cudaMemcpy(r, m_red, sizeof r, cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        out.ex = r[0];
        out.ec = r[1];
        out.nelec = r[2];
        out.points_used = (long long)(r[3] + 0.5);
        return true;
    }

    /// Becke weight derivative contracted with m_edens (energy density of the last gradient(), or the host f of
    /// weightGradient()); adds into g. G = 4 virtual blocks per SM (fixed: the summation order does not depend on
    /// the free memory), launched in waves of as many blocks as fit 50 % of the free memory (2 natoms^2 + 8 natoms
    /// doubles each); fails only when not even one block fits. Claude Generated (Oct 2026: no natoms limit).
    bool weightGradientDevice(double* g)
    {
        const size_t nn = (size_t)m_na * m_na, nt = (size_t)m_na * (m_na - 1) / 2;
        const size_t per_block = nn + 2 * nt + 8 * (size_t)m_na;
        const int G = std::max(1, std::min(4 * m_sms, m_npts));
        size_t free_b = 0, total_b = 0;
        cudaMemGetInfo(&free_b, &total_b);
        const double bgrad_b = 8.0 * (double)G * m_na * 3;
        const double avail = 0.5 * (double)free_b - bgrad_b;
        const int Gw = (int)std::min<double>(G, std::floor(avail / (8.0 * (double)per_block)));
        if (Gw < 1) return false;
        double *scratch = nullptr, *bg = nullptr;
        if (cudaMalloc(&scratch, (size_t)Gw * per_block * sizeof(double)) != cudaSuccess) return false;
        if (cudaMalloc(&bg, (size_t)G * m_na * 3 * sizeof(double)) != cudaSuccess) {
            cudaFree(scratch);
            return false;
        }
        cudaMemset(bg, 0, (size_t)G * m_na * 3 * sizeof(double));
        int waves = 0;
        const int rounds = (m_npts + G - 1) / G;
        // Intel: a kernel that runs for seconds cannot be preempted, and the xe driver resets the engine (640 ms) as soon as a
        // second process uses the card. 1410 atoms: about 50 ms per point of a block, so launches of at most 2 points there.
        const int step = kWgradPairsPerLaunch > 0 ? (int)std::max(1.0, std::min((double)rounds, kWgradPairsPerLaunch / (double)nn)) : rounds;
        for (int v0 = 0; v0 < G; v0 += Gw, ++waves)
            for (int r0 = 0; r0 < rounds; r0 += step)
                weightGradKernel<<<std::min(Gw, G - v0), 128>>>(m_pts, m_qw, m_patom, m_edens, m_npts, m_na, m_axyz, m_invd, m_aadj,
                                                                m_stratmann, G, v0, r0, std::min(rounds, r0 + step), per_block, scratch, bg);
        std::vector<double> h((size_t)G * m_na * 3);
        const bool ok = cudaGetLastError() == cudaSuccess
            && cudaMemcpy(h.data(), bg, h.size() * sizeof(double), cudaMemcpyDeviceToHost) == cudaSuccess;
        cudaFree(scratch);
        cudaFree(bg);
        m_wgrad_G = G;
        m_wgrad_waves = waves;
        m_wgrad_scratch_mb = 8.0 * ((double)Gw * per_block + (double)G * m_na * 3) / 1.0e6;
        if (!ok) return false;
        for (int b = 0; b < G; ++b)
            for (int k = 0; k < 3 * m_na; ++k) g[k] += h[(size_t)b * m_na * 3 + k];
        return true;
    }

    template <typename T>
    bool alloc(T** p, size_t count)
    {
        if (cudaMalloc(p, count * sizeof(T)) != cudaSuccess) { *p = nullptr; return false; }
        m_owned.push_back(*p);
        m_bytes += count * sizeof(T);
        return true;
    }
    template <typename T>
    bool up(T** p, const T* host, size_t count)
    {
        if (!host) return alloc(p, count) && cudaMemset(*p, 0, count * sizeof(T)) == cudaSuccess;
        return alloc(p, count) && cudaMemcpy(*p, host, count * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
    }

    cublasHandle_t m_cublas = nullptr;
    int m_emu_bits = 44;       // mantissa bits of the emulation
    bool m_emulated = false;   // FP64 products of V_xc emulated (-qm.gpu_xc_emulation)
    int m_cc_major = 0;
    bool m_int8 = false;       // own integer-tensor-core products (-qm.gpu_xc_int8)
    int m_digits = 8;          // 7-bit digits per operand of those products
    int8_t *m_oz_As = nullptr, *m_oz_Bs = nullptr;
    int *m_oz_ea = nullptr, *m_oz_eb = nullptr, *m_oz_C32 = nullptr;
    std::vector<void*> m_owned;
    std::vector<int> m_bf_atom;
    DevShells m_sh{};
    DevTerms m_terms;
    int m_nbf = 0, m_npts = 0, m_na = 0, m_gga = 0, m_nshell = 0, m_stratmann = 0, m_B = 0, m_nder = 4, m_nchunk = 0, m_sms = 16;
    double m_rho_min = 0.0;
    double *m_pts = nullptr, *m_w = nullptr, *m_qw = nullptr, *m_axyz = nullptr, *m_invd = nullptr, *m_aadj = nullptr;
    int *m_patom = nullptr, *m_aoff = nullptr;
    double *m_exw = nullptr, *m_ecw = nullptr, *m_ne = nullptr, *m_used = nullptr, *m_edens = nullptr, *m_part = nullptr,
           *m_red = nullptr, *m_P = nullptr, *m_V = nullptr, *m_W = nullptr, *m_gfun = nullptr, *m_gpts = nullptr, *m_ao = nullptr,
           *m_X = nullptr, *m_Y = nullptr, *m_ZP = nullptr, *m_c0 = nullptr, *m_cx = nullptr, *m_cy = nullptr, *m_cz = nullptr,
           *m_spoint = nullptr;
    // orbital products (Dec 30, 2026): P = Wf Wf^T, r = m_orb_r columns (0 = off), Wg = gathered rows of one group
    double *m_Wf = nullptr, *m_Wg = nullptr;
    int m_orb_r = 0, m_orb_rmax = 0, m_xcol = 0, m_factor_r = 0;
    const int* m_orb_idx = nullptr;
    double* m_dpart = nullptr;  // chunk sums of densityPartKernel
    int m_mgga = 0;          // meta-GGA (WP11 stage 3): m_X has 4 planes, m_ct the per-point v_tau coefficient
    double* m_ct = nullptr;
    double* m_ctb = nullptr;  // open-shell meta-GGA: v_tau coefficient of the beta spin (m_ct holds alpha)
    // double-hybrid gradient (WP12 stage 3): second density planes, dZ, D or P2 (full and gathered), directional
    // coefficients
    int m_fxc = 0;
    double *m_X2 = nullptr, *m_Y2 = nullptr, *m_P2 = nullptr, *m_P2s = nullptr, *m_d0 = nullptr, *m_dx = nullptr,
           *m_dy = nullptr, *m_dz = nullptr, *m_dt = nullptr;
    int m_nfxc = 0, m_nresp = 0;
    // open shell (stage 6a): beta density, its W and V, X and ZP planes, coefficient vectors
    int m_spin = 0;
    double *m_Pb = nullptr, *m_Wb = nullptr, *m_Vb = nullptr, *m_Xb = nullptr, *m_ZPb = nullptr, *m_b0 = nullptr,
           *m_bx = nullptr, *m_by = nullptr, *m_bz = nullptr;
    double m_t_fxc = 0.0, m_t_resp = 0.0;
    size_t m_bytes = 0;
    double* m_ao_cache = nullptr;       // planAOCache
    size_t m_cache_bytes = 0;
    float *m_fA = nullptr, *m_fB = nullptr, *m_fC = nullptr;   // blockProduct
    bool m_low = false;
    double m_cache_share = 0.0;
    int m_nlow = 0;
    // incremental V_xc (Jan 2027): reference per point (8 npts), its W and P, dP; m_ref_now / m_incr are set per build
    int m_fp32_ratio = 0;   // FP32:FP64 rate of the card
    double m_incr_thr = 0.0;
    double* m_ref = nullptr;
    double* m_ref_now = nullptr;
    double* m_Wref = nullptr;
    double* m_Pref = nullptr;
    double* m_D = nullptr;
    std::vector<double> m_hD;
    bool m_ref_valid = false;
    int m_incr = 0, m_nincr = 0;
    int m_cache_groups = 0;
    bool m_cache_planned = false;
    double m_max_device_mb = 0.0;
    // AO screening (groups on the host, shell/column/function lists on the device)
    std::vector<Group> m_groups;
    std::vector<int> m_h_shells, m_h_cols, m_h_idx, m_h_bstart;
    std::vector<unsigned char> m_h_mask;
    int *m_g_shells = nullptr, *m_g_cols = nullptr, *m_g_idx = nullptr, *m_g_bstart = nullptr;
    unsigned char* m_g_mask = nullptr;
    double *m_Ps = nullptr, *m_Ws = nullptr;
    int m_group_max = 0, m_sub_max = 0;
    double m_kept_frac = 1.0;
    int m_wgrad_G = 0, m_wgrad_waves = 0;
    double m_wgrad_scratch_mb = 0.0;
    int m_nvxc = 0, m_ngrad = 0;
    double m_t_vxc = 0.0, m_t_grad = 0.0, m_t_wgrad = 0.0;
    std::string m_name = "cuda";
    bool m_prof_on = std::getenv("CURCUMA_QM_GPU_XC_PROFILE") != nullptr;
    double m_prof[5] = { 0, 0, 0, 0, 0 };
    std::chrono::steady_clock::time_point m_prof_t = std::chrono::steady_clock::now();
};

void setWhyXC(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

}  // namespace

// Device XC object (QMGpuXC*) for one geometry, or nullptr with a reason. Claude Generated (Oct 2026, GPU KS-DFT).
// Renamed from _create_qm_xc with the changed vtable (weightGradient) and the appended screening fields, then from
// _create_qm_xc_screen with the appended meta-GGA flag (WP11 stage 3), then from _create_qm_xc_mgga with the appended
// fxc flag and the vtable entries fxc/responseGradient (WP12 stage 3), then from _create_qm_xc_fxc with the appended
// spin flag and the vtable entries vxcSpin/gradientSpin (stage 6a): an old host never hands a short setup to it.
extern "C" void* curcuma_cuda_create_qm_xc_spin(const qmint::QMGpuXCSetup* s, int device, char* why, int whylen)
{
    if (!s) { setWhyXC(why, whylen, "no setup"); return nullptr; }
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess) { setWhyXC(why, whylen, "cudaSetDevice failed"); return nullptr; }
    auto x = std::make_unique<QmGpuXCCuda>();
    std::string err;
    if (!x->init(*s, device, err)) {
        cudaGetLastError();
        setWhyXC(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmint::QMGpuXC*>(x.release());
}
