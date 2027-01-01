/*
 * < HIP two-electron part of the analytic RHF/UHF gradient of the native QM engine (Q-G7) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Nov 2026, QM ROCm WP4, docs/QM_ROCM_WP.md): HIP mirror of cuda/qm_gpu_grad.cu
// (RHF and, since stage 6a, UHF two-electron gradient). Kernels, launch shapes, class order, stream
// assignment, screening and the shared-memory budget are the CUDA ones. Changed:
//   * hip* runtime names, namespace qmhip for the WP1/WP2 headers, device name via qmhip::deviceName
//     ("rocm:<name>"), multiprocessor count via qmhip::computeUnits (16 on the RX 9060 XT, see WP0);
//   * the warp reduction uses __shfl_down(v, off) (width = warpSize) instead of
//     __shfl_down_sync(0xffffffff, v, off): HIP's *_sync forms take a 64-bit mask. All 32 lanes of a
//     group are active at the reduction (the quartet test is uniform per warp/block), as on CUDA;
//   * gsync<32> is __syncwarp() and a "warp" is 32 threads: one wavefront only on wave32 (the plugin
//     accepts RDNA only, see qm_hip_common.hiph).
// No __d*_rn / __fma_rn intrinsics in the CUDA file, so the default contraction (FMA) applies as on
// nvcc (--fmad=true). File names in the original description below refer to the CUDA originals.
//
// Original (CUDA) description, Claude Generated (Oct 2026, Q-G7 of docs/QM_GPU_ROADMAP.md).
//
// Device counterpart of qmint::gradientTwoElectron (qm_integrals.cpp):
//
//   g_X = 1/2 sum_{mnls} D_mnls d(mn|ls)/dX,   D_mnls = P_mn P_ls - 1/4 (P_ml P_ns + P_ms P_nl)
//
// over canonical shell quartets (pair i <= pair j) only, each weighted with
// f = 1/2 (A!=B ? 2:1)(C!=D ? 2:1)(i!=j ? 2:1); per quartet the derivatives on the centres of A, B
// and C are evaluated, the one on D follows from translational invariance d/dD = -(d/dA+d/dB+d/dC);
// quartets whose four shells sit on one atom contribute nothing and are skipped. All of this is the
// CPU scheme. Integral-direct: every derivative integral is contracted with D at once, nothing of
// size n^4 exists; device memory is P and Pmax (O(n^2)) plus the pair tables.
//
// Derivative integrals (Helgaker, Jorgensen, Olsen ch. 9; McMurchie, Davidson, J. Comput. Phys. 26,
// 218 (1978)): the centre derivative of a cartesian Gaussian is
//   d/dA_x [x_A^l e^{-a r_A^2}] = 2a x_A^{l+1} e^{..} - l x_A^{l-1} e^{..},
// so with Hermite tables built one step higher on both shells of a pair (host:
// qmint::buildEriGradGpuTables) a derivative is an ordinary McMurchie-Davidson sum with a modified
// one-dimensional bra Hermite coefficient, e.g. for d/dA_x
//   E'_t = 2 alpha E_t^{i+1,j} - i E_t^{i-1,j}      (t <= i+j+1, y and z unchanged).
//
// Contraction order (the density is folded in as early as possible, cf. the ket-first contraction of
// the CPU ERI kernel shellQuartet):
//   1. per shell quartet: D_abcd for all component quartets;
//   2. per ket primitive pair: Dket_ab(tau,nu,phi) = sum_cd D_abcd c_c c_d (-1)^(tau+nu+phi)
//      E^cd_tau E^cd_nu E^cd_phi   (ket Hermite simplex tau+nu+phi <= LC+LD);
//   3. per primitive quartet: R^0 on the simplex t+u+v <= L = LA+LB+LC+LD+1, and for every bra
//      component pair ab and bra Hermite index (t,u,v) with t+u+v <= LA+LB+1
//        K_ab(t,u,v) = sum_{tau nu phi} Dket_ab(tau,nu,phi) R_{t+tau,u+nu,v+phi},
//      contracted with c_a c_b and the modified bra coefficients into dE/dA and dE/dB;
//   4. the same routine with bra and ket swapped, (CD|AB), gives dE/dC.
// The CPU builds h(c', d) blocks for every reachable ket power instead; same sums, regrouped.
//
// Work decomposition: one launch per pair-class combination (X, Y) over the rectangle
// pairs(X) x pairs(Y), the non-canonical half returns at once (as Q-G3), grid-stride loops, one warp
// per shell quartet (D, Dket and the R^n level buffers in shared memory, warp-shuffle reduction).
// Per orientation the warp works in one of two modes:
//   entry mode      primitive quartets in sequence, lanes over the Dket and the bra entries;
//   primitive mode  when the bra has fewer than 32 Hermite entries (s and sp-type bras): Dket of
//                   every ket primitive pair at once, then lanes over the primitive quartets, each
//                   lane with its own R^0 in thread-local memory (benzene 233 -> 173 ms kernels).
// (A thread-per-quartet kernel for the small classes was slower than both and was removed.)
// Accumulation per block in shared memory (FP64 shared atomics) up to 400 atoms, then FP64 atomicAdd
// into the global gradient; the last bits depend on the schedule. Screening: density-weighted
// shell-quartet screen with the threshold passed by the caller (0 = every quartet, i.e. exactly the
// CPU quartet set); no primitive screening (the CPU gradient has none). Shells s to g (L <= 4, stage 6b:
// f/g classes with L > 9 use the larger sF layout, f/g classes with much work per quartet the block kernel
// grad2eBlockKernel); the derivatives reach one order higher through the raised tables. Opt-in
// CURCUMA_QM_GPU_GRAD_MD_F=1 (Dec 31, 2026): fixed lane-per-quartet kernels for part of the classes with
// exactly one f shell (section "Fixed kernels" below). Diagnostic:
// CURCUMA_QM_GPU_GRAD_PROFILE=1 serialises the class launches and appends per-class times to stats().

#include "qm_hip_eri_kernels.hiph"  // DevTables, boysDev, uploadCommonTables, upload, setWhy (WP1)
#include "qm_hip_eri_generic.hiph"  // stage 6b: maxShellL, pairClassBase (WP2)
#include "qm_hip_common.hiph"         // deviceName, computeUnits, memInfo
#include "qm_hip_direct_md_impl.hiph"   // sfor, nSim, Tuv, tuvOf (fixed one-f kernels, Dec 2026)
#include "../qm_gpu_grad_backend.h"

#include <hip/hip_runtime.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

__host__ __device__ inline int nsimplex(int L) { return L < 0 ? 0 : (L + 1) * (L + 2) * (L + 3) / 6; }

// primitive mode (lanes over primitive quartets): thread-local R^0 simplex, L <= 5
constexpr int kPrimNS = 56;
constexpr int kMaxWarpsPerBlock = 4;
constexpr int kSharedGradMaxAtoms = 400;          // 9.6 KB; above: global atomics directly
constexpr size_t kSharedBudget = 46 * 1024;       // stay below the 48 KB default (no opt-in)

struct GradArgs {
    const int* sh_atom;
    const double *pp_ea, *pp_eb;  // primitive exponents of the two shells of a primitive pair
    const double* P;              // cartesian density, n x n
    const double* Pmax;           // nshell x nshell
    double thr;                   // density-weighted screening threshold (0 = none)
    double kx;                    // exchange weight (1 = RHF, 0 = pure DFT, 0.2 = B3LYP; Oct 2026)
    const double *Pa, *Pb;        // stage 6a (UHF): spin densities, nullptr = closed shell; P then holds Pa + Pb
    const double* Smax;           // stage 6a: max(|Pa|, |Pb|) per shell block
    int natoms;
    double* grad;                 // natoms x 3
    unsigned long long* counter;
    const int *rb, *rk;           // pair lists of the two classes
    long long nk, nq;             // rectangle: nq = |rb| * nk
    int LA, LB, LC, LD, L;        // L = LA+LB+LC+LD+1
    int NS, ndq, ndket, per_warp; // simplex(L), D block, Dket, doubles per warp
    bool prim1, prim2;            // orientation (AB|CD) / (CD|AB) in primitive mode
    bool shared_grad;
};

template <int GS>
__device__ inline void gsync()
{
    if constexpr (GS > 32) __syncthreads();  // stage 6b: block per quartet (grad2eBlockKernel)
    else if constexpr (GS > 1) __syncwarp();
}

/// Hermite index tables for degree <= L, built once per block. M[k] = (t,u,v) packed t|u<<8|v<<16,
/// ordered by degree t+u+v (so the simplex of degree <= m is the prefix of length nsimplex(m));
/// map[(t*s+u)*s+v] = k (s = L+1).
__device__ void buildHermiteMaps(int L, short* map, int* M)
{
    const int s = L + 1, s3 = s * s * s;
    for (int idx = threadIdx.x; idx < s3; idx += blockDim.x) {
        const int t = idx / (s * s), u = (idx / s) % s, v = idx % s;
        const int deg = t + u + v;
        if (deg > L) { map[idx] = -1; continue; }
        const int k = nsimplex(deg - 1) + t * (deg + 1) - t * (t - 1) / 2 + u;
        map[idx] = (short)k;
        M[k] = t | (u << 8) | (v << 16);
    }
}

/// Shell quartet of rectangle element q, or false (non-canonical half, one-atom quartet, screened).
/// canonical = false (fixed one-f kernels, Dec 2026): every element of the rectangle of two different classes.
__device__ inline bool gradQuartet(const DevTables& d, const GradArgs& g, long long q, int& i, int& j, bool canonical = true)
{
    i = g.rb[q / g.nk];
    j = g.rk[q % g.nk];
    if (canonical && i > j) return false;
    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
    const int aA = g.sh_atom[A];
    if (aA == g.sh_atom[B] && aA == g.sh_atom[C] && aA == g.sh_atom[D]) return false;
    if (g.thr > 0.0 && g.Pa) {  // stage 6a: bound of the UHF weight
        const int ns = d.nshell;
        const double bound = g.Pmax[A * ns + B] * g.Pmax[C * ns + D]
            + g.kx * (g.Smax[A * ns + C] * g.Smax[B * ns + D] + g.Smax[A * ns + D] * g.Smax[B * ns + C]);
        if (d.pr_schwarz[i] * d.pr_schwarz[j] * bound < g.thr) return false;
    } else if (g.thr > 0.0) {
        const int ns = d.nshell;
        const double bound = g.kx == 1.0
            ? g.Pmax[A * ns + B] * g.Pmax[C * ns + D]
                + 0.25 * (g.Pmax[A * ns + C] * g.Pmax[B * ns + D] + g.Pmax[A * ns + D] * g.Pmax[B * ns + C])
            : g.Pmax[A * ns + B] * g.Pmax[C * ns + D]
                + 0.25 * g.kx * (g.Pmax[A * ns + C] * g.Pmax[B * ns + D] + g.Pmax[A * ns + D] * g.Pmax[B * ns + C]);
        if (d.pr_schwarz[i] * d.pr_schwarz[j] * bound < g.thr) return false;
    }
    return true;
}

/// R^0_{tuv} (t+u+v <= L, stored at map positions) of one primitive quartet (bra pair pb, ket pair
/// pk), same recursion as buildR0Simplex (base (-2 rho)^n F_n(T), z before y before x). GS = 1:
/// in place in Rw (higher degrees first); GS = 32: two level buffers Rw, Rw + NS, result in Rw.
/// sF: F[0..L], (-2 rho)^n at sF + SFB, W at sF + 2 SFB..2 SFB+2, prefactor at sF + 2 SFB + 3 (sfSize).
/// SFB = 10 (L <= 9: every s/p/d class, the layout of before); SFB = 20 for the f/g classes with L > 9
/// (stage 6b, Nov 2026).
__host__ __device__ constexpr int sfSize(int SFB) { return 2 * SFB + 4; }
template <int GS, int SFB = 10>
__device__ void buildR(const DevTables& d, int pb, int pk, int L, int NS, int lane, const int* M, const short* map,
                       double* Rw, double* sF)
{
    const int s = L + 1;
    gsync<GS>();  // every lane is done with the previous R and sF
    if (lane == 0) {
        const double p = d.pp_p[pb], q = d.pp_p[pk];
        const double rho = p * q / (p + q);
        const double Wx = d.pp_P[3 * pb] - d.pp_P[3 * pk];
        const double Wy = d.pp_P[3 * pb + 1] - d.pp_P[3 * pk + 1];
        const double Wz = d.pp_P[3 * pb + 2] - d.pp_P[3 * pk + 2];
        boysDev(L, rho * (Wx * Wx + Wy * Wy + Wz * Wz), sF, d);
        double* bp = sF + SFB;
        bp[0] = 1.0;
        for (int m = 1; m <= L; ++m) bp[m] = bp[m - 1] * (-2.0 * rho);
        sF[2 * SFB] = Wx;
        sF[2 * SFB + 1] = Wy;
        sF[2 * SFB + 2] = Wz;
        sF[2 * SFB + 3] = d.pref / (p * q * sqrt(p + q));
        if constexpr (GS > 1) Rw[(L & 1) * NS] = bp[L] * sF[L];
        else Rw[0] = bp[L] * sF[L];
    }
    gsync<GS>();
    const double Wx = sF[2 * SFB], Wy = sF[2 * SFB + 1], Wz = sF[2 * SFB + 2];
    auto rec = [&](const double* c, int k) {
        const int tv = M[k];
        const int t = tv & 255, u = (tv >> 8) & 255, v = tv >> 16;
        if (v > 0) return (v >= 2 ? (v - 1) * c[map[(t * s + u) * s + v - 2]] : 0.0) + Wz * c[map[(t * s + u) * s + v - 1]];
        if (u > 0) return (u >= 2 ? (u - 1) * c[map[(t * s + u - 2) * s + v]] : 0.0) + Wy * c[map[(t * s + u - 1) * s + v]];
        return (t >= 2 ? (t - 1) * c[map[((t - 2) * s + u) * s + v]] : 0.0) + Wx * c[map[((t - 1) * s + u) * s + v]];
    };
    if constexpr (GS == 1) {
        for (int lv = L - 1; lv >= 0; --lv) {
            for (int k = nsimplex(L - lv) - 1; k >= 1; --k) Rw[k] = rec(Rw, k);  // reads lower degrees (level lv+1)
            Rw[0] = sF[SFB + lv] * sF[lv];
        }
    } else {
        for (int lv = L - 1; lv >= 0; --lv) {
            const double* c = Rw + ((lv + 1) & 1) * NS;
            double* x = Rw + (lv & 1) * NS;
            const int top = nsimplex(L - lv);
            for (int k = lane; k < top; k += GS) x[k] = (k == 0) ? sF[SFB + lv] * sF[lv] : rec(c, k);
            gsync<GS>();
        }
    }
}

/// Bra-centre derivatives of one orientation (bra pair pi, ket pair pj), steps 2 and 3 of the
/// header: acc[0..2] += sum D d(ab|cd)/dA_k, and with BOTH acc[3..5] += ... /dB_k (A, B = shells of
/// pi). Dq holds D for (AB|CD) of the quartet as [ab][cd]; `transposed` = this orientation is (CD|AB).
template <int GS, bool BOTH, int SFB = 10>
__device__ void orientationGrad(const DevTables& d, const GradArgs& g, int pi, int pj, const double* Dq, bool transposed,
                                bool prim_mode, const int* M, const short* map, double* Rw, double* sF, double* Dket,
                                int lane, double acc[6])
{
    const int A = d.pr_A[pi], B = d.pr_B[pi], C = d.pr_A[pj], D = d.pr_B[pj];
    const int La = transposed ? g.LC : g.LA, Lb = transposed ? g.LD : g.LB;
    const int Lc = transposed ? g.LA : g.LC, Ld = transposed ? g.LB : g.LD;
    const int nB = d.sh_ncomp[B], nD = d.sh_ncomp[D];
    const int nBra = d.sh_ncomp[A] * nB, nKet = d.sh_ncomp[C] * nD;
    const int npA = d.sh_nprim[A], npB = d.sh_nprim[B], npC = d.sh_nprim[C], npD = d.sh_nprim[D];
    const double *cA = d.coef + d.sh_coef_off[A], *cB = d.coef + d.sh_coef_off[B];
    const double *cC = d.coef + d.sh_coef_off[C], *cD = d.coef + d.sh_coef_off[D];
    const int *lA = d.lmn + d.sh_lmn_off[A], *lB = d.lmn + d.sh_lmn_off[B];
    const int *lC = d.lmn + d.sh_lmn_off[C], *lD = d.lmn + d.sh_lmn_off[D];
    // raised Hermite tables: E[t][i][j], i <= L+1, j <= L+1, t <= Li+Lj+2
    const int sAB_t = (La + 2) * (Lb + 2), sAB_i = Lb + 2, szAB = (La + Lb + 3) * sAB_t;
    const int sCD_t = (Lc + 2) * (Ld + 2), sCD_i = Ld + 2, szCD = (Lc + Ld + 3) * sCD_t;
    const int L = g.L, s = L + 1;
    const int NSK = nsimplex(Lc + Ld), NSB1 = nsimplex(La + Lb + 1);
    const int pb0 = d.pr_prim_off[pi], nbp = d.pr_nprim[pi];
    const int pk0 = d.pr_prim_off[pj], nkp = d.pr_nprim[pj];

    // step 2 for one entry: Dket_ab(h) = sum_cd D_abcd c_c c_d (-1)^|h| E^cd_tau E^cd_nu E^cd_phi
    auto dketEntry = [&](int pk, int ab, int k) {
        const int ic = d.pp_ia[pk], id = d.pp_ib[pk];
        const double* Ecd = d.E + d.pp_E_off[pk];
        const int tv = M[k];
        const int tau = tv & 255, nu = (tv >> 8) & 255, ph = tv >> 16;
        double sum = 0.0;
        for (int cd = 0; cd < nKet; ++cd) {
            const int c = cd / nD, dd = cd % nD;
            const int* lc = lC + 3 * c;
            const int* ld = lD + 3 * dd;
            if (tau > lc[0] + ld[0] || nu > lc[1] + ld[1] || ph > lc[2] + ld[2]) continue;
            const double dv = transposed ? Dq[cd * nBra + ab] : Dq[ab * nKet + cd];
            sum += dv * cC[c * npC + ic] * cD[dd * npD + id] * Ecd[tau * sCD_t + lc[0] * sCD_i + ld[0]]
                 * Ecd[szCD + nu * sCD_t + lc[1] * sCD_i + ld[1]] * Ecd[2 * szCD + ph * sCD_t + lc[2] * sCD_i + ld[2]];
        }
        return ((tau + nu + ph) & 1) ? -sum : sum;
    };
    // step 3 for one bra entry (ab, (t,u,v) = M[k1]) of one primitive quartet
    auto braEntry = [&](int pb, const double* R, double pref, const double* Dk, int ab, int k1) {
        const double alpha2 = 2.0 * g.pp_ea[pb], beta2 = 2.0 * g.pp_eb[pb];
        const int ia = d.pp_ia[pb], ibb = d.pp_ib[pb];
        const double* Eab = d.E + d.pp_E_off[pb];
        const int a = ab / nB, b = ab % nB;
        const int tv = M[k1];
        const int tuv[3] = { tv & 255, (tv >> 8) & 255, tv >> 16 };
        const int* la = lA + 3 * a;
        const int* lb = lB + 3 * b;
        double ev[3], dA[3], dB[3];
#pragma unroll
        for (int x = 0; x < 3; ++x) {
            const double* Ex = Eab + x * szAB + tuv[x] * sAB_t;
            const int i = la[x], j = lb[x];
            ev[x] = Ex[i * sAB_i + j];  // zero for t > i+j (forward recursion)
            dA[x] = alpha2 * Ex[(i + 1) * sAB_i + j] - (i > 0 ? i * Ex[(i - 1) * sAB_i + j] : 0.0);
            dB[x] = BOTH ? beta2 * Ex[i * sAB_i + j + 1] - (j > 0 ? j * Ex[i * sAB_i + j - 1] : 0.0) : 0.0;
        }
        const double pA0 = dA[0] * ev[1] * ev[2], pA1 = ev[0] * dA[1] * ev[2], pA2 = ev[0] * ev[1] * dA[2];
        const double pB0 = dB[0] * ev[1] * ev[2], pB1 = ev[0] * dB[1] * ev[2], pB2 = ev[0] * ev[1] * dB[2];
        if (pA0 == 0.0 && pA1 == 0.0 && pA2 == 0.0 && pB0 == 0.0 && pB1 == 0.0 && pB2 == 0.0) return;
        double K = 0.0;
        for (int k = 0; k < NSK; ++k) {
            const int hv = M[k];
            K += Dk[k] * R[map[((tuv[0] + (hv & 255)) * s + tuv[1] + ((hv >> 8) & 255)) * s + tuv[2] + (hv >> 16)]];
        }
        const double w = pref * cA[a * npA + ia] * cB[b * npB + ibb] * K;
        acc[0] += w * pA0;
        acc[1] += w * pA1;
        acc[2] += w * pA2;
        if (BOTH) {
            acc[3] += w * pB0;
            acc[4] += w * pB1;
            acc[5] += w * pB2;
        }
    };

    if (prim_mode) {
        // Primitive mode (few bra entries): Dket of every ket primitive pair at once, then lanes over
        // the primitive quartets, each with its own R^0 in thread-local memory.
        const int per = nBra * NSK;
        gsync<GS>();  // previous use of Dket is finished
        for (int e = lane; e < nkp * per; e += GS) Dket[e] = dketEntry(pk0 + e / per, (e % per) / NSK, e % NSK);
        gsync<GS>();
        double Rl[kPrimNS], sFl[24];
        for (int e = lane; e < nbp * nkp; e += GS) {
            const int pb = pb0 + e / nkp, ik = e % nkp;
            buildR<1>(d, pb, pk0 + ik, L, g.NS, 0, M, map, Rl, sFl);
            for (int ab = 0; ab < nBra; ++ab)
                for (int k1 = 0; k1 < NSB1; ++k1) braEntry(pb, Rl, sFl[23], Dket + ik * per + ab * NSK, ab, k1);
        }
        return;
    }
    // Entry mode: primitive quartets in sequence, lanes over the Dket and bra entries.
    for (int ik = 0; ik < nkp; ++ik) {
        const int pk = pk0 + ik;
        gsync<GS>();  // previous K loop is done with Dket
        for (int e = lane; e < nBra * NSK; e += GS) Dket[e] = dketEntry(pk, e / NSK, e % NSK);
        gsync<GS>();
        for (int ib = 0; ib < nbp; ++ib) {
            const int pb = pb0 + ib;
            buildR<GS, SFB>(d, pb, pk, L, g.NS, lane, M, map, Rw, sF);
            for (int e = lane; e < nBra * NSB1; e += GS)
                braEntry(pb, Rw, sF[2 * SFB + 3], Dket + (e / NSB1) * NSK, e / NSB1, e % NSB1);
        }
    }
}

/// d/dA, d/dB, d/dC (x,y,z each) of one canonical shell quartet, summed over its components with the
/// density weights (before the degeneracy factor). Lane-partial sums for GS = 32.
template <int GS, int SFB = 10>
__device__ void quartetGrad(const DevTables& d, const GradArgs& g, int i, int j, const int* M, const short* map,
                            double* Rw, double* sF, double* Dq, double* Dket, int lane, double acc[9])
{
    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
    const int nB = d.sh_ncomp[B], nC = d.sh_ncomp[C], nD = d.sh_ncomp[D];
    const int nCD = nC * nD, nq = d.sh_ncomp[A] * nB * nCD;
    const int oA = d.sh_out_first[A], oB = d.sh_out_first[B], oC = d.sh_out_first[C], oD = d.sh_out_first[D];
    const size_t n = (size_t)d.n_out;
    const double* P = g.P;
    gsync<GS>();  // previous quartet is done with Dq
    // step 1: D_abcd = P_ab P_cd - kx/4 (P_ac P_bd + P_ad P_bc), the three branches of gradientTwoElectronImpl
    // (kx = 1: the RHF expression unchanged; kx = 0: Coulomb only; else scaled), Oct 2026
    const double kx = g.kx;
    const double *Pa = g.Pa, *Pb = g.Pb;
    for (int e = lane; e < nq; e += GS) {
        const int ab = e / nCD, cd = e % nCD;
        const int m = oA + ab / nB, nn = oB + ab % nB, l = oC + cd / nD, sg = oD + cd % nD;
        if (Pa) {  // stage 6a: the UHF weight of qmint::gradientTwoElectronUHF, same expression order
            const double kab = Pa[m * n + l] * Pa[nn * n + sg] + Pa[m * n + sg] * Pa[nn * n + l] + Pb[m * n + l] * Pb[nn * n + sg]
                + Pb[m * n + sg] * Pb[nn * n + l];
            Dq[e] = P[m * n + nn] * P[l * n + sg] - 0.5 * kx * kab;
        } else if (kx == 1.0)
            Dq[e] = P[m * n + nn] * P[l * n + sg] - 0.25 * (P[m * n + l] * P[nn * n + sg] + P[m * n + sg] * P[nn * n + l]);
        else if (kx == 0.0)
            Dq[e] = P[m * n + nn] * P[l * n + sg];
        else
            Dq[e] = P[m * n + nn] * P[l * n + sg] - 0.25 * kx * (P[m * n + l] * P[nn * n + sg] + P[m * n + sg] * P[nn * n + l]);
    }
    gsync<GS>();
    double o1[6] = { 0, 0, 0, 0, 0, 0 }, o2[6] = { 0, 0, 0, 0, 0, 0 };
    orientationGrad<GS, true, SFB>(d, g, i, j, Dq, false, g.prim1, M, map, Rw, sF, Dket, lane, o1);
    orientationGrad<GS, false, SFB>(d, g, j, i, Dq, true, g.prim2, M, map, Rw, sF, Dket, lane, o2);
#pragma unroll
    for (int k = 0; k < 6; ++k) acc[k] = o1[k];
#pragma unroll
    for (int k = 0; k < 3; ++k) acc[6 + k] = o2[k];
}

/// Add f * (gA, gB, gC, -(gA+gB+gC)) of one quartet to the atoms of its four shells.
__device__ inline void scatterQuartet(const DevTables& d, const GradArgs& g, double* sgrad, int i, int j,
                                      const double acc[9])
{
    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
    const double f = 0.5 * (A != B ? 2.0 : 1.0) * (C != D ? 2.0 : 1.0) * (i != j ? 2.0 : 1.0);
    const int at[4] = { g.sh_atom[A], g.sh_atom[B], g.sh_atom[C], g.sh_atom[D] };
    double* dst = g.shared_grad ? sgrad : g.grad;
#pragma unroll
    for (int k = 0; k < 3; ++k) {
        const double a = f * acc[k], b = f * acc[3 + k], c = f * acc[6 + k];
        atomicAdd(&dst[3 * at[0] + k], a);
        atomicAdd(&dst[3 * at[1] + k], b);
        atomicAdd(&dst[3 * at[2] + k], c);
        atomicAdd(&dst[3 * at[3] + k], -(a + b + c));
    }
}

/// Dynamic shared memory: [shared gradient][per-warp scratch (warp kernel)][map][M]. GLOBAL (stage 6b, f/g
/// classes whose per-warp scratch exceeds the shared budget): the per-warp scratch lives in gws (one slot of
/// per_warp doubles per warp of the grid) and shared memory holds [shared gradient][map][M] only.
template <bool GLOBAL = false>
__device__ inline void blockSetup(const GradArgs& g, double* smem, int nwarp, double*& sgrad, double*& wbase,
                                  short*& map, int*& M, double* gws = nullptr)
{
    const int s = g.L + 1, s3 = s * s * s;
    sgrad = smem;
    wbase = smem + (g.shared_grad ? 3 * g.natoms : 0);
    if constexpr (GLOBAL) {
        map = reinterpret_cast<short*>(wbase);
        wbase = gws + (size_t)blockIdx.x * nwarp * g.per_warp;
    } else {
        map = reinterpret_cast<short*>(wbase + (size_t)nwarp * g.per_warp);
    }
    M = reinterpret_cast<int*>(map + ((s3 + 3) / 4) * 4);
    buildHermiteMaps(g.L, map, M);
    if (g.shared_grad)
        for (int k = threadIdx.x; k < 3 * g.natoms; k += blockDim.x) sgrad[k] = 0.0;
    __syncthreads();
}

__device__ inline void flushSharedGrad(const GradArgs& g, const double* sgrad)
{
    __syncthreads();
    if (!g.shared_grad) return;
    for (int k = threadIdx.x; k < 3 * g.natoms; k += blockDim.x)
        if (sgrad[k] != 0.0) atomicAdd(&g.grad[k], sgrad[k]);
}

/// One warp per shell quartet: R^n, D and Dket in shared memory, lanes over their entries.
/// SFB (stage 6b, Nov 2026): sF layout of buildR; the s/p/d classes run <10>, the code of before.
template <int SFB = 10>
__global__ void __launch_bounds__(128) grad2eWarpKernel(DevTables d, GradArgs g)
{
    extern __shared__ double gsm[];
    const int nwarp = blockDim.x / 32, warp = threadIdx.x / 32, lane = threadIdx.x % 32;
    double *sgrad, *wbase;
    short* map;
    int* M;
    blockSetup<false>(g, gsm, nwarp, sgrad, wbase, map, M);
    double* Rw = wbase + (size_t)warp * g.per_warp;  // 2 NS
    double* sF = Rw + 2 * g.NS;                      // sfSize(SFB)
    double* Dq = sF + sfSize(SFB);                   // ndq
    double* Dket = Dq + g.ndq;                       // ndket
    const long long nw = (long long)gridDim.x * nwarp;
    for (long long q = (long long)blockIdx.x * nwarp + warp; q < g.nq; q += nw) {
        int i, j;
        if (!gradQuartet(d, g, q, i, j)) continue;  // uniform per warp
        if (lane == 0) atomicAdd(g.counter, 1ull);
        double acc[9];
        quartetGrad<32, SFB>(d, g, i, j, M, map, Rw, sF, Dq, Dket, lane, acc);
#pragma unroll
        for (int m = 0; m < 9; ++m)
            for (int off = 16; off > 0; off >>= 1) acc[m] += __shfl_down(acc[m], off);
        if (lane == 0) scatterQuartet(d, g, sgrad, i, j, acc);
    }
    flushSharedGrad(g, sgrad);
}

/// Stage 6b (Claude Generated, Nov 2026): one BLOCK of kGradBS threads per shell quartet, for the f/g classes with a
/// lot of work per quartet ((gg|gf) has 2-20 quartets in H2O/def2-QZVPP, one warp each left the card idle). The
/// per-quartet scratch (R^n, sF, D, Dket) is one slot of per_warp doubles per block in global memory (gws), maps and
/// the shared gradient stay in shared memory. Same routines as the warp kernel with GS = kGradBS (gsync =
/// __syncthreads), block reduction of the 9 derivative components.
constexpr int kGradBS = 128;
template <int SFB>
__global__ void __launch_bounds__(kGradBS) grad2eBlockKernel(DevTables d, GradArgs g, double* gws)
{
    extern __shared__ double gsm[];
    __shared__ double sred[9][kGradBS / 32];
    const int lane = threadIdx.x, warp = threadIdx.x / 32;
    double *sgrad, *wbase;
    short* map;
    int* M;
    blockSetup<true>(g, gsm, 1, sgrad, wbase, map, M, gws);
    double* Rw = wbase;               // 2 NS
    double* sF = Rw + 2 * g.NS;       // sfSize(SFB)
    double* Dq = sF + sfSize(SFB);    // ndq
    double* Dket = Dq + g.ndq;        // ndket
    for (long long q = blockIdx.x; q < g.nq; q += gridDim.x) {
        int i, j;
        if (!gradQuartet(d, g, q, i, j)) continue;  // uniform per block
        if (lane == 0) atomicAdd(g.counter, 1ull);
        double acc[9];
        quartetGrad<kGradBS, SFB>(d, g, i, j, M, map, Rw, sF, Dq, Dket, lane, acc);
#pragma unroll
        for (int m = 0; m < 9; ++m) {
            for (int off = 16; off > 0; off >>= 1) acc[m] += __shfl_down(acc[m], off);
            if ((lane & 31) == 0) sred[m][warp] = acc[m];
        }
        __syncthreads();
        if (lane == 0) {
            double tot[9];
            for (int m = 0; m < 9; ++m) {
                tot[m] = 0.0;
                for (int w = 0; w < kGradBS / 32; ++w) tot[m] += sred[m][w];
            }
            scatterQuartet(d, g, sgrad, i, j, tot);
        }
        __syncthreads();  // sred and the scratch are reused by the next quartet
    }
    flushSharedGrad(g, sgrad);
}

// ---------------------------------------------------------------------------------------------
// Fixed kernels for the classes with exactly one f shell (Claude Generated, Dec 31, 2026).
// HIP port of sycl/qm_gpu_grad_md_sycl.cu (gradBody and its Hermite tables, same equations, see the
// header there): one lane owns one shell quartet, every size is a compile-time constant. Only the
// classes with one f shell whose other three shells sum to l <= kMdFMaxRest run here; every other class
// keeps the kernels above. Opt-in: CURCUMA_QM_GPU_GRAD_MD_F=1 (default off). Changes against the SYCL
// file: lanes over the full rectangle of the two classes (no host-built rows), boysDev instead of
// boysIntel, per-lane component masks computed at run time, block-shared gradient as the kernels above.
// ---------------------------------------------------------------------------------------------
#ifndef QM_HIP_MDF_MAXREST
#define QM_HIP_MDF_MAXREST 5
#endif
constexpr int kMdFMaxRest = QM_HIP_MDF_MAXREST;
#ifndef QM_HIP_GSTATE
#define QM_HIP_GSTATE 400
#endif
constexpr int kMdGradBlock = 64;

/// Cartesian power on axis ax of component c of a shell L <= 3 (parser order; f: x power descending, then y).
__host__ __device__ constexpr int mdfCpow(int L, int c, int ax)
{
    if (L < 3) return cpow(L, c, ax);
    for (int x = L; x >= 0; --x)
        for (int y = L - x; y >= 0; --y)
            if (c-- == 0) return ax == 0 ? x : ax == 1 ? y : L - x - y;
    return 0;
}
__host__ __device__ constexpr bool mdfHnz(int L1, int a, int L2, int b, const Tuv& x)
{
    return x.t <= mdfCpow(L1, a, 0) + mdfCpow(L2, b, 0) && x.u <= mdfCpow(L1, a, 1) + mdfCpow(L2, b, 1)
        && x.v <= mdfCpow(L1, a, 2) + mdfCpow(L2, b, 2);
}
__host__ __device__ constexpr int mdfState(int LA, int LB, int LC, int LD, int ng)
{
    const int L = LA + LB + LC + LD;
    return ng * (ncomp(LC) * ncomp(LD) + 2 * nSim(LC + LD)) + nSim(L + 1) + nSim(L);
}
/// Bra components ab per lane: the largest divisor of their number (at most 10) whose state fits.
__host__ __device__ constexpr int mdfGroup(int LA, int LB, int LC, int LD)
{
    const int nab = ncomp(LA) * ncomp(LB);
    for (int ng = nab > 10 ? 10 : nab; ng > 1; --ng)
        if (nab % ng == 0 && mdfState(LA, LB, LC, LD, ng) <= QM_HIP_GSTATE) return ng;
    return 1;
}
/// Exactly one f shell, the other three up to d with a sum <= kMdFMaxRest; one orientation per unordered
/// pair of classes (the higher L on the bra side, as the SYCL file).
__host__ __device__ constexpr bool mdfClass(int LA, int LB, int LC, int LD)
{
    if (LA > 3 || LB > 3 || LC > 3 || LD > 3 || (LA == 3) + (LB == 3) + (LC == 3) + (LD == 3) != 1) return false;
    if (LA + LB + LC + LD - 3 > kMdFMaxRest) return false;
    const int x = LA + LB, y = LC + LD;
    return x > y || (x == y && LA * 4 + LB <= LC * 4 + LD);
}

/// F[F_off[k] + (4 ab + x) nh + h]: Hermite expansion of component pair ab of primitive pair k (x = 0) and its
/// derivatives with respect to (A - B)_x at a fixed product centre (x = 1..3); fa = a / p. As GradMdTables.
struct GradMdF {
    const double* F = nullptr;
    const long long* F_off = nullptr;
    const double* fa = nullptr;
};

// noinline: see m_mdf_blocks (force-inlined, the kernel was wrong in a grid-stride loop)
template <int LA, int LB, int LC, int LD>
__device__ __attribute__((noinline)) void mdfBody(const DevTables& d, const GradArgs& g, const GradMdF& m, int i, int j, int part,
                                        double* gA, double* gB, double* gC)
{
    constexpr int nB = ncomp(LB), nD = ncomp(LD), NAB = ncomp(LA) * nB, NCD = ncomp(LC) * nD;
    constexpr int Lab = LA + LB, Lcd = LC + LD, L = Lab + Lcd, L1 = L + 1;
    constexpr int NH1 = nSim(Lab), NH2 = nSim(Lcd), NH = nSim(L), NR = nSim(L1);
    constexpr int NG = mdfGroup(LA, LB, LC, LD);
    constexpr bool WHOLE = NG == NAB;
    static_assert(NH1 <= 64, "component mask is one 64-bit word");
    const int ab0 = part * NG;

    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
    const int oA = d.sh_out_first[A], oB = d.sh_out_first[B], oC = d.sh_out_first[C], oD = d.sh_out_first[D];
    const size_t n = (size_t)d.n_out;
    const double* __restrict__ P = g.P;
    double Dq[NG * NCD];
    unsigned long long msk[NG];   // bit h1: L_ab(h1) can be nonzero (only read if !WHOLE)
    sfor<NG>([&](auto GI) {
        constexpr int k = decltype(GI)::value;
        const size_t mu = oA + (ab0 + k) / nB, nu = oB + (ab0 + k) % nB;
        const double pab = P[mu * n + nu];
        sfor<NCD>([&](auto CI) {
            constexpr int cd = decltype(CI)::value;
            const size_t l = oC + cd / nD, s = oD + cd % nD;
            double v = pab * P[l * n + s];
            if (g.kx != 0.0) {
                if (g.Pa) {
                    const double *Pa = g.Pa, *Pb = g.Pb;
                    v -= 0.5 * g.kx * (Pa[mu * n + l] * Pa[nu * n + s] + Pa[mu * n + s] * Pa[nu * n + l]
                                       + Pb[mu * n + l] * Pb[nu * n + s] + Pb[mu * n + s] * Pb[nu * n + l]);
                } else
                    v -= 0.25 * g.kx * (P[mu * n + l] * P[nu * n + s] + P[mu * n + s] * P[nu * n + l]);
            }
            Dq[k * NCD + cd] = v;
        });
        if constexpr (!WHOLE) {
            unsigned long long mm = 0ull;
            for (int h = 0; h < NH1; ++h)
                if (mdfHnz(LA, (ab0 + k) / nB, LB, (ab0 + k) % nB, tuvOf(Lab, h))) mm |= 1ull << h;
            msk[k] = mm;
        }
    });

    const int pb0 = d.pr_prim_off[i], nbp = d.pr_nprim[i], pk0 = d.pr_prim_off[j], nkp = d.pr_nprim[j];
    for (int ik = 0; ik < nkp; ++ik) {
        const int pk = pk0 + ik;
        const double q = d.pp_p[pk], Qx = d.pp_P[3 * pk], Qy = d.pp_P[3 * pk + 1], Qz = d.pp_P[3 * pk + 2];
        const double* __restrict__ Fk = m.F + m.F_off[pk];
        double W[NG * NH2], O[NG * NH2];
        sfor<NG * NH2>([&](auto K) { W[decltype(K)::value] = 0.0; O[decltype(K)::value] = 0.0; });
        sfor<NCD>([&](auto CI) {
            constexpr int cd = decltype(CI)::value;
            sfor<NH2>([&](auto HI) {
                constexpr int h = decltype(HI)::value;
                constexpr Tuv y = tuvOf(Lcd, h);
                if constexpr (mdfHnz(LC, cd / nD, LD, cd % nD, y)) {
                    const double e = ((y.t + y.u + y.v) & 1) ? -Fk[4 * cd * NH2 + h] : Fk[4 * cd * NH2 + h];
                    sfor<NG>([&](auto GI) { constexpr int k = decltype(GI)::value; W[k * NH2 + h] += e * Dq[k * NCD + cd]; });
                }
            });
        });
        double gQx = 0.0, gQy = 0.0, gQz = 0.0;
        for (int ib = 0; ib < nbp; ++ib) {
            const int pb = pb0 + ib;
            const double p = d.pp_p[pb];
            const double Wx = d.pp_P[3 * pb] - Qx, Wy = d.pp_P[3 * pb + 1] - Qy, Wz = d.pp_P[3 * pb + 2] - Qz;
            const double u = rsqrt(p + q);
            const double rho = p * q * u * u;
            double Fb[L1 + 1];
            boysDev(L1, rho * (Wx * Wx + Wy * Wy + Wz * Wz), Fb, d);
            {
                double b = d.pref * u;   // (-2 rho)^n F_n times the prefactor (1/p, 1/q are in the tables)
                sfor<L1 + 1>([&](auto N) { Fb[decltype(N)::value] *= b; b *= -2.0 * rho; });
            }
            double R[NR];   // in place, level n overwrites 1 <= t+u+v <= L1-n from the highest index down
            R[0] = Fb[L1];
            sfor<L1>([&](auto NI) {
                constexpr int nn = L1 - 1 - decltype(NI)::value;
                sfor<NR - 1>([&](auto K) {
                    constexpr int h = NR - 1 - decltype(K)::value;
                    constexpr Tuv x = tuvOf(L1, h);
                    if constexpr (x.t + x.u + x.v <= L1 - nn) {
                        if constexpr (x.v > 0) {
                            double r = Wz * R[sidx(L1, x.t, x.u, x.v - 1)];
                            if constexpr (x.v >= 2) r += double(x.v - 1) * R[sidx(L1, x.t, x.u, x.v - 2)];
                            R[h] = r;
                        } else if constexpr (x.u > 0) {
                            double r = Wy * R[sidx(L1, x.t, x.u - 1, x.v)];
                            if constexpr (x.u >= 2) r += double(x.u - 1) * R[sidx(L1, x.t, x.u - 2, x.v)];
                            R[h] = r;
                        } else {
                            double r = Wx * R[sidx(L1, x.t - 1, x.u, x.v)];
                            if constexpr (x.t >= 2) r += double(x.t - 1) * R[sidx(L1, x.t - 2, x.u, x.v)];
                            R[h] = r;
                        }
                    }
                });
                R[0] = Fb[nn];
            });
            const double* __restrict__ Fp = m.F + m.F_off[pb];
            double H[NH];
            sfor<NH>([&](auto K) { H[decltype(K)::value] = 0.0; });
            double rx = 0.0, ry = 0.0, rz = 0.0;
            sfor<NG>([&](auto GI) {
                constexpr int k = decltype(GI)::value;
                const double* __restrict__ F = Fp + 4 * (ab0 + k) * NH1;
                sfor<NH1>([&](auto HI) {
                    constexpr int h1 = decltype(HI)::value;
                    constexpr Tuv x = tuvOf(Lab, h1);
                    const auto term = [&] {
                        const double e = F[h1];
                        double kk = 0.0;
                        sfor<NH2>([&](auto HK) {
                            constexpr int h2 = decltype(HK)::value;
                            constexpr Tuv y = tuvOf(Lcd, h2);
                            const double w = W[k * NH2 + h2], r = R[sidx(L1, x.t + y.t, x.u + y.u, x.v + y.v)];
                            kk += w * r;
                            H[sidx(L, x.t + y.t, x.u + y.u, x.v + y.v)] += e * w;
                            O[k * NH2 + h2] += e * r;
                        });
                        rx += F[NH1 + h1] * kk;
                        ry += F[2 * NH1 + h1] * kk;
                        rz += F[3 * NH1 + h1] * kk;
                    };
                    if constexpr (WHOLE) {
                        if constexpr (mdfHnz(LA, k / nB, LB, k % nB, x)) term();
                    } else if (msk[k] >> h1 & 1)
                        term();
                });
            });
            double px = 0.0, py = 0.0, pz = 0.0;
            sfor<NH>([&](auto K) {
                constexpr int h = decltype(K)::value;
                constexpr Tuv x = tuvOf(L, h);
                px += H[h] * R[sidx(L1, x.t + 1, x.u, x.v)];
                py += H[h] * R[sidx(L1, x.t, x.u + 1, x.v)];
                pz += H[h] * R[sidx(L1, x.t, x.u, x.v + 1)];
            });
            const double fa = m.fa[pb], fb = 1.0 - fa;
            gA[0] += fa * px + rx; gA[1] += fa * py + ry; gA[2] += fa * pz + rz;
            gB[0] += fb * px - rx; gB[1] += fb * py - ry; gB[2] += fb * pz - rz;
            gQx -= px; gQy -= py; gQz -= pz;
        }
        double sx = 0.0, sy = 0.0, sz = 0.0;
        sfor<NCD>([&](auto CI) {
            constexpr int cd = decltype(CI)::value;
            sfor<NH2>([&](auto HI) {
                constexpr int h = decltype(HI)::value;
                constexpr Tuv y = tuvOf(Lcd, h);
                if constexpr (mdfHnz(LC, cd / nD, LD, cd % nD, y)) {
                    double s = 0.0;
                    sfor<NG>([&](auto GI) { constexpr int k = decltype(GI)::value; s += O[k * NH2 + h] * Dq[k * NCD + cd]; });
                    if constexpr ((y.t + y.u + y.v) & 1) s = -s;
                    sx += s * Fk[(4 * cd + 1) * NH2 + h];
                    sy += s * Fk[(4 * cd + 2) * NH2 + h];
                    sz += s * Fk[(4 * cd + 3) * NH2 + h];
                }
            });
        });
        const double fc = m.fa[pk];
        gC[0] += fc * gQx + sx; gC[1] += fc * gQy + sy; gC[2] += fc * gQz + sz;
    }
}

/// One lane per element of the rectangle pairs(X) x pairs(Y), X != Y (every quartet once); blockIdx.y = bra
/// component slice. Shared gradient as grad2eWarpKernel (dynamic shared memory: 3 natoms doubles if shared_grad).
template <int LA, int LB, int LC, int LD>
__global__ void __launch_bounds__(kMdGradBlock) gradMdFKernel(DevTables d, GradArgs g, GradMdF m)
{
    extern __shared__ double gsm[];
    __shared__ unsigned int scount;
    double* sgrad = gsm;
    if (threadIdx.x == 0) scount = 0;
    if (g.shared_grad)
        for (int k = threadIdx.x; k < 3 * g.natoms; k += blockDim.x) sgrad[k] = 0.0;
    __syncthreads();
    double* dst = g.shared_grad ? sgrad : g.grad;
    const long long stride = (long long)gridDim.x * blockDim.x;
    for (long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x; q < g.nq; q += stride) {
        int i, j;
        if (!gradQuartet(d, g, q, i, j, false)) continue;
        if (blockIdx.y == 0) atomicAdd(&scount, 1u);
        double gA[3] = { 0.0, 0.0, 0.0 }, gB[3] = { 0.0, 0.0, 0.0 }, gC[3] = { 0.0, 0.0, 0.0 };
        mdfBody<LA, LB, LC, LD>(d, g, m, i, j, (int)blockIdx.y, gA, gB, gC);
        const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
        const double f = 0.5 * (A != B ? 2.0 : 1.0) * (C != D ? 2.0 : 1.0) * (i != j ? 2.0 : 1.0);
        const int at[4] = { g.sh_atom[A], g.sh_atom[B], g.sh_atom[C], g.sh_atom[D] };
        for (int x = 0; x < 3; ++x) {
            const double a = f * gA[x], b = f * gB[x], c = f * gC[x];
            atomicAdd(&dst[3 * at[0] + x], a);
            atomicAdd(&dst[3 * at[1] + x], b);
            atomicAdd(&dst[3 * at[2] + x], c);
            atomicAdd(&dst[3 * at[3] + x], -(a + b + c));
        }
    }
    __syncthreads();
    if (threadIdx.x == 0 && scount > 0) atomicAdd(g.counter, (unsigned long long)scount);
    if (!g.shared_grad) return;
    for (int k = threadIdx.x; k < 3 * g.natoms; k += blockDim.x)
        if (sgrad[k] != 0.0) atomicAdd(&g.grad[k], sgrad[k]);
}

template <int LA, int LB, int LC, int LD>
bool gradMdFLaunchT(const DevTables& d, const GradArgs& g, const GradMdF& m, long long maxBlocks, size_t shmem, hipStream_t st)
{
    if constexpr (mdfClass(LA, LB, LC, LD)) {
        constexpr int ns = ncomp(LA) * ncomp(LB) / mdfGroup(LA, LB, LC, LD);
        const long long nb = std::min<long long>((g.nq + kMdGradBlock - 1) / kMdGradBlock, maxBlocks);
        gradMdFKernel<LA, LB, LC, LD><<<dim3((unsigned)nb, ns, 1), kMdGradBlock, shmem, st>>>(d, g, m);
        return true;
    } else
        return false;
}

bool gradMdFLaunch(int LA, int LB, int LC, int LD, const DevTables& d, const GradArgs& g, const GradMdF& m, long long maxBlocks,
                   size_t shmem, hipStream_t st)
{
#define QGF_CASE(a, b, c, e) \
    case ((a * 4 + b) * 4 + c) * 4 + e: return gradMdFLaunchT<a, b, c, e>(d, g, m, maxBlocks, shmem, st);
#define QGF_C3(a, b, c) QGF_CASE(a, b, c, 0) QGF_CASE(a, b, c, 1) QGF_CASE(a, b, c, 2) QGF_CASE(a, b, c, 3)
#define QGF_C2(a, b) QGF_C3(a, b, 0) QGF_C3(a, b, 1) QGF_C3(a, b, 2) QGF_C3(a, b, 3)
#define QGF_C1(a) QGF_C2(a, 0) QGF_C2(a, 1) QGF_C2(a, 2) QGF_C2(a, 3)
    if (LA > 3 || LB > 3 || LC > 3 || LD > 3) return false;
    switch (((LA * 4 + LB) * 4 + LC) * 4 + LD) {
        QGF_C1(0)
        QGF_C1(1)
        QGF_C1(2)
        QGF_C1(3)
    default: return false;
    }
#undef QGF_C1
#undef QGF_C2
#undef QGF_C3
#undef QGF_CASE
}

/// One entry block (4 nh values) per thread: primitive pair k, component pair ab (port of gradMdBuildKernel).
__global__ void gradMdFBuildKernel(DevTables d, const double* __restrict__ pp_ea, const int* __restrict__ ppA,
                                   const int* __restrict__ ppB, const long long* __restrict__ F_off, int npp,
                                   double* __restrict__ F, double* __restrict__ fa)
{
    constexpr int maxab = 60;
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= (long long)npp * maxab) return;
    const int k = (int)(id / maxab), ab = (int)(id % maxab);
    if (F_off[k] < 0) return;   // g and f-f pairs: no table
    const int A = ppA[k], B = ppB[k], ncA = d.sh_ncomp[A], ncB = d.sh_ncomp[B];
    const double p = d.pp_p[k], al = pp_ea[k];
    if (ab == 0) fa[k] = al / p;
    if (ab >= ncA * ncB) return;
    const int LA = ncA == 1 ? 0 : ncA == 3 ? 1 : ncA == 6 ? 2 : 3, LB = ncB == 1 ? 0 : ncB == 3 ? 1 : ncB == 6 ? 2 : 3;
    const int Lab = LA + LB, nh = nSim(Lab);
    const int a = ab / ncB, b = ab % ncB;
    const int *la = d.lmn + d.sh_lmn_off[A] + 3 * a, *lb = d.lmn + d.sh_lmn_off[B] + 3 * b;
    // raised tables E[t][i][j], i <= LA+1, j <= LB+1, t <= LA+LB+2
    const int sT = (LA + 2) * (LB + 2), sI = LB + 2, sz = (Lab + 3) * sT;
    const double w = d.coef[d.sh_coef_off[A] + a * d.sh_nprim[A] + d.pp_ia[k]] * d.coef[d.sh_coef_off[B] + b * d.sh_nprim[B] + d.pp_ib[k]] / p;
    double e[3][6], r[3][6];
    for (int x = 0; x < 3; ++x) {
        const double* E = d.E + d.pp_E_off[k] + x * sz;
        const int i = la[x], j = lb[x];
        for (int t = 0; t <= Lab; ++t) {
            const double* Et = E + t * sT;
            const bool in = t <= i + j;
            e[x][t] = in ? Et[i * sI + j] : 0.0;
            // dE_t/d(A-B) at fixed P: 2 alpha E^{i+1,j} - i E^{i-1,j} minus the shift of P, (alpha/p) E^{ij}_{t-1}
            double v = in ? 2.0 * al * Et[(i + 1) * sI + j] - (i > 0 ? i * Et[(i - 1) * sI + j] : 0.0) : 0.0;
            if (in && t > 0) v -= al / p * E[(t - 1) * sT + i * sI + j];
            r[x][t] = v;
        }
    }
    double* out = F + F_off[k] + (long long)4 * ab * nh;
    int h = 0;
    for (int t = 0; t <= Lab; ++t)
        for (int u = 0; u <= Lab - t; ++u)
            for (int v = 0; v <= Lab - t - u; ++v, ++h) {
                out[h] = w * e[0][t] * e[1][u] * e[2][v];
                out[nh + h] = w * r[0][t] * e[1][u] * e[2][v];
                out[2 * nh + h] = w * e[0][t] * r[1][u] * e[2][v];
                out[3 * nh + h] = w * e[0][t] * e[1][u] * r[2][v];
            }
}

/// Pmax(A,B) = max |P| over the cartesian shell block (A, B).
__global__ void gradPmaxKernel(const double* __restrict__ P, const int* __restrict__ first, const int* __restrict__ width,
                               int ns, int n, double* __restrict__ Pmax)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= ns * ns) return;
    const int A = k / ns, B = k % ns;
    double m = 0.0;
    for (int a = 0; a < width[A]; ++a)
        for (int b = 0; b < width[B]; ++b) m = fmax(m, fabs(P[(size_t)(first[A] + a) * n + first[B] + b]));
    Pmax[k] = m;
}

/// Stage 6a: Smax(A,B) = max(|Pa|, |Pb|) over the cartesian shell block (A, B).
__global__ void gradSpinMaxKernel(const double* __restrict__ Pa, const double* __restrict__ Pb, const int* __restrict__ first,
                                  const int* __restrict__ width, int ns, int n, double* __restrict__ Smax)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= ns * ns) return;
    const int A = k / ns, B = k % ns;
    double m = 0.0;
    for (int a = 0; a < width[A]; ++a)
        for (int b = 0; b < width[B]; ++b) {
            const size_t e = (size_t)(first[A] + a) * n + first[B] + b;
            m = fmax(m, fmax(fabs(Pa[e]), fabs(Pb[e])));
        }
    Smax[k] = m;
}

class QmGpuGrad2eHip final : public qmint::QMGpuGrad2e {
public:
    ~QmGpuGrad2eHip() override
    {
        for (void* p : m_owned) (void)hipFree(p);
        for (auto& st : m_streams)
            if (st) (void)hipStreamDestroy(st);
        if (m_e0) (void)hipEventDestroy(m_e0);
        if (m_e1) (void)hipEventDestroy(m_e1);
    }

    bool init(const qmint::QMGpuEriTables* t, const qmint::QMGpuGradExtra* x, int device, std::string& why)
    {
        if (!t->pc_off || !t->pr_schwarz) { why = "tables without pair classes"; return false; }
        if (t->n_T != 0) { why = "gradient tables must be cartesian (no 6d->5d transform)"; return false; }
        if (!x || x->nprimpair != t->nprimpair || x->natoms <= 0) { why = "gradient extra data inconsistent"; return false; }
        if (!uploadCommonTables(t, m_d, m_owned, why, 4)) return false;  // stage 6b: up to g
        m_n = t->n_out;
        m_ns = t->nshell;
        m_natoms = x->natoms;
        m_cb = qmhip::pairClassBase(t);  // stage 6b: 3 (s/p/d) or 5 (f/g)
        m_npc = m_cb * m_cb;
        m_pc_off.assign(t->pc_off, t->pc_off + m_npc + 1);
        // largest number of primitive pairs of a shell pair, per pair class (primitive-mode Dket size)
        for (int X = 0; X < m_npc; ++X) {
            m_maxprim[X] = 0;
            for (int k = t->pc_off[X]; k < t->pc_off[X + 1]; ++k) m_maxprim[X] = std::max(m_maxprim[X], t->pr_nprim[t->pc_pairs[k]]);
        }
        const size_t n2 = (size_t)m_n * m_n;
        bool ok = upload(const_cast<double**>(&m_d.pr_schwarz), t->pr_schwarz, (size_t)t->npair, m_owned)
            && upload(&m_pc_pairs, t->pc_pairs, (size_t)t->npair, m_owned)
            && upload(&m_width, t->sh_out_width, (size_t)t->nshell, m_owned)
            && upload(&m_sh_atom, x->sh_atom, (size_t)t->nshell, m_owned)
            && upload(&m_pp_ea, x->pp_ea, (size_t)t->nprimpair, m_owned)
            && upload(&m_pp_eb, x->pp_eb, (size_t)t->nprimpair, m_owned)
            && alloc(&m_P, n2) && alloc(&m_Pmax, (size_t)m_ns * m_ns) && alloc(&m_grad, 3 * (size_t)m_natoms)
            && alloc(&m_counter, 1);
        if (!ok) { why = "device allocation / upload for the 2e gradient failed"; return false; }
        for (auto& st : m_streams)
            if (hipStreamCreateWithFlags(&st, hipStreamNonBlocking) != hipSuccess) { why = "stream creation failed"; return false; }
        (void)hipEventCreate(&m_e0);
        (void)hipEventCreate(&m_e1);
        m_name = qmhip::deviceName(device);
        m_sms = qmhip::computeUnits(device, 16);
        // fixed one-f kernels (Claude Generated, Dec 31, 2026): opt-in, default off; a failed set-up keeps the kernels above
        const char* fenv = std::getenv("CURCUMA_QM_GPU_GRAD_MD_F");
        if (fenv && fenv[0] == '1' && m_cb == 5 && !mdfInit(t, x, m_mdf_why)) (void)hipGetLastError();
        return hipGetLastError() == hipSuccess;
    }

    /// Hermite tables of every primitive pair whose shells are at most f and not both f (port of gradMdInit, SYCL).
    bool mdfInit(const qmint::QMGpuEriTables* t, const qmint::QMGpuGradExtra* x, std::string& why)
    {
        for (int s = 0; s < t->nshell; ++s) {   // component order that mdfCpow assumes
            const int nc = t->sh_ncomp[s], L = nc == 1 ? 0 : nc == 3 ? 1 : nc == 6 ? 2 : 3;
            for (int c = 0; nc <= 10 && c < nc; ++c)
                for (int a = 0; a < 3; ++a)
                    if (t->lmn[t->sh_lmn_off[s] + 3 * c + a] != mdfCpow(L, c, a)) { why = "cartesian component order"; return false; }
        }
        const auto entries = [&](int A, int B) -> long long {
            const int ca = t->sh_ncomp[A], cb = t->sh_ncomp[B];
            if (ca > 10 || cb > 10 || (ca == 10 && cb == 10)) return -1;
            const auto L = [](int nc) { return nc == 1 ? 0 : nc == 3 ? 1 : nc == 6 ? 2 : 3; };
            return 4LL * ca * cb * nSim(L(ca) + L(cb));
        };
        std::vector<int> ppA(t->nprimpair), ppB(t->nprimpair);
        std::vector<long long> off(t->nprimpair);
        long long nF = 0;
        for (int i = 0; i < t->npair; ++i) {
            const int A = t->pr_A[i], B = t->pr_B[i];
            const long long sz = entries(A, B);
            for (int k = t->pr_prim_off[i]; k < t->pr_prim_off[i] + t->pr_nprim[i]; ++k) {
                ppA[k] = A;
                ppB[k] = B;
                off[k] = sz < 0 ? -1 : nF;
                if (sz > 0) nF += sz;
            }
        }
        if (nF * (long long)sizeof(double) > (2LL << 30)) { why = "tables above 2 GiB"; return false; }
        std::vector<void*> tmp;
        int *dA = nullptr, *dB = nullptr;
        long long* dO = nullptr;
        double *F = nullptr, *fa = nullptr;
        const bool ok = upload(&dA, ppA.data(), ppA.size(), tmp) && upload(&dB, ppB.data(), ppB.size(), tmp)
            && upload(&dO, off.data(), off.size(), m_owned) && alloc(&F, (size_t)std::max<long long>(1, nF))
            && alloc(&fa, ppA.size());
        if (!ok) {
            for (void* p : tmp) (void)hipFree(p);
            why = "device allocation";
            return false;
        }
        const long long ne = 60LL * t->nprimpair;
        gradMdFBuildKernel<<<(unsigned)((ne + 255) / 256), 256>>>(m_d, m_pp_ea, dA, dB, dO, t->nprimpair, F, fa);
        const bool built = hipDeviceSynchronize() == hipSuccess && hipGetLastError() == hipSuccess;
        for (void* p : tmp) (void)hipFree(p);
        if (!built) { why = "table kernel"; return false; }
        (void)x;
        m_mdt.F = F;
        m_mdt.F_off = dO;
        m_mdt.fa = fa;
        m_mdf = true;
        if (const char* b = std::getenv("CURCUMA_QM_GPU_GRAD_MD_F_BLOCKS")) m_mdf_blocks = std::atoll(b);
        if (const char* c = std::getenv("CURCUMA_QM_GPU_GRAD_MD_F_CLASS"))   // comma-separated list of abcd codes
            for (const char* q = c; *q;) {
                m_mdf_only.push_back(std::atoi(q));
                while (*q && *q != ',') ++q;
                if (*q == ',') ++q;
            }
        return true;
    }

    bool compute(const double* P, double threshold, double kx, double* grad) override
    {
        return computeImpl(P, nullptr, nullptr, threshold, kx, grad);
    }

    // Stage 6a (Claude Generated, Nov 2026): UHF weight from the two spin densities; P = Pa + Pb (formed on the host,
    // the sum qmint::gradientTwoElectronUHF forms), Smax for the screen.
    bool computeUHF(const double* Pa, const double* Pb, double threshold, double kx, double* grad) override
    {
        const size_t n2 = (size_t)m_n * m_n;
        if (!m_Pa && !(alloc(&m_Pa, n2) && alloc(&m_Pb, n2) && alloc(&m_Smax, (size_t)m_ns * m_ns))) return false;
        std::vector<double> Pt(n2);
        for (size_t k = 0; k < n2; ++k) Pt[k] = Pa[k] + Pb[k];
        return computeImpl(Pt.data(), Pa, Pb, threshold, kx, grad);
    }

    bool computeImpl(const double* P, const double* Pa, const double* Pb, double threshold, double kx, double* grad)
    {
        const auto t0 = std::chrono::steady_clock::now();
        const size_t n2 = (size_t)m_n * m_n;
        if (hipMemcpy(m_P, P, n2 * sizeof(double), hipMemcpyHostToDevice) != hipSuccess) return false;
        if (Pa && (hipMemcpy(m_Pa, Pa, n2 * sizeof(double), hipMemcpyHostToDevice) != hipSuccess
                   || hipMemcpy(m_Pb, Pb, n2 * sizeof(double), hipMemcpyHostToDevice) != hipSuccess))
            return false;
        (void)hipMemset(m_grad, 0, 3 * (size_t)m_natoms * sizeof(double));
        (void)hipMemset(m_counter, 0, sizeof(unsigned long long));
        (void)hipEventRecord(m_e0);
        const int nsn = m_ns * m_ns;
        gradPmaxKernel<<<(nsn + 127) / 128, 128>>>(m_P, m_d.sh_out_first, m_width, m_ns, m_n, m_Pmax);
        if (Pa) gradSpinMaxKernel<<<(nsn + 127) / 128, 128>>>(m_Pa, m_Pb, m_d.sh_out_first, m_width, m_ns, m_n, m_Smax);
        (void)hipEventRecord(m_e1);
        for (auto& st : m_streams) (void)hipStreamWaitEvent(st, m_e1, 0);

        GradArgs g{};
        g.sh_atom = m_sh_atom;
        g.pp_ea = m_pp_ea;
        g.pp_eb = m_pp_eb;
        g.P = m_P;
        g.Pmax = m_Pmax;
        g.thr = threshold;
        g.kx = kx;
        g.Pa = Pa ? m_Pa : nullptr;
        g.Pb = Pa ? m_Pb : nullptr;
        g.Smax = Pa ? m_Smax : nullptr;
        g.natoms = m_natoms;
        g.grad = m_grad;
        g.counter = m_counter;
        const bool prof = std::getenv("CURCUMA_QM_GPU_GRAD_PROFILE") != nullptr;  // per-class timing, serialised
        m_prof.clear();
        m_tprof = std::chrono::steady_clock::now();
        int launch = 0;
        for (int X = 0; X < m_npc; ++X) {
            const long long nX = m_pc_off[X + 1] - m_pc_off[X];
            if (nX == 0) continue;
            for (int Y = 0; Y < m_npc; ++Y) {
                const long long nY = m_pc_off[Y + 1] - m_pc_off[Y];
                if (nY == 0) continue;
                g.LA = X / m_cb; g.LB = X % m_cb; g.LC = Y / m_cb; g.LD = Y % m_cb;
                g.L = g.LA + g.LB + g.LC + g.LD + 1;
                g.rb = m_pc_pairs + m_pc_off[X];
                g.rk = m_pc_pairs + m_pc_off[Y];
                g.nk = nY;
                g.nq = nX * nY;
                // fixed one-f kernels (opt-in, Dec 31, 2026): one launch per unordered pair of classes, X != Y
                if (m_mdf && mdfOn(g.LC, g.LD, g.LA, g.LB)) continue;   // done as (Y, X)
                if (m_mdf && mdfOn(g.LA, g.LB, g.LC, g.LD)) {
                    g.shared_grad = m_natoms <= kSharedGradMaxAtoms;
                    g.prim1 = g.prim2 = false;
                    const size_t shm = g.shared_grad ? 3 * (size_t)m_natoms * sizeof(double) : 0;
                    hipStream_t st = m_streams[launch++ % kStreams];
                    if (!gradMdFLaunch(g.LA, g.LB, g.LC, g.LD, m_d, g, m_mdt, m_mdf_blocks > 0 ? m_mdf_blocks : (1LL << 31) - 1, shm, st))
                        return false;
                    if (hipGetLastError() != hipSuccess) return false;
                    if (prof) {
                        if (hipDeviceSynchronize() != hipSuccess) return false;
                        const auto tn = std::chrono::steady_clock::now();
                        char buf[128];
                        std::snprintf(buf, sizeof buf, "; (%d%d|%d%d) MD nq=%lld %.2f ms", g.LA, g.LB, g.LC, g.LD, g.nq,
                                      std::chrono::duration<double, std::milli>(tn - m_tprof).count());
                        m_prof += buf;
                        m_tprof = tn;
                    }
                    continue;
                }
                const int nAB = ncompOf(g.LA) * ncompOf(g.LB), nCD = ncompOf(g.LC) * ncompOf(g.LD);
                g.NS = nsimplex(g.L);
                g.ndq = nAB * nCD;
                // Primitive mode for an orientation whose bra has fewer Hermite entries than lanes (and
                // whose R^0 fits the thread-local array); its Dket then holds every ket primitive pair.
                const int e1 = nAB * nsimplex(g.LA + g.LB + 1), e2 = nCD * nsimplex(g.LC + g.LD + 1);
                g.prim1 = e1 < 32 && g.NS <= kPrimNS;
                g.prim2 = e2 < 32 && g.NS <= kPrimNS;
                const int dk1 = nAB * nsimplex(g.LC + g.LD) * (g.prim1 ? m_maxprim[Y] : 1);
                const int dk2 = nCD * nsimplex(g.LA + g.LB) * (g.prim2 ? m_maxprim[X] : 1);
                g.ndket = std::max(dk1, dk2);
                const bool big_sf = g.L > 9;  // stage 6b: f/g classes beyond the 24-entry sF layout
                g.per_warp = 2 * g.NS + sfSize(big_sf ? 20 : 10) + g.ndq + g.ndket;
                const int s = g.L + 1, s3 = s * s * s;
                const size_t maps = (size_t)((s3 + 3) / 4) * 4 * sizeof(short) + (size_t)g.NS * sizeof(int);
                g.shared_grad = m_natoms <= kSharedGradMaxAtoms;
                const size_t sgrad = g.shared_grad ? 3 * (size_t)m_natoms * sizeof(double) : 0;
                const long long maxBlocks = 8LL * m_sms;
                const size_t warp_bytes = (size_t)g.per_warp * sizeof(double);
                const int wpb = (int)std::min<size_t>(kMaxWarpsPerBlock, (kSharedBudget - sgrad - maps) / warp_bytes);
                // stage 6b (Claude Generated, Nov 2026): f/g classes with much work per quartet (estimate: bra Hermite
                // entries x ket Hermite simplex of both orientations), or whose per-warp scratch does not fit the shared
                // budget, run one block per quartet with the scratch in global memory (one slot per block, shared by
                // all such launches, so they all go to stream 0); every s/p/d class keeps the warp kernel of before
                const bool fg = g.LA > 2 || g.LB > 2 || g.LC > 2 || g.LD > 2;
                const long long work = (long long)e1 * nsimplex(g.LC + g.LD) + (long long)e2 * nsimplex(g.LA + g.LB);
                if (wpb >= 1 && !(fg && work >= kBlockModeWork)) {
                    hipStream_t st = m_streams[launch++ % kStreams];
                    const long long nb = std::min((g.nq + wpb - 1) / wpb, maxBlocks);
                    if (!big_sf)
                        grad2eWarpKernel<10><<<(unsigned)nb, 32 * wpb, sgrad + maps + (size_t)wpb * warp_bytes, st>>>(m_d, g);
                    else
                        grad2eWarpKernel<20><<<(unsigned)nb, 32 * wpb, sgrad + maps + (size_t)wpb * warp_bytes, st>>>(m_d, g);
                } else {
                    if (!fg || sgrad + maps > kSharedBudget) return false;
                    const long long slots = std::max<long long>(1, std::min<long long>(
                        8LL * m_sms, (long long)(kGlobalScratchBytes / warp_bytes)));
                    if (!ensureScratch((size_t)slots * warp_bytes)) return false;
                    const long long nb = std::min(g.nq, slots);
                    hipStream_t st = m_streams[0];
                    if (!big_sf)
                        grad2eBlockKernel<10><<<(unsigned)nb, kGradBS, sgrad + maps, st>>>(m_d, g, m_gws);
                    else
                        grad2eBlockKernel<20><<<(unsigned)nb, kGradBS, sgrad + maps, st>>>(m_d, g, m_gws);
                }
                if (hipGetLastError() != hipSuccess) return false;
                if (prof) {
                    if (hipDeviceSynchronize() != hipSuccess) return false;
                    const auto tn = std::chrono::steady_clock::now();
                    m_prof += fmt_class(g, std::chrono::duration<double, std::milli>(tn - m_tprof).count());
                    m_tprof = tn;
                }
            }
        }
        for (auto& st : m_streams)
            if (hipStreamSynchronize(st) != hipSuccess) return false;
        (void)hipEventRecord(m_e1);
        if (hipEventSynchronize(m_e1) != hipSuccess || hipGetLastError() != hipSuccess) return false;
        float kms = 0.0f;
        (void)hipEventElapsedTime(&kms, m_e0, m_e1);
        unsigned long long cnt = 0;
        if (hipMemcpy(grad, m_grad, 3 * (size_t)m_natoms * sizeof(double), hipMemcpyDeviceToHost) != hipSuccess
            || hipMemcpy(&cnt, m_counter, sizeof cnt, hipMemcpyDeviceToHost) != hipSuccess)
            return false;
        m_last_quartets = (long long)cnt;
        m_kernel_ms = kms;
        m_total_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return true;
    }

    std::string name() const override { return m_name; }
    long long lastQuartets() const override { return m_last_quartets; }
    std::string stats() const override
    {
        char buf[256];
        std::snprintf(buf, sizeof buf, "%lld quartets, kernels %.1f ms, incl. transfers %.1f ms, device memory %.1f MB",
                      m_last_quartets, m_kernel_ms, m_total_ms, m_bytes / 1.0e6);
        std::string md;
        if (m_mdf) md = ", fixed one-f kernels on";
        else if (!m_mdf_why.empty()) md = ", fixed one-f kernels off (" + m_mdf_why + ")";
        return std::string(buf) + md + m_prof;
    }
    void setBytes(size_t b) { m_bytes = b; }

private:
    template <typename T>
    bool alloc(T** p, size_t count)
    {
        if (hipMalloc(p, count * sizeof(T)) != hipSuccess) { *p = nullptr; return false; }
        m_owned.push_back(*p);
        return true;
    }
    /// Stage 6b: global per-warp scratch of the f/g classes, grown on demand (freed with m_owned).
    bool ensureScratch(size_t bytes)
    {
        if (bytes <= m_gws_bytes) return true;
        double* p = nullptr;
        if (hipMalloc(&p, bytes) != hipSuccess) { (void)hipGetLastError(); return false; }
        if (m_gws) {
            (void)hipDeviceSynchronize();  // earlier launches may still read the old slots
            (void)hipFree(m_gws);
            m_owned.erase(std::remove(m_owned.begin(), m_owned.end(), (void*)m_gws), m_owned.end());
        }
        m_owned.push_back(p);
        m_gws = p;
        m_gws_bytes = bytes;
        return true;
    }
    static constexpr size_t kGlobalScratchBytes = 256ull << 20;
    static constexpr long long kBlockModeWork = 8192;  // per-quartet work above which an f/g class runs block-wise
    double* m_gws = nullptr;
    size_t m_gws_bytes = 0;
    bool m_mdf = false;          // fixed one-f kernels set up (CURCUMA_QM_GPU_GRAD_MD_F=1)
    // diagnostics: CURCUMA_QM_GPU_GRAD_MD_F_BLOCKS (grid size), CURCUMA_QM_GPU_GRAD_MD_F_CLASS=abcd,... (only those classes).
    // Default: one lane per rectangle element, no grid-stride loop. With mdfBody force-inlined and a capped grid (lanes
    // doing several elements, e.g. _BLOCKS=64) the classes (32|01) and (32|10) came out wrong from the second loop
    // iteration of a lane on (formaldehyde tetramer, def2-TZVP: 1.2e-5 Eh/A; every other class 1e-12); with mdfBody
    // noinline (same source otherwise) all classes agree to 1e-12 at any grid size, so a code-generation fault of the
    // inlined, heavily spilling kernel is the likely cause (not proven). Claude Generated (Dec 31, 2026).
    long long m_mdf_blocks = 0;
    std::vector<int> m_mdf_only;
    bool mdfOn(int LA, int LB, int LC, int LD) const
    {
        const int code = ((LA * 10 + LB) * 10 + LC) * 10 + LD;
        return mdfClass(LA, LB, LC, LD)
            && (m_mdf_only.empty() || std::find(m_mdf_only.begin(), m_mdf_only.end(), code) != m_mdf_only.end());
    }
    GradMdF m_mdt;
    std::string m_mdf_why;
    int m_cb = 3, m_npc = 9;
    static std::string fmt_class(const GradArgs& g, double ms)
    {
        char buf[128];
        std::snprintf(buf, sizeof buf, "; (%d%d|%d%d) %s%s nq=%lld %.2f ms", g.LA, g.LB, g.LC, g.LD, g.prim1 ? "P" : "E",
                      g.prim2 ? "P" : "E", g.nq, ms);
        return buf;
    }

    static constexpr int kStreams = 8;
    DevTables m_d{};
    std::vector<void*> m_owned;
    std::vector<long long> m_pc_off;
    int *m_pc_pairs = nullptr, *m_width = nullptr, *m_sh_atom = nullptr;
    double *m_pp_ea = nullptr, *m_pp_eb = nullptr, *m_P = nullptr, *m_Pmax = nullptr, *m_grad = nullptr;
    double *m_Pa = nullptr, *m_Pb = nullptr, *m_Smax = nullptr;  // stage 6a (UHF), allocated by the first computeUHF()
    unsigned long long* m_counter = nullptr;
    hipStream_t m_streams[kStreams] = {};
    hipEvent_t m_e0 = nullptr, m_e1 = nullptr;
    int m_n = 0, m_ns = 0, m_natoms = 0, m_sms = 16;
    int m_maxprim[25] = {};
    long long m_last_quartets = 0;
    double m_kernel_ms = 0.0, m_total_ms = 0.0;
    size_t m_bytes = 0;
    std::string m_name = "rocm", m_prof;
    std::chrono::steady_clock::time_point m_tprof = std::chrono::steady_clock::now();
};

} // namespace

// 2e-gradient builder (QMGpuGrad2e*), or nullptr with a reason in `why`. `t` from
// qmint::buildEriGradGpuTables (cartesian, raised Hermite tables). Claude Generated (Q-G7).
// _kx (Oct 2026): compute() takes the exchange weight, entry renamed with the vtable; _uhf (Nov 2026, stage 6a):
// computeUHF() appended to the vtable, renamed again. HIP (WP4): same signature as curcuma_cuda_create_qm_grad2e_uhf.
extern "C" void* curcuma_rocm_create_qm_grad2e_uhf(const qmint::QMGpuEriTables* t, const qmint::QMGpuGradExtra* x, int device,
                                               char* why, int whylen)
{
    if (device >= 0 && hipSetDevice(device) != hipSuccess) { setWhy(why, whylen, "hipSetDevice failed"); return nullptr; }
    (void)hipFree(nullptr);  // context creation
    size_t free0 = 0, total = 0;
    qmhip::memInfo(free0, total);
    auto b = std::make_unique<QmGpuGrad2eHip>();
    std::string err;
    if (!b->init(t, x, device, err)) {
        (void)hipGetLastError();
        setWhy(why, whylen, err);
        return nullptr;
    }
    size_t free1 = 0;
    qmhip::memInfo(free1, total);
    b->setBytes(free0 > free1 ? free0 - free1 : 0);
    return static_cast<qmint::QMGpuGrad2e*>(b.release());
}
