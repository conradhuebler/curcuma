/*
 * < Integral-direct Coulomb matrix without exchange (J engine), device >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */
// Claude Generated (Dec 2026). A pure density functional needs J but not K. Without K the shell quartets need not be formed: the
// density is folded into the Hermite basis once per ket pair, the potential is unfolded once per bra pair (J engine: C. A. White,
// M. Head-Gordon, J. Chem. Phys. 104, 2620 (1996); on GPUs I. S. Ufimtsev, T. J. Martinez, J. Chem. Theory Comput. 5, 1004 (2009)):
//   D_l(h')  = (-1)^|h'| sum_cd P_cd F_l^cd(h')                                    per ket primitive pair l (exponent q, centre Q)
//   V_k(h)   = sum_l pref / sqrt(p + q) sum_h' D_l(h') R_{h + h'}(rho, P - Q)      per bra primitive pair k (exponent p, centre P)
//   J_ab     = sum_k sum_h F_k^ab(h) V_k(h)
// F: Hermite expansion with contraction coefficients (mdInit; F / p here), pref = 2 pi^(5/2), R as in qm_gpu_direct_md_impl.cuh.
//
// No permutational symmetry between bra and ket: each thread owns one bra pair and a segment of its kets (blockIdx.y) and adds its
// sum to V once, and the screening is one comparison. Kets are sorted by w = (Schwarz factor) x (largest |P| of the shell pair); a bra with factor s
// stops at the first ket with s w < thr. The kets with s w < fp32_bound are done by a second kernel in FP32: their rounding error is
// about 1e-7 of a small number. One kernel per pair of Hermite classes (La + Lb, Lc + Ld),
// for the pairs with LP + LQ <= 8, which cover s, p, d shells; the rest (f and g with high partners) goes to kernels with loops.
//
// SYCL: the lanes of a sub-group walk the same ket range together (neighbouring bras have nearly the same factor), so a ket record
// is read once per sub-group.

#include "qm_gpu_direct_j.cuh"
#include "qm_gpu_direct_md_impl.cuh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace {

using qmgpu::JArgs;
using qmgpu::JEngine;
using qmgpu::kJClasses;
using qmgpu::kJFast;
using qmgpu::kJMaxL;

constexpr int kJBlock = 64;
constexpr int kJFlush = 32;   // kets per FP32 partial sum
/// Kets per lane of a launch with `work` interactions: at most 256, less when that would give fewer tasks than about four per hardware
/// thread, down to a limit that falls with the cost of a ket (the last lane keeps the card waiting).
inline int jSegment(int LP, int LQ, double work)
{
    const int L = LP + LQ, least = qmgpu::jFast(LP, LQ) ? std::max(8, 256 / (1 + L * L / 2)) : 4;
    return std::max(least, (int)std::min(256.0, work / (16.0 * 8192.0)));
}

/// Kets of a class with s w >= x (weights descending).
__device__ __forceinline__ int jCount(const double* __restrict__ w, int n, double s, double x)
{
    int lo = 0, hi = n;
    while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (s * w[mid] >= x) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/// Bra pairs [b0, b0 + nb) of class LP, all kets of class LQ with tlo <= s w < thi.
template <typename RT, int LP, int LQ>
__global__ void jKernel(DevTables d, MdTables m, JArgs g, long long b0, int nb, int seg0, int seg, double thi, double tlo)
{
    constexpr bool F32 = std::is_same<RT, float>::value;
    constexpr int L = LP + LQ, NS = nSim(L), NP = nSim(LP), NQ = nSim(LQ);
    constexpr int REC = (F32 ? 7 : 4) + NQ;
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const bool on = id < nb;
    const double* __restrict__ w = g.kw + g.kfirst[LQ];
    int l0 = 0, l1 = 0;
    long long pos = 0;
    int k = 0;
    if (on) {
        pos = b0 + id;
        const double s = g.bs[g.bfirst[LP] + pos];
        k = g.bk[g.bfirst[LP] + pos];
        l0 = jCount(w, g.nk[LQ], s, thi);
        l1 = jCount(w, g.nk[LQ], s, tlo);
        const int a = (seg0 + (int)blockIdx.y) * seg;
        l0 = l0 > a ? l0 : a;
        l1 = l1 < a + seg ? l1 : a + seg;
        if (l1 < l0) l1 = l0;
    }
#ifdef USE_SYCL
    const auto sg = syclrt::tw::get_sub_group();
    const int la = sycl::reduce_over_group(sg, l1 > l0 ? l0 : 0x7fffffff, sycl::minimum<int>());
    const int le = sycl::reduce_over_group(sg, l1 > l0 ? l1 : 0, sycl::maximum<int>());
    if (la >= le) return;   // the same for the whole sub-group
#else
    const int la = l0, le = l1;
    if (la >= le) return;
#endif
    const double p = d.pp_p[k], Px = d.pp_P[3 * k], Py = d.pp_P[3 * k + 1], Pz = d.pp_P[3 * k + 2];
    // FP32: coordinates as sums of two floats, so that short distances keep their digits
    const RT Pxh = (RT)Px, Pyh = (RT)Py, Pzh = (RT)Pz, pr = (RT)p;
    const RT Pxl = (RT)(Px - (double)Pxh), Pyl = (RT)(Py - (double)Pyh), Pzl = (RT)(Pz - (double)Pzh);
    const RT* __restrict__ rec0 = nullptr;
    if constexpr (F32) rec0 = g.kf + g.ffirst[LQ];
    else rec0 = g.kd + g.dfirst[LQ];
    double vd[NP];
    RT v[NP];
    sfor<NP>([&](auto H) { vd[decltype(H)::value] = 0.0; v[decltype(H)::value] = RT(0); });
    int left = kJFlush;
    for (int l = la; l < le; ++l) {
        const RT* __restrict__ r = rec0 + (size_t)l * REC;
        RT Wx, Wy, Wz, q;
        if constexpr (F32) {
            Wx = (Pxh - r[0]) + (Pxl - r[3]);
            Wy = (Pyh - r[1]) + (Pyl - r[4]);
            Wz = (Pzh - r[2]) + (Pzl - r[5]);
            q = r[6];
        } else {
            Wx = Px - r[0];
            Wy = Py - r[1];
            Wz = Pz - r[2];
            q = r[3];
        }
        const RT* __restrict__ D = r + (F32 ? 7 : 4);
        RT u, rho;
#ifdef USE_SYCL
        if constexpr (F32) u = sycl::rsqrt(pr + q);
        else u = syclrt::m_rsqrt(pr + q);
#else
        if constexpr (F32) u = 1.0f / sqrtf(pr + q);
        else u = 1.0 / sqrt(pr + q);
#endif
        rho = pr * q * u * u;
        const RT T = rho * (Wx * Wx + Wy * Wy + Wz * Wz);
        RT Fb[L + 1];
#ifdef USE_SYCL
        if constexpr (F32) boysIntel<float, L>(T, Fb, m.boys_f32, d);
        else boysIntel<double, L>(T, Fb, d.boys_f, d);
        RT b = on && l >= l0 && l < l1 ? u : RT(0);   // a lane outside its own range adds zeros
#else
        if constexpr (F32)
            boysF32<L>(T, Fb, m.boys_f32, d.boys_ntab, (float)d.boys_dT, (float)(d.boys_dT - (double)(float)d.boys_dT), (float)d.boys_Tmax);
        else boysDev(L, T, Fb, d);
        RT b = u;
#endif
        sfor<L + 1>([&](auto N) { Fb[decltype(N)::value] *= b; b *= RT(-2) * rho; });
        // R^n in place, level n overwrites 1 <= t+u+v <= L-n from the highest index down (as mdBody)
        RT R[NS];
        R[0] = Fb[L];
        sfor<L>([&](auto NI) {
            constexpr int n = L - 1 - decltype(NI)::value;
            sfor<NS - 1>([&](auto K) {
                constexpr int h = NS - 1 - decltype(K)::value;
                constexpr Tuv x = tuvOf(L, h);
                if constexpr (x.t + x.u + x.v <= L - (L - 1 - decltype(NI)::value)) {
                    if constexpr (x.v > 0) {
                        RT a = Wz * R[sidx(L, x.t, x.u, x.v - 1)];
                        if constexpr (x.v >= 2) a += RT(x.v - 1) * R[sidx(L, x.t, x.u, x.v - 2)];
                        R[h] = a;
                    } else if constexpr (x.u > 0) {
                        RT a = Wy * R[sidx(L, x.t, x.u - 1, x.v)];
                        if constexpr (x.u >= 2) a += RT(x.u - 1) * R[sidx(L, x.t, x.u - 2, x.v)];
                        R[h] = a;
                    } else {
                        RT a = Wx * R[sidx(L, x.t - 1, x.u, x.v)];
                        if constexpr (x.t >= 2) a += RT(x.t - 1) * R[sidx(L, x.t - 2, x.u, x.v)];
                        R[h] = a;
                    }
                }
            });
            R[0] = Fb[n];
        });
        sfor<NQ>([&](auto HQ) {
            constexpr int hq = decltype(HQ)::value;
            constexpr Tuv y = tuvOf(LQ, hq);
            const RT dq = D[hq];
            sfor<NP>([&](auto HP) {
                constexpr int hp = decltype(HP)::value;
                constexpr Tuv x = tuvOf(LP, hp);
                v[hp] += dq * R[sidx(L, x.t + y.t, x.u + y.u, x.v + y.v)];
            });
        });
        if constexpr (F32) {
            if (--left == 0) {
                left = kJFlush;
                sfor<NP>([&](auto H) { constexpr int h = decltype(H)::value; vd[h] += (double)v[h]; v[h] = RT(0); });
            }
        }
    }
    if (!on || l1 <= l0) return;
    double* out = g.V + g.vfirst[LP] + pos * NP;
    sfor<NP>([&](auto H) { constexpr int h = decltype(H)::value; atomicAdd(out + h, vd[h] + (double)v[h]); });
}

/// jKernel for the other pairs of classes, L = LP + LQ = 7 .. 16: the array sizes are known to the compiler, the steps come from
/// tables (jInit), so the code stays small. g.ops: recursion steps {target, parent, grandparent, axis + 4 factor} by falling
/// degree, the steps of level n start at op_start[L - n]; g.rows: index of R(t, u, 0).
template <typename RT, int L>
__global__ void jLoopKernel(DevTables d, MdTables m, JArgs g, int LP, int LQ, long long b0, int nb, int seg0, int seg, double thi, double tlo)
{
    constexpr bool F32 = std::is_same<RT, float>::value;
    constexpr int NPmax = nSim(L < kJClasses - 1 ? L : kJClasses - 1);
    const int NP = nSim(LP), REC = (F32 ? 7 : 4) + nSim(LQ);
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const bool on = id < nb;
    const double* __restrict__ w = g.kw + g.kfirst[LQ];
    int l0 = 0, l1 = 0, k = 0;
    long long pos = 0;
    if (on) {
        pos = b0 + id;
        const double s = g.bs[g.bfirst[LP] + pos];
        k = g.bk[g.bfirst[LP] + pos];
        l0 = jCount(w, g.nk[LQ], s, thi);
        l1 = jCount(w, g.nk[LQ], s, tlo);
        const int a = (seg0 + (int)blockIdx.y) * seg;
        l0 = l0 > a ? l0 : a;
        l1 = l1 < a + seg ? l1 : a + seg;
        if (l1 < l0) l1 = l0;
    }
#ifdef USE_SYCL
    const auto sg = syclrt::tw::get_sub_group();
    const int la = sycl::reduce_over_group(sg, l1 > l0 ? l0 : 0x7fffffff, sycl::minimum<int>());
    const int le = sycl::reduce_over_group(sg, l1 > l0 ? l1 : 0, sycl::maximum<int>());
#else
    const int la = l0, le = l1;
#endif
    if (la >= le) return;
    const double p = d.pp_p[k], Px = d.pp_P[3 * k], Py = d.pp_P[3 * k + 1], Pz = d.pp_P[3 * k + 2];
    const RT Pxh = (RT)Px, Pyh = (RT)Py, Pzh = (RT)Pz, pr = (RT)p;
    const RT Pxl = (RT)(Px - (double)Pxh), Pyl = (RT)(Py - (double)Pyh), Pzl = (RT)(Pz - (double)Pzh);
    const RT* __restrict__ rec0 = nullptr;
    if constexpr (F32) rec0 = g.kf + g.ffirst[LQ];
    else rec0 = g.kd + g.dfirst[LQ];
    const unsigned short* __restrict__ ops = g.ops + g.op_first[L];
    const int* __restrict__ start = g.op_start + L * (kJMaxL + 2);
    const int* __restrict__ rows = g.rows + L * (kJMaxL + 1) * (kJMaxL + 1);
    const int nops = start[0];
    double vd[NPmax];
    RT v[NPmax], R[nSim(L)];
    for (int h = 0; h < NP; ++h) { vd[h] = 0.0; v[h] = RT(0); }
    int left = kJFlush;
    for (int l = la; l < le; ++l) {
        const RT* __restrict__ r = rec0 + (size_t)l * REC;
        RT W[3], q;
        if constexpr (F32) {
            W[0] = (Pxh - r[0]) + (Pxl - r[3]);
            W[1] = (Pyh - r[1]) + (Pyl - r[4]);
            W[2] = (Pzh - r[2]) + (Pzl - r[5]);
            q = r[6];
        } else {
            W[0] = Px - r[0];
            W[1] = Py - r[1];
            W[2] = Pz - r[2];
            q = r[3];
        }
        const RT* __restrict__ D = r + (F32 ? 7 : 4);
        RT u;
#ifdef USE_SYCL
        if constexpr (F32) u = sycl::rsqrt(pr + q);
        else u = syclrt::m_rsqrt(pr + q);
#else
        if constexpr (F32) u = 1.0f / sqrtf(pr + q);
        else u = 1.0 / sqrt(pr + q);
#endif
        const RT rho = pr * q * u * u, T = rho * (W[0] * W[0] + W[1] * W[1] + W[2] * W[2]);
        RT Fb[L + 1];
#ifdef USE_SYCL
        if constexpr (F32) boysIntel<float, L>(T, Fb, m.boys_f32, d);
        else boysIntel<double, L>(T, Fb, d.boys_f, d);
        RT b = on && l >= l0 && l < l1 ? u : RT(0);
#else
        if constexpr (F32)
            boysF32<L>(T, Fb, m.boys_f32, d.boys_ntab, (float)d.boys_dT, (float)(d.boys_dT - (double)(float)d.boys_dT), (float)d.boys_Tmax);
        else boysDev(L, T, Fb, d);
        RT b = u;
#endif
        for (int n = 0; n <= L; ++n) { Fb[n] *= b; b *= RT(-2) * rho; }
        R[0] = Fb[L];
        for (int n = L - 1; n >= 0; --n) {
            for (int o = start[L - n]; o < nops; ++o) {
                const unsigned short* op = ops + 4 * o;
                const int ax = op[3] & 3, c = op[3] >> 2;
                const RT x = ax == 0 ? W[0] : ax == 1 ? W[1] : W[2];
                R[op[0]] = c > 0 ? x * R[op[1]] + RT(c) * R[op[2]] : x * R[op[1]];
            }
            R[0] = Fb[n];
        }
        int hq = 0;
        for (int t2 = 0; t2 <= LQ; ++t2)
            for (int u2 = 0; u2 <= LQ - t2; ++u2)
                for (int v2 = 0; v2 <= LQ - t2 - u2; ++v2, ++hq) {
                    const RT dq = D[hq];
                    int hp = 0;
                    for (int t1 = 0; t1 <= LP; ++t1)
                        for (int u1 = 0; u1 <= LP - t1; ++u1) {
                            const int row = rows[(t1 + t2) * (kJMaxL + 1) + u1 + u2] + v2;
                            for (int v1 = 0; v1 <= LP - t1 - u1; ++v1, ++hp) v[hp] += dq * R[row + v1];
                        }
                }
        if (F32 && --left == 0) {
            left = kJFlush;
            for (int h = 0; h < NP; ++h) { vd[h] += (double)v[h]; v[h] = RT(0); }
        }
    }
    if (!on || l1 <= l0) return;
    double* out = g.V + g.vfirst[LP] + pos * NP;
    for (int h = 0; h < NP; ++h) atomicAdd(out + h, vd[h] + (double)v[h]);
}

/// The pairs of jFast() == false (L = LP + LQ from 7 on: class 7 with class 0), one kernel per L and precision, spread over the parts.
template <typename RT, int L>
bool jLoopHere(const DevTables& d, const MdTables& m, const JArgs& g, int LP, int LQ, long long b0, int nb, int seg0, int nseg, int seg, double thi,
               double tlo, cudaStream_t st)
{
    if constexpr (L > qmgpu::kJMaxL) return false;
    else {
        if (LP + LQ != L) return jLoopHere<RT, L + 1>(d, m, g, LP, LQ, b0, nb, seg0, nseg, seg, thi, tlo, st);
        if constexpr (L % QM_MD_PARTS == QM_MD_PART) {
            jLoopKernel<RT, L><<<dim3((unsigned)((nb + kJBlock - 1) / kJBlock), (unsigned)nseg, 1), kJBlock, 0, st>>>(d, m, g, LP, LQ, b0, nb, seg0,
                                                                                                                    seg, thi, tlo);
            return true;
        } else
            return false;
    }
}

template <typename RT, int LP, int LQ>
bool jLaunchHere(const DevTables& d, const MdTables& m, const JArgs& g, long long b0, int nb, int seg0, int nseg, int seg,
                 double thi, double tlo, cudaStream_t st)
{
    if constexpr (qmgpu::jFast(LP, LQ) && qmgpu::jPart(LP, LQ, QM_MD_PARTS) == QM_MD_PART) {
        jKernel<RT, LP, LQ><<<dim3((unsigned)((nb + kJBlock - 1) / kJBlock), (unsigned)nseg, 1), kJBlock, 0, st>>>(d, m, g, b0, nb, seg0, seg, thi, tlo);
        return true;
    } else
        return false;
}

#if QM_MD_PART == 0
/// Own Hermite table, thread = (primitive pair, function pair): as mdBuildFKernel, for any transform and shells up to g.
__global__ void jTableKernel(DevTables d, JArgs g, const int* __restrict__ pp_i, int npp, double* __restrict__ F)
{
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= (long long)npp * g.maxab) return;
    const int k = (int)(id / g.maxab), ab = (int)(id % g.maxab), i = pp_i[k];
    const int A = d.pr_A[i], B = d.pr_B[i], wa = g.sh_w[A], wb = g.sh_w[B];
    if (ab >= wa * wb) return;
    const int am = ab / wb, bm = ab % wb, ncA = d.sh_ncomp[A], ncB = d.sh_ncomp[B], Lab = g.pr_L[i], nh = nSim(Lab);
    int LA = 0;
    while (ncomp(LA) < ncA) ++LA;
    const int LB = Lab - LA;
    const int sT = (LA + 1) * (LB + 1), sI = LB + 1, sz = (Lab + 1) * sT;
    const double* E = d.E + d.pp_E_off[k];
    const int tA = d.sh_T_off[A], tB = d.sh_T_off[B];
    double* out = F + g.F_off[k] + (long long)ab * nh;
    for (int h = 0; h < nh; ++h) out[h] = 0.0;
    for (int a = 0; a < ncA; ++a) {
        const double ta = tA < 0 ? (a == am ? 1.0 : 0.0) : d.T[tA + a * wa + am];
        if (ta == 0.0) continue;
        const int* la = d.lmn + d.sh_lmn_off[A] + 3 * a;
        for (int b = 0; b < ncB; ++b) {
            const double tb = tB < 0 ? (b == bm ? 1.0 : 0.0) : d.T[tB + b * wb + bm];
            if (tb == 0.0) continue;
            const int* lb = d.lmn + d.sh_lmn_off[B] + 3 * b;
            const double c = ta * tb * d.coef[d.sh_coef_off[A] + a * d.sh_nprim[A] + d.pp_ia[k]]
                * d.coef[d.sh_coef_off[B] + b * d.sh_nprim[B] + d.pp_ib[k]] / d.pp_p[k];
            int h = 0;
            for (int t = 0; t <= Lab; ++t)
                for (int u = 0; u <= Lab - t; ++u)
                    for (int v = 0; v <= Lab - t - u; ++v, ++h) {
                        if (t > la[0] + lb[0] || u > la[1] + lb[1] || v > la[2] + lb[2]) continue;
                        out[h] += c * E[t * sT + la[0] * sI + lb[0]] * E[sz + u * sT + la[1] * sI + lb[1]] * E[2 * sz + v * sT + la[2] * sI + lb[2]];
                    }
        }
    }
}

/// Ket records of this build: thread = one ket position. n64 / n32 values per record: 4 + nh, 7 + nh.
__global__ void jDensityKernel(DevTables d, JArgs g, const int* __restrict__ kk, int L, double* __restrict__ kd,
                               float* __restrict__ kf)
{
    const int pos = blockIdx.x * blockDim.x + threadIdx.x;
    if (pos >= g.nk[L]) return;
    const int k = kk[2 * (g.kfirst[L] + pos)], i = kk[2 * (g.kfirst[L] + pos) + 1];
    const int A = d.pr_A[i], B = d.pr_B[i], oA = d.sh_out_first[A], oB = d.sh_out_first[B];
    const int na = g.sh_w[A], nb = g.sh_w[B];
    const int nh = (L + 1) * (L + 2) * (L + 3) / 6;
    double* o = kd + g.dfirst[L] + (long long)pos * (4 + nh);
    float* f = kf + g.ffirst[L] + (long long)pos * (7 + nh);
    for (int x = 0; x < 3; ++x) {
        const double c = d.pp_P[3 * k + x];
        o[x] = c;
        f[x] = (float)c;
        f[3 + x] = (float)(c - (double)f[x]);
    }
    const double q = d.pp_p[k];
    o[3] = q;
    f[6] = (float)q;
    double fac = A != B ? 2.0 : 1.0;   // P_cd and P_dc
    if (!g.F_has_p) fac /= q;
    const double* F = g.F + g.F_off[k];
    int h = 0;
    for (int t = 0; t <= L; ++t)
        for (int u = 0; u <= L - t; ++u)
            for (int v = 0; v <= L - t - u; ++v, ++h) {
                double s = 0.0;
                for (int a = 0; a < na; ++a)
                    for (int b = 0; b < nb; ++b) s += F[(a * nb + b) * nh + h] * d.P[(size_t)(oA + a) * d.n_out + oB + b];
                s *= ((t + u + v) & 1) ? -fac : fac;
                o[4 + h] = s;
                f[7 + h] = (float)s;
            }
}

/// J_ab of shell pair i, thread = (pair, ab); both triangles are written.
__global__ void jUnfoldKernel(DevTables d, JArgs g, long long npair)
{
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= npair * g.maxab) return;
    const long long i = id / g.maxab;
    const int ab = (int)(id % g.maxab);
    const int A = d.pr_A[i], B = d.pr_B[i];
    const int na = g.sh_w[A], nb = g.sh_w[B];
    if (ab >= na * nb) return;
    const int L = g.pr_L[i], nh = (L + 1) * (L + 2) * (L + 3) / 6;
    double J = 0.0;
    for (int k = d.pr_prim_off[i]; k < d.pr_prim_off[i] + d.pr_nprim[i]; ++k) {
        const double *F = g.F + g.F_off[k] + (long long)ab * nh, *V = g.V + g.voff[k];
        double s = 0.0;
        for (int h = 0; h < nh; ++h) s += F[h] * V[h];
        J += g.F_has_p ? s : s / d.pp_p[k];
    }
    J *= d.pref;
    const size_t a = d.sh_out_first[A] + ab / nb, b = d.sh_out_first[B] + ab % nb;
    d.J[a * d.n_out + b] = J;
    if (A != B) d.J[b * d.n_out + a] = J;
}
#endif

} // namespace

namespace qmgpu {

bool QM_MD_CAT(jLaunch, QM_MD_PART)(bool fp32, int LP, int LQ, const DevTables& d, const MdTables& m, const JArgs& g, long long b0, int nb,
                                    int seg0, int nseg, int seg, double thi, double tlo, cudaStream_t st)
{
    if (!jFast(LP, LQ))
        return fp32 ? jLoopHere<float, kJFast>(d, m, g, LP, LQ, b0, nb, seg0, nseg, seg, thi, tlo, st)
                    : jLoopHere<double, kJFast>(d, m, g, LP, LQ, b0, nb, seg0, nseg, seg, thi, tlo, st);
#define QJ_CASE(p, q) \
    case p * kJFast + q: \
        return fp32 ? jLaunchHere<float, p, q>(d, m, g, b0, nb, seg0, nseg, seg, thi, tlo, st) : jLaunchHere<double, p, q>(d, m, g, b0, nb, seg0, nseg, seg, thi, tlo, st);
#define QJ_ROW(p) QJ_CASE(p, 0) QJ_CASE(p, 1) QJ_CASE(p, 2) QJ_CASE(p, 3) QJ_CASE(p, 4) QJ_CASE(p, 5) QJ_CASE(p, 6)
    switch (LP * kJFast + LQ) {
        QJ_ROW(0)
        QJ_ROW(1)
        QJ_ROW(2)
        QJ_ROW(3)
        QJ_ROW(4)
        QJ_ROW(5)
        QJ_ROW(6)
    default: return false;
    }
#undef QJ_ROW
#undef QJ_CASE
}

#if QM_MD_PART == 0
using JPartFn = bool (*)(bool, int, int, const DevTables&, const MdTables&, const JArgs&, long long, int, int, int, int, double, double, cudaStream_t);
#if QM_MD_PARTS > 1
#define QJ_DECL(k) bool jLaunch_p##k(bool, int, int, const DevTables&, const MdTables&, const JArgs&, long long, int, int, int, int, double, double, cudaStream_t);
QJ_DECL(1) QJ_DECL(2) QJ_DECL(3) QJ_DECL(4) QJ_DECL(5) QJ_DECL(6)
#undef QJ_DECL
static_assert(QM_MD_PARTS == 7, "one declaration per part");
static const JPartFn kJPart[QM_MD_PARTS] = { jLaunch_p0, jLaunch_p1, jLaunch_p2, jLaunch_p3, jLaunch_p4, jLaunch_p5, jLaunch_p6 };
#else
static const JPartFn kJPart[1] = { jLaunch_p0 };
#endif

void jLists(const qmint::QMGpuEriTables* t, JEngine& e)
{
    const int npp = t->nprimpair;
    e.cls.assign(npp, 0);
    e.sh_pair.assign(npp, 0);
    e.ps.assign(t->pp_schwarz, t->pp_schwarz + npp);
    e.prA.assign(t->pr_A, t->pr_A + t->npair);
    e.prB.assign(t->pr_B, t->pr_B + t->npair);
    e.sh_L.assign(t->sh_L, t->sh_L + t->nshell);
    e.sh_w.assign(t->sh_out_width, t->sh_out_width + t->nshell);
    for (int i = 0; i < t->npair; ++i) {
        const int la = t->sh_L[t->pr_A[i]], lb = t->sh_L[t->pr_B[i]];
        for (int k = t->pr_prim_off[i]; k < t->pr_prim_off[i] + t->pr_nprim[i]; ++k) {
            e.cls[k] = la + lb;
            e.sh_pair[k] = i;
        }
    }
}

bool jInit(const DevTables& d, const MdTables& m, bool m_ok, JEngine& e, std::vector<void*>& owned, std::string& why)
{
    e.ok = false;
    const int npp = (int)e.ps.size();
    for (const int c : e.cls)
        if (c >= kJClasses) { why = "shell beyond g"; return false; }
    std::vector<int> bk;
    std::vector<long long> voff(npp, 0);
    e.bs.clear();
    e.nV = 0;
    long long nd = 0, nf = 0;
    for (int L = 0; L < kJClasses; ++L) {
        const int nh = nSim(L);
        const size_t first = bk.size();
        for (int k = 0; k < npp; ++k)
            if (e.cls[k] == L) bk.push_back(k);
        std::stable_sort(bk.begin() + first, bk.end(), [&](int a, int b) { return e.ps[a] > e.ps[b]; });
        e.bfirst[L] = e.a.bfirst[L] = e.a.kfirst[L] = (long long)first;
        e.a.vfirst[L] = e.nV;
        for (size_t b = first; b < bk.size(); ++b) {
            voff[bk[b]] = e.nV + (long long)(b - first) * nh;
            e.bs.push_back(e.ps[bk[b]]);
        }
        const long long n = (long long)(bk.size() - first);
        e.a.dfirst[L] = nd;
        e.a.ffirst[L] = nf;
        e.nV += n * nh;
        nd += n * (4 + nh);
        nf += n * (7 + nh);
    }
    e.bfirst[kJClasses] = (long long)bk.size();
    double *dbs = nullptr, *V = nullptr;
    int* dbk = nullptr;
    long long* dvo = nullptr;
    const auto get = [&](auto** p, long long count) {
        if (cudaMalloc(p, (size_t)std::max<long long>(1, count) * sizeof(**p)) != cudaSuccess) { *p = nullptr; return false; }
        owned.push_back(*p);
        return true;
    };
    if (!upload(&dbs, e.bs.data(), e.bs.size(), owned) || !upload(&dbk, bk.data(), bk.size(), owned)
        || !upload(&dvo, voff.data(), voff.size(), owned) || !get(&V, e.nV) || !get(&e.dev_kk, 2LL * npp) || !get(&e.dev_kw, npp)
        || !get(&e.dev_kd, nd) || !get(&e.dev_kf, nf)) {
        cudaGetLastError();
        why = "device memory for the J engine";
        return false;
    }
    // Tables of jLoopKernel for every L
    std::vector<unsigned short> ops;
    std::vector<int> start((kJMaxL + 1) * (kJMaxL + 2), 0), rows((kJMaxL + 1) * (kJMaxL + 1) * (kJMaxL + 1), 0);
    for (int L = 0; L <= kJMaxL; ++L) {
        e.a.op_first[L] = (int)ops.size();
        int count = 0;
        for (int deg = L; deg >= 1; --deg) {
            start[L * (kJMaxL + 2) + deg] = count;   // first step of degree <= deg
            for (int t = 0; t <= deg; ++t)
                for (int u = 0; u <= deg - t; ++u) {
                    const int v = deg - t - u, ax = v > 0 ? 2 : u > 0 ? 1 : 0, c = (v > 0 ? v : u > 0 ? u : t) - 1;
                    const int dt = ax == 0, du = ax == 1, dv = ax == 2;
                    ops.push_back((unsigned short)sidx(L, t, u, v));
                    ops.push_back((unsigned short)sidx(L, t - dt, u - du, v - dv));
                    ops.push_back((unsigned short)(c > 0 ? sidx(L, t - 2 * dt, u - 2 * du, v - 2 * dv) : 0));
                    ops.push_back((unsigned short)(ax + 4 * c));
                    ++count;
                }
        }
        start[L * (kJMaxL + 2)] = count;             // number of steps
        for (int t = 0; t <= L; ++t)
            for (int u = 0; u <= L - t; ++u) rows[(L * (kJMaxL + 1) + t) * (kJMaxL + 1) + u] = sidx(L, t, u, 0);
    }
    unsigned short* dops = nullptr;
    int *dst = nullptr, *drw = nullptr;
    if (!upload(&dops, ops.data(), ops.size(), owned) || !upload(&dst, start.data(), start.size(), owned) || !upload(&drw, rows.data(), rows.size(), owned)) {
        why = "device memory for the J engine";
        return false;
    }
    e.a.ops = dops;
    e.a.op_start = dst;
    e.a.rows = drw;

    // Hermite table: the one of the J/K kernels, or an own one when f or g shells (or cartesian d) are present
    const int npair = (int)e.prA.size();
    std::vector<int> prL(npair);
    std::vector<long long> foff(npp, 0);
    bool own = !m_ok;
    e.a.maxab = 1;
    for (int i = 0; i < npair; ++i) {
        prL[i] = e.sh_L[e.prA[i]] + e.sh_L[e.prB[i]];
        own = own || e.sh_L[e.prA[i]] > 2 || e.sh_L[e.prB[i]] > 2;
        e.a.maxab = std::max(e.a.maxab, e.sh_w[e.prA[i]] * e.sh_w[e.prB[i]]);
    }
    int *dw = nullptr, *dL = nullptr;
    if (!upload(&dw, e.sh_w.data(), e.sh_w.size(), owned) || !upload(&dL, prL.data(), prL.size(), owned)) {
        why = "device memory for the J engine";
        return false;
    }
    e.a.sh_w = dw;
    e.a.pr_L = dL;
    long long nF = 0;
    if (own) {
        for (int k = 0; k < npp; ++k) {
            const int i = e.sh_pair[k];
            foff[k] = nF;
            nF += (long long)e.sh_w[e.prA[i]] * e.sh_w[e.prB[i]] * nSim(prL[i]);
        }
        size_t free_b = 0, total_b = 0;
        cudaMemGetInfo(&free_b, &total_b);
        double* F = nullptr;
        long long* dfo = nullptr;
        int* dpi = nullptr;
        if (8.0 * (double)nF > 0.5 * (double)free_b || !upload(&dfo, foff.data(), foff.size(), owned)
            || !upload(&dpi, e.sh_pair.data(), e.sh_pair.size(), owned) || !get(&F, nF)) {
            cudaGetLastError();
            why = "device memory for the Hermite table of the J engine";
            return false;
        }
        e.a.F_off = dfo;
        jTableKernel<<<(unsigned)(((long long)npp * e.a.maxab + 127) / 128), 128>>>(d, e.a, dpi, npp, F);
        if (cudaDeviceSynchronize() != cudaSuccess || cudaGetLastError() != cudaSuccess) { why = "Hermite table kernel"; return false; }
        e.a.F = F;
        e.a.F_has_p = true;
    } else {
        e.a.F = m.F;
        e.a.F_off = m.F_off;
#ifdef USE_SYCL
        e.a.F_has_p = true;
#else
        e.a.F_has_p = false;
#endif
    }
    e.bytes = (size_t)nF * 8 + (size_t)(e.nV + nd) * 8 + (size_t)nf * 4 + (size_t)npp * 36;
    e.a.bs = dbs;
    e.a.bk = dbk;
    e.a.voff = dvo;
    e.a.V = V;
    e.a.kw = e.dev_kw;
    e.a.kd = e.dev_kd;
    e.a.kf = e.dev_kf;
    e.ok = true;
    return true;
}

bool jBuild(const DevTables& d, const MdTables& m, JEngine& e, double thr, double fp32_bound, const cudaStream_t* streams, int nstreams)
{
    const cudaStream_t st = streams[0];
    int launch = 0;
    const size_t ns = (size_t)d.nshell;
    e.pmax.resize(ns * ns);
    if (cudaMemcpy(e.pmax.data(), d.Pmax, ns * ns * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) return false;
    if (!m.boys_f32) fp32_bound = 0.0;
    fp32_bound = std::max(fp32_bound, 0.0);
    // kets of this build: largest weight first, without those that no bra can use
    const int npp = (int)e.ps.size();
    double smax = 0.0;
    for (int L = 0; L < kJClasses; ++L)
        if (e.bfirst[L + 1] > e.bfirst[L]) smax = std::max(smax, e.bs[e.bfirst[L]]);
    std::vector<std::pair<double, int>> list[kJClasses];
    for (int k = 0; k < npp; ++k) {
        const int i = e.sh_pair[k];
        const double w = e.ps[k] * e.pmax[(size_t)e.prA[i] * ns + e.prB[i]];
        if (w > 0.0 && w * smax >= thr) list[e.cls[k]].push_back({ w, k });
    }
    e.kk.assign(2 * (size_t)npp, 0);
    e.kw.assign((size_t)npp, 0.0);
    JArgs g = e.a;
    for (int L = 0; L < kJClasses; ++L) {
        std::sort(list[L].begin(), list[L].end(), [](const auto& a, const auto& b) { return a.first != b.first ? a.first > b.first : a.second < b.second; });
        g.nk[L] = (int)list[L].size();
        for (size_t l = 0; l < list[L].size(); ++l) {
            const size_t o = (size_t)g.kfirst[L] + l;
            e.kw[o] = list[L][l].first;
            e.kk[2 * o] = list[L][l].second;
            e.kk[2 * o + 1] = e.sh_pair[list[L][l].second];
        }
    }
    if (npp > 0 && (cudaMemcpy(e.dev_kw, e.kw.data(), (size_t)npp * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess
                    || cudaMemcpy(e.dev_kk, e.kk.data(), 2 * (size_t)npp * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess))
        return false;
    cudaMemsetAsync(g.V, 0, (size_t)e.nV * sizeof(double), st);
    for (int L = 0; L < kJClasses; ++L)
        if (g.nk[L] > 0) jDensityKernel<<<(unsigned)((g.nk[L] + 127) / 128), 128, 0, st>>>(d, g, e.dev_kk, L, e.dev_kd, e.dev_kf);

    if (cudaStreamSynchronize(st) != cudaSuccess) return false;   // the other streams read the records

    // Launches of bounded work (a kernel of seconds blocks the card for other processes): bra ranges by their number of kets
    e.interactions = e.interactions64 = 0;
    const double inf = std::numeric_limits<double>::infinity();
    for (int LP = 0; LP < kJClasses; ++LP)
        for (int LQ = 0; LQ < kJClasses; ++LQ) {
            const long long nbra = e.bfirst[LP + 1] - e.bfirst[LP];
            const double *s = e.bs.data() + e.bfirst[LP], *w = e.kw.data() + g.kfirst[LQ];
            const double cost = (1.0 + 0.5 * (LP + LQ) * (LP + LQ)) * (jFast(LP, LQ) ? 1.0 : 4.0);
            for (int fp32 = 0; fp32 < 2; ++fp32) {
                const auto tp = std::chrono::steady_clock::now();
                const long long before = e.interactions + e.interactions64;
                const double tlo = fp32 ? thr : std::max(thr, fp32_bound), thi = fp32 ? fp32_bound : inf;
                if (!(tlo < thi)) continue;
                const double limit = (fp32 ? 1.0e9 : 2.0e8) / cost;
                int hi = g.nk[LQ], lo = fp32 ? g.nk[LQ] : 0;
                long long b0 = 0;
                double work = 0.0;
                int kmax = 0;   // kets of the first bra of the launch, the longest list
                for (long long b = 0; b < nbra; ++b) {
                    while (hi > 0 && s[b] * w[hi - 1] < tlo) --hi;
                    if (hi == 0) break;
                    while (lo > 0 && s[b] * w[lo - 1] < thi) --lo;
                    if (b == b0) kmax = hi;
                    work += hi - lo;
                    (fp32 ? e.interactions : e.interactions64) += hi - lo;
                    const bool last = b + 1 == nbra || s[b + 1] * w[0] < tlo;
                    if (last || (work >= limit && (b + 1 - b0) % kJBlock == 0)) {
                        const int nb = (int)(b + 1 - b0);
                        const int seg = jSegment(LP, LQ, work), seg0 = lo / seg, nseg = (kmax + seg - 1) / seg - seg0;   // lo: of the last bra, the smallest
                        const cudaStream_t sk = streams[launch++ % nstreams];
                        if (work > 0.0 && !kJPart[jPart(LP, LQ, QM_MD_PARTS)](fp32 != 0, LP, LQ, d, m, g, b0, nb, seg0, nseg, seg, thi, tlo, sk))
                            return false;
                        b0 = b + 1;
                        work = 0.0;
                    }
                }
                if (e.profile) {   // CURCUMA_QM_GPU_DIRECT_PROFILE=1: classes one after the other
                    for (int k = 0; k < nstreams; ++k) cudaStreamSynchronize(streams[k]);
                    e.prof_ms[fp32][LP][LQ] += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tp).count();
                    e.prof_n[fp32][LP][LQ] += (double)(e.interactions + e.interactions64 - before);
                }
            }
        }
    e.interactions += e.interactions64;
    for (int k = 0; k < nstreams; ++k)
        if (cudaStreamSynchronize(streams[k]) != cudaSuccess) return false;
    const long long npair = (long long)e.prA.size();
    if (npair > 0) jUnfoldKernel<<<(unsigned)((npair * g.maxab + 127) / 128), 128, 0, st>>>(d, g, npair);
    return cudaStreamSynchronize(st) == cudaSuccess && cudaGetLastError() == cudaSuccess;
}
#endif

} // namespace qmgpu
