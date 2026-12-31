/*
 * < Two-electron gradient on Intel GPUs: one lane per shell quartet >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */
// Claude Generated (Dec 2026). The kernel of qm_gpu_grad.cu gives one sub-group to every quartet and learns all loop bounds
// at run time; here one lane owns one quartet and every size is a compile-time constant (as qm_gpu_direct_md_impl.cuh does
// for J and K). Rewritten by scripts/cuda2sycl.py like the CUDA sources, but written for SYCL (sub-group sums).
//
// McMurchie-Davidson with the density folded in first. With the product centres P (bra, exponent p) and Q (ket), a quartet
// depends on its centres through P, Q and the differences A - B, C - D:
//   dE/dA = (a/p) dE/dP + dE/d(A-B),   dE/dB = (b/p) dE/dP - dE/d(A-B),   dE/dQ = -dE/dP,
// likewise for C, D; D follows from translational invariance. Per ket primitive pair and quartet weight D_abcd:
//   W_ab(h2)  = sum_cd D_abcd (-1)^|h2| L_cd(h2)                  (L: Hermite expansion of a component pair)
// and per primitive quartet, with R_h the Hermite Coulomb integrals and u = pref / sqrt(p + q):
//   H(h)      = sum_{ab, h1 + h2 = h} L_ab(h1) W_ab(h2),          dE/dP_x      = u sum_h H(h) R_{h + 1_x}
//   K_ab(h1)  = sum_h2 W_ab(h2) R_{h1 + h2},                      dE/d(A-B)_x  = u sum_{ab h1} dL_ab/d(A-B)_x(h1) K_ab(h1)
//   O_ab(h2) += u sum_h1 L_ab(h1) R_{h1 + h2},                    dE/d(C-D)_x  = sum_{ab h2} O_ab(h2) dW_ab/d(C-D)_x(h2)
// The components ab are split over several launches (slices) when their state is too large for the registers.

#include "qm_gpu_direct_md_impl.cuh"
#include "qm_gpu_grad_md.cuh"

namespace {

using qmgpu::GradArgs;
using qmgpu::GradMdTables;

constexpr int kGradBlock = 64;
constexpr int kNoPair = 0x7fffffff;

constexpr bool hnzc(int L1, int a, int L2, int b, const Tuv& x)
{
    return x.t <= mdCpow(L1, a, 0) + mdCpow(L2, b, 0) && x.u <= mdCpow(L1, a, 1) + mdCpow(L2, b, 1) && x.v <= mdCpow(L1, a, 2) + mdCpow(L2, b, 2);
}

/// Bit h of m[ab]: L_ab(h) can be nonzero (cartesian components).
template <int L1, int L2>
struct CartMask {
    unsigned long long m[ncomp(L1) * ncomp(L2)] = {};
    constexpr CartMask()
    {
        for (int k = 0; k < ncomp(L1) * ncomp(L2); ++k)
            for (int h = 0; h < nSim(L1 + L2); ++h)
                if (hnzc(L1, k / ncomp(L2), L2, k % ncomp(L2), tuvOf(L1 + L2, h))) m[k] |= 1ull << h;
    }
};
template <int L1, int L2> inline constexpr CartMask<L1, L2> kCartMask {};

#ifndef QM_GSTATE
#define QM_GSTATE 400
#endif
constexpr int gradState(int LA, int LB, int LC, int LD, int ng)
{
    const int L = LA + LB + LC + LD;
    return ng * (ncomp(LC) * ncomp(LD) + 2 * nSim(LC + LD)) + nSim(L + 1) + nSim(L);
}
/// Components ab per lane: the largest divisor of their number whose state fits.
constexpr int gradGroup(int LA, int LB, int LC, int LD)
{
    const int nab = ncomp(LA) * ncomp(LB);
    // one-f classes: at most 10 components per lane, else the compiler's scratch space passes the 256 KiB per thread
    const bool f = LA == 3 || LB == 3 || LC == 3 || LD == 3;
    for (int ng = f && nab > 10 ? 10 : nab; ng > 1; --ng)
        if (nab % ng == 0 && gradState(LA, LB, LC, LD, ng) <= QM_GSTATE) return ng;
    return 1;
}
/// One orientation per unordered pair of classes: the higher L on the bra side. Classes: s, p, d, and part of those with one f shell.
constexpr bool gradClass(int LA, int LB, int LC, int LD)
{
    if (LA > 3 || LB > 3 || LC > 3 || LD > 3 || (LA == 3) + (LB == 3) + (LC == 3) + (LD == 3) > 1) return false;
    // f: only up to a total of 6 (the other three shells up to 3): 72 % of the one-f time of caffeine/def2-TZVP; all 54
    // classes make the plugin too large to link (kernel code beyond the 2 GiB reach of the x86 relocations)
    if ((LA == 3 || LB == 3 || LC == 3 || LD == 3) && LA + LB + LC + LD > 6) return false;
    const int x = LA + LB, y = LC + LD;
    return x > y || (x == y && LA * 4 + LB <= LC * 4 + LD);
}

template <int LA, int LB, int LC, int LD>
inline void gradBody(const DevTables& d, const GradArgs& g, const GradMdTables& m, int i, int j, int part, double* gA, double* gB, double* gC)
{
    constexpr int nB = ncomp(LB), nD = ncomp(LD), NAB = ncomp(LA) * nB, NCD = ncomp(LC) * nD;
    constexpr int Lab = LA + LB, Lcd = LC + LD, L = Lab + Lcd, L1 = L + 1;
    constexpr int NH1 = nSim(Lab), NH2 = nSim(Lcd), NH = nSim(L), NR = nSim(L1);
    constexpr int NG = gradGroup(LA, LB, LC, LD);
    constexpr bool WHOLE = NG == NAB;
    const int ab0 = part * NG;

    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
    const int oA = d.sh_out_first[A], oB = d.sh_out_first[B], oC = d.sh_out_first[C], oD = d.sh_out_first[D];
    const size_t n = (size_t)d.n_out;
    const double* __restrict__ P = g.P;
    double Dq[NG * NCD];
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
                if constexpr (hnzc(LC, cd / nD, LD, cd % nD, y)) {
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
            const double u = syclrt::m_rsqrt(p + q);
            const double rho = p * q * u * u;
            double Fb[L1 + 1];
            boysIntel<double, L1>(rho * (Wx * Wx + Wy * Wy + Wz * Wz), Fb, d.boys_f, d);
            {
                double b = d.pref * u;   // (-2 rho)^n F_n times the prefactor
                sfor<L1 + 1>([&](auto N) { Fb[decltype(N)::value] *= b; b *= -2.0 * rho; });
            }
            double R[NR];   // in place, level n overwrites 1 <= t+u+v <= L1-n from the highest index down (as mdBody)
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
                const unsigned long long mask = WHOLE ? 0ull : kCartMask<LA, LB>.m[ab0 + k];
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
                        if constexpr (hnzc(LA, k / nB, LB, k % nB, x)) term();
                    } else if (mask >> h1 & 1)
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
                if constexpr (hnzc(LC, cd / nD, LD, cd % nD, y)) {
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

/// Launch element -> shell quartet, false if it is screened (the bounds of gradQuartet, qm_gpu_grad.cu).
inline bool gradElement(const DevTables& d, const GradArgs& g, const QSrc& s, long long qi, int& i, int& j)
{
    const long long q = s.q0 + qi;
    int lo = 0, hi = s.nrow - 1;
    while (lo < hi) {
        const int mid = (lo + hi + 1) >> 1;
        if (s.row_off[mid] <= q) lo = mid;
        else hi = mid - 1;
    }
    i = s.row_bra[lo];
    j = s.kets[s.row_ket0[lo] + (int)(q - s.row_off[lo])];
    const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j], ns = d.nshell;
    const int aA = g.sh_atom[A];
    if (aA == g.sh_atom[B] && aA == g.sh_atom[C] && aA == g.sh_atom[D]) return false;
    if (g.thr <= 0.0) return true;
    const double* S = g.Pa ? g.Smax : g.Pmax;
    const double x = (g.Pa ? 1.0 : 0.25) * g.kx;
    const double bound = g.Pmax[A * ns + B] * g.Pmax[C * ns + D] + x * (S[A * ns + C] * S[B * ns + D] + S[A * ns + D] * S[B * ns + C]);
    return !(d.pr_schwarz[i] * d.pr_schwarz[j] * bound < g.thr);
}

template <int LA, int LB, int LC, int LD>
__global__ void gradMdKernel(DevTables d, GradArgs g, GradMdTables m, QSrc src, long long nq)
{
    const auto sg = syclrt::tw::get_sub_group();
    const long long qi = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    int i = 0, j = 0;
    bool on = qi < nq && gradElement(d, g, src, qi, i, j);
    if (blockIdx.y == 0) {
        const int c = sycl::reduce_over_group(sg, on ? 1 : 0, sycl::plus<int>());
        if (c > 0 && syclrt::lane() == 0) atomicAdd(g.counter, (unsigned long long)c);
    }
    double gA[3] = { 0.0, 0.0, 0.0 }, gB[3] = { 0.0, 0.0, 0.0 }, gC[3] = { 0.0, 0.0, 0.0 };
    double* out = m.rep + (size_t)((blockIdx.x * (kGradBlock / 16) + threadIdx.x / 16) % m.nrep) * 3 * g.natoms;
    if (on) {
        gradBody<LA, LB, LC, LD>(d, g, m, i, j, (int)blockIdx.y, gA, gB, gC);
        const int A = d.pr_A[i], B = d.pr_B[i], C = d.pr_A[j], D = d.pr_B[j];
        const double f = 0.5 * (A != B ? 2.0 : 1.0) * (C != D ? 2.0 : 1.0) * (i != j ? 2.0 : 1.0);
        double *oC = out + 3 * g.sh_atom[C], *oD = out + 3 * g.sh_atom[D];
        for (int x = 0; x < 3; ++x) {
            atomicAdd(oC + x, f * gC[x]);
            atomicAdd(oD + x, -f * (gA[x] + gB[x] + gC[x]));
            gA[x] *= f;
            gB[x] *= f;
        }
    }
    // neighbouring lanes share the bra pair: one sum per sub-group and bra pair
    for (;;) {
        const int i0 = sycl::reduce_over_group(sg, on ? i : kNoPair, sycl::minimum<int>());
        if (i0 == kNoPair) break;
        const bool mine = on && i == i0;
        double *oA = out + 3 * g.sh_atom[d.pr_A[i0]], *oB = out + 3 * g.sh_atom[d.pr_B[i0]];
        for (int x = 0; x < 3; ++x) {
            const double a = sycl::reduce_over_group(sg, mine ? gA[x] : 0.0, sycl::plus<double>());
            const double b = sycl::reduce_over_group(sg, mine ? gB[x] : 0.0, sycl::plus<double>());
            if (syclrt::lane() == 0) {
                atomicAdd(oA + x, a);
                atomicAdd(oB + x, b);
            }
        }
        if (mine) on = false;
    }
}

template <int LA, int LB, int LC, int LD>
bool gradMdLaunchT(const DevTables& d, const GradArgs& g, const GradMdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    if constexpr (gradClass(LA, LB, LC, LD) && (((LA * 4 + LB) * 4 + LC) * 4 + LD) % QM_MD_PARTS == QM_MD_PART) {
        constexpr int ns = ncomp(LA) * ncomp(LB) / gradGroup(LA, LB, LC, LD);
        const long long nb = (nq + kGradBlock - 1) / kGradBlock;
        gradMdKernel<LA, LB, LC, LD><<<dim3((unsigned)nb, ns, 1), kGradBlock, 0, st>>>(d, g, m, src, nq);
        return true;
    } else
        return false;
}

#if QM_MD_PART == 0
/// One entry block (4 nh values) per thread: primitive pair k, component pair ab.
__global__ void gradMdBuildKernel(DevTables d, const double* __restrict__ pp_ea, const int* __restrict__ ppA, const int* __restrict__ ppB,
                                  const long long* __restrict__ F_off, int npp, double* __restrict__ F, double* __restrict__ fa)
{
    constexpr int maxab = 60;
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= (long long)npp * maxab) return;
    const int k = (int)(id / maxab), ab = (int)(id % maxab);
    const int A = ppA[k], B = ppB[k], ncA = d.sh_ncomp[A], ncB = d.sh_ncomp[B];
    if (ncA > 10 || ncB > 10 || (ncA == 10 && ncB == 10)) return;   // g and f-f pairs: kernel of qm_gpu_grad.cu
    if (F_off[k] < 0) return;                                        // f pair left out (no room for the tables)
    const double p = d.pp_p[k], al = pp_ea[k];
    if (ab == 0) fa[k] = al / p;
    if (ab >= ncA * ncB) return;
    const int LA = ncA == 1 ? 0 : ncA == 3 ? 1 : ncA == 6 ? 2 : 3, LB = ncB == 1 ? 0 : ncB == 3 ? 1 : ncB == 6 ? 2 : 3, Lab = LA + LB, nh = nSim(Lab);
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
            // dE_t/d(A-B) = dE_t/dA at fixed P: 2 alpha E^{i+1,j} - i E^{i-1,j} minus the shift of P, (alpha/p) E^{ij}_{t-1}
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

__global__ void gradMdSumKernel(const double* __restrict__ rep, int nrep, int n3, double* __restrict__ grad)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n3) return;
    double s = 0.0;
    for (int r = 0; r < nrep; ++r) s += rep[(size_t)r * n3 + k];
    atomicAdd(grad + k, s);
}
#endif

} // namespace

namespace qmgpu {

bool QM_MD_CAT(gradMdLaunch, QM_MD_PART)(int LA, int LB, int LC, int LD, const DevTables& d, const GradArgs& g, const GradMdTables& m,
                                         const QSrc& src, long long nq, cudaStream_t st)
{
#define QG_CASE(a, b, c, e) \
    case ((a * 4 + b) * 4 + c) * 4 + e: return gradMdLaunchT<a, b, c, e>(d, g, m, src, nq, st);
#define QG_C3(a, b, c) QG_CASE(a, b, c, 0) QG_CASE(a, b, c, 1) QG_CASE(a, b, c, 2) QG_CASE(a, b, c, 3)
#define QG_C2(a, b) QG_C3(a, b, 0) QG_C3(a, b, 1) QG_C3(a, b, 2) QG_C3(a, b, 3)
#define QG_C1(a) QG_C2(a, 0) QG_C2(a, 1) QG_C2(a, 2) QG_C2(a, 3)
    if (LA > 3 || LB > 3 || LC > 3 || LD > 3) return false;
    switch (((LA * 4 + LB) * 4 + LC) * 4 + LD) {
        QG_C1(0)
        QG_C1(1)
        QG_C1(2)
        QG_C1(3)
    default: return false;
    }
#undef QG_C1
#undef QG_C2
#undef QG_C3
#undef QG_CASE
}

#if QM_MD_PART == 0
using GradPartFn = bool (*)(int, int, int, int, const DevTables&, const GradArgs&, const GradMdTables&, const QSrc&, long long, cudaStream_t);
#define QG_DECL(k) bool gradMdLaunch_p##k(int, int, int, int, const DevTables&, const GradArgs&, const GradMdTables&, const QSrc&, long long, cudaStream_t);
QG_DECL(0) QG_DECL(1) QG_DECL(2) QG_DECL(3) QG_DECL(4) QG_DECL(5) QG_DECL(6)
#undef QG_DECL
static_assert(QM_MD_PARTS == 7, "one declaration per part");

bool gradMdHas(int LA, int LB, int LC, int LD)
{
    return gradClass(LA, LB, LC, LD);
}

bool gradMdLaunch(int LA, int LB, int LC, int LD, const DevTables& d, const GradArgs& g, const GradMdTables& m, const QSrc& src,
                  long long nq, cudaStream_t st)
{
    static const GradPartFn part[QM_MD_PARTS] = { gradMdLaunch_p0, gradMdLaunch_p1, gradMdLaunch_p2, gradMdLaunch_p3, gradMdLaunch_p4,
        gradMdLaunch_p5, gradMdLaunch_p6 };
    if (nq <= 0) return true;
    return part[(((LA * 4 + LB) * 4 + LC) * 4 + LD) % QM_MD_PARTS](LA, LB, LC, LD, d, g, m, src, nq, st);
}

bool gradMdInit(const qmint::QMGpuEriTables* t, const DevTables& d, const double* pp_ea, int natoms, GradMdTables& m,
                std::vector<void*>& owned, std::string& why, size_t& bytes)
{
    if (t->boys_dT != 0.05) { why = "Boys grid"; return false; }   // boysIntel
    for (int s = 0; s < t->nshell; ++s) {   // component order that cpow assumes
        const int nc = t->sh_ncomp[s], L = nc == 1 ? 0 : nc == 3 ? 1 : nc == 6 ? 2 : 3;
        for (int c = 0; nc <= 10 && c < nc; ++c)
            for (int x = 0; x < 3; ++x)
                if (t->lmn[t->sh_lmn_off[s] + 3 * c + x] != mdCpow(L, c, x)) { why = "cartesian component order"; return false; }
    }
    std::vector<int> ppA(t->nprimpair), ppB(t->nprimpair);
    std::vector<long long> off(t->nprimpair);
    // entries of one primitive pair; -1: no table (g, f-f)
    const auto entries = [&](int A, int B) -> long long {
        const int ca = t->sh_ncomp[A], cb = t->sh_ncomp[B];
        if (ca > 10 || cb > 10 || (ca == 10 && cb == 10)) return -1;
        const auto L = [](int nc) { return nc == 1 ? 0 : nc == 3 ? 1 : nc == 6 ? 2 : 3; };
        return 4LL * ca * cb * nSim(L(ca) + L(cb));
    };
    long long all = 0;
    for (int i = 0; i < t->npair; ++i) all += std::max<long long>(0, entries(t->pr_A[i], t->pr_B[i])) * t->pr_nprim[i];
    const char* fenv = std::getenv("CURCUMA_QM_GPU_GRAD_MD_F");   // diagnostic: 0 = kernel of qm_gpu_grad.cu for f
    m.f_ok = !(fenv && fenv[0] == '0') && all * (long long)sizeof(double) <= (2LL << 30);
    long long nF = 0;
    for (int i = 0; i < t->npair; ++i) {
        const int A = t->pr_A[i], B = t->pr_B[i];
        const bool f = t->sh_ncomp[A] == 10 || t->sh_ncomp[B] == 10;
        const long long sz = (f && !m.f_ok) ? -1 : entries(A, B);
        for (int k = t->pr_prim_off[i]; k < t->pr_prim_off[i] + t->pr_nprim[i]; ++k) {
            ppA[k] = A;
            ppB[k] = B;
            off[k] = sz < 0 ? -1 : nF;
            if (sz > 0) nF += sz;
        }
    }
    double *F = nullptr, *fa = nullptr;
    int *dA = nullptr, *dB = nullptr;
    long long* dO = nullptr;
    // copies of the gradient: at most 1024 and 64 MB
    m.nrep = (int)std::max<long long>(1, std::min<long long>(1024, (64LL << 20) / (24LL * std::max(1, natoms))));
    const size_t rep = (size_t)m.nrep * 3 * natoms;
    const auto get = [&](auto** p, size_t count) {
        if (cudaMalloc(p, std::max<size_t>(1, count) * sizeof(**p)) != cudaSuccess) { *p = nullptr; return false; }
        owned.push_back(*p);
        return true;
    };
    std::vector<void*> tmp;
    if (!upload(&dA, ppA.data(), ppA.size(), tmp) || !upload(&dB, ppB.data(), ppB.size(), tmp)
        || !upload(&dO, off.data(), off.size(), owned) || !get(&F, (size_t)nF) || !get(&fa, ppA.size()) || !get(&m.rep, rep)) {
        for (void* p : tmp) cudaFree(p);
        why = "device allocation";
        return false;
    }
    const long long ne = 60LL * t->nprimpair;
    gradMdBuildKernel<<<(unsigned)((ne + 255) / 256), 256>>>(d, pp_ea, dA, dB, dO, t->nprimpair, F, fa);
    const bool ok = cudaDeviceSynchronize() == cudaSuccess && cudaGetLastError() == cudaSuccess;
    for (void* p : tmp) cudaFree(p);
    if (!ok) { why = "table kernel"; return false; }
    m.F = F;
    m.F_off = dO;
    m.fa = fa;
    bytes += (size_t)nF * sizeof(double) + rep * sizeof(double) + ppA.size() * 16;
    return true;
}

void gradMdClear(const GradArgs& g, const GradMdTables& m, cudaStream_t st)
{
    cudaMemsetAsync(m.rep, 0, (size_t)m.nrep * 3 * g.natoms * sizeof(double), st);
}

void gradMdSum(const GradArgs& g, const GradMdTables& m, cudaStream_t st)
{
    const int n3 = 3 * g.natoms;
    gradMdSumKernel<<<(unsigned)((n3 + 127) / 128), 128, 0, st>>>(m.rep, m.nrep, n3, g.grad);
}
#endif

} // namespace qmgpu
