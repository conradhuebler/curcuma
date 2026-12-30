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
// about 1e-7 of a small number. One kernel per pair of Hermite classes (La + Lb, Lc + Ld), 25 for s, p and d shells.
//
// SYCL: the lanes of a sub-group walk the same ket range together (neighbouring bras have nearly the same factor), so a ket record
// is read once per sub-group.

#include "qm_gpu_direct_j.cuh"
#include "qm_gpu_direct_md_impl.cuh"

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

using qmgpu::JArgs;
using qmgpu::JEngine;
using qmgpu::kJClasses;

constexpr int kJBlock = 64;
constexpr int kJFlush = 32;   // kets per FP32 partial sum
constexpr int kJSegment = 256;   // kets per lane: there are far fewer bras than hardware threads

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
__global__ void jKernel(DevTables d, MdTables m, JArgs g, long long b0, int nb, int seg0, double thi, double tlo)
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
        const int a = (seg0 + (int)blockIdx.y) * kJSegment;
        l0 = l0 > a ? l0 : a;
        l1 = l1 < a + kJSegment ? l1 : a + kJSegment;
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

template <typename RT, int LP, int LQ>
bool jLaunchHere(const DevTables& d, const MdTables& m, const JArgs& g, long long b0, int nb, int seg0, int nseg,
                 double thi, double tlo, cudaStream_t st)
{
    if constexpr ((LP * kJClasses + LQ) % QM_MD_PARTS == QM_MD_PART) {
        jKernel<RT, LP, LQ><<<dim3((unsigned)((nb + kJBlock - 1) / kJBlock), (unsigned)nseg, 1), kJBlock, 0, st>>>(d, m, g, b0, nb, seg0, thi, tlo);
        return true;
    } else
        return false;
}

#if QM_MD_PART == 0
/// Ket records of this build: thread = one ket position. n64 / n32 values per record: 4 + nh, 7 + nh.
__global__ void jDensityKernel(DevTables d, MdTables m, JArgs g, const int* __restrict__ kk, int L, double* __restrict__ kd,
                               float* __restrict__ kf)
{
    const int pos = blockIdx.x * blockDim.x + threadIdx.x;
    if (pos >= g.nk[L]) return;
    const int k = kk[2 * (g.kfirst[L] + pos)], i = kk[2 * (g.kfirst[L] + pos) + 1];
    const int A = d.pr_A[i], B = d.pr_B[i], oA = d.sh_out_first[A], oB = d.sh_out_first[B];
    const int na = d.sh_ncomp[A] == 6 ? 5 : d.sh_ncomp[A], nb = d.sh_ncomp[B] == 6 ? 5 : d.sh_ncomp[B];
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
#ifndef USE_SYCL
    fac /= q;                          // SYCL: 1/q is part of F
#endif
    const double* F = m.F + m.F_off[k];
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
__global__ void jUnfoldKernel(DevTables d, MdTables m, JArgs g, long long npair)
{
    const long long id = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= npair * 25) return;
    const long long i = id / 25;
    const int ab = (int)(id % 25);
    const int A = d.pr_A[i], B = d.pr_B[i];
    const int na = d.sh_ncomp[A] == 6 ? 5 : d.sh_ncomp[A], nb = d.sh_ncomp[B] == 6 ? 5 : d.sh_ncomp[B];
    if (ab >= na * nb) return;
    const int L = (na - 1) / 2 + (nb - 1) / 2, nh = (L + 1) * (L + 2) * (L + 3) / 6;
    double J = 0.0;
    for (int k = d.pr_prim_off[i]; k < d.pr_prim_off[i] + d.pr_nprim[i]; ++k) {
        const double *F = m.F + m.F_off[k] + (long long)ab * nh, *V = g.V + g.voff[k];
        double s = 0.0;
        for (int h = 0; h < nh; ++h) s += F[h] * V[h];
#ifndef USE_SYCL
        s /= d.pp_p[k];
#endif
        J += s;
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
                                    int seg0, int nseg, double thi, double tlo, cudaStream_t st)
{
#define QJ_CASE(p, q) \
    case p * kJClasses + q: \
        return fp32 ? jLaunchHere<float, p, q>(d, m, g, b0, nb, seg0, nseg, thi, tlo, st) : jLaunchHere<double, p, q>(d, m, g, b0, nb, seg0, nseg, thi, tlo, st);
#define QJ_ROW(p) QJ_CASE(p, 0) QJ_CASE(p, 1) QJ_CASE(p, 2) QJ_CASE(p, 3) QJ_CASE(p, 4)
    switch (LP * kJClasses + LQ) {
        QJ_ROW(0)
        QJ_ROW(1)
        QJ_ROW(2)
        QJ_ROW(3)
        QJ_ROW(4)
    default: return false;
    }
#undef QJ_ROW
#undef QJ_CASE
}

#if QM_MD_PART == 0
using JPartFn = bool (*)(bool, int, int, const DevTables&, const MdTables&, const JArgs&, long long, int, int, int, double, double, cudaStream_t);
#if QM_MD_PARTS > 1
#define QJ_DECL(k) bool jLaunch_p##k(bool, int, int, const DevTables&, const MdTables&, const JArgs&, long long, int, int, int, double, double, cudaStream_t);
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
    for (int i = 0; i < t->npair; ++i) {
        const int la = t->sh_L[t->pr_A[i]], lb = t->sh_L[t->pr_B[i]];
        for (int k = t->pr_prim_off[i]; k < t->pr_prim_off[i] + t->pr_nprim[i]; ++k) {
            e.cls[k] = la + lb;
            e.sh_pair[k] = i;
        }
    }
}

bool jInit(JEngine& e, std::vector<void*>& owned, std::string& why)
{
    e.ok = false;
    const int npp = (int)e.ps.size();
    for (const int c : e.cls)
        if (c >= kJClasses) { why = "f or g shells"; return false; }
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
    e.bytes = (size_t)(e.nV + nd) * 8 + (size_t)nf * 4 + (size_t)npp * 36;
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
        if (g.nk[L] > 0) jDensityKernel<<<(unsigned)((g.nk[L] + 127) / 128), 128, 0, st>>>(d, m, g, e.dev_kk, L, e.dev_kd, e.dev_kf);

    if (cudaStreamSynchronize(st) != cudaSuccess) return false;   // the other streams read the records

    // Launches of bounded work (a kernel of seconds blocks the card for other processes): bra ranges by their number of kets
    e.interactions = e.interactions64 = 0;
    const double inf = std::numeric_limits<double>::infinity();
    for (int LP = 0; LP < kJClasses; ++LP)
        for (int LQ = 0; LQ < kJClasses; ++LQ) {
            const long long nbra = e.bfirst[LP + 1] - e.bfirst[LP];
            const double *s = e.bs.data() + e.bfirst[LP], *w = e.kw.data() + g.kfirst[LQ];
            const double cost = 1.0 + 0.5 * (LP + LQ) * (LP + LQ);
            for (int fp32 = 0; fp32 < 2; ++fp32) {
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
                        const int seg0 = lo / kJSegment, nseg = (kmax + kJSegment - 1) / kJSegment - seg0;   // lo: of the last bra, the smallest
                        const cudaStream_t sk = streams[launch++ % nstreams];
                        if (work > 0.0
                            && !kJPart[(LP * kJClasses + LQ) % QM_MD_PARTS](fp32 != 0, LP, LQ, d, m, g, b0, (int)(b + 1 - b0), seg0, nseg, thi,
                                                                           tlo, sk))
                            return false;
                        b0 = b + 1;
                        work = 0.0;
                    }
                }
            }
        }
    e.interactions += e.interactions64;
    for (int k = 0; k < nstreams; ++k)
        if (cudaStreamSynchronize(streams[k]) != cudaSuccess) return false;
    const long long npair = (long long)e.prA.size();
    if (npair > 0) jUnfoldKernel<<<(unsigned)((npair * 25 + 127) / 128), 128, 0, st>>>(d, m, g, npair);
    return cudaStreamSynchronize(st) == cudaSuccess && cudaGetLastError() == cudaSuccess;
}
#endif

} // namespace qmgpu
