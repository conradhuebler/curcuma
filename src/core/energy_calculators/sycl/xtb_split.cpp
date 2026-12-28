/*
 * < gfn1/gfn2 orbitals split by rows over several Intel GPUs >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026), see xtb_split.h. Layout: functions in spatial order, card k holds the rows r0 .. r1 - 1 (m rows) of C and
 * the blocks of rows of F and S. A host thread per card runs the same code (run()); they meet at a barrier for every exchange, which goes
 * through host memory (the cards have no peer access). Small matrices (G_oo, G_vv, theta, E) are held by every card.
 */
#include "xtb_split.h"
#include "syclrt_mkl.h"
#include "../qm_methods/host_lapack.h"
#include <oneapi/mkl.hpp>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <future>
#include <mutex>
#include <numeric>
#include <thread>

namespace curcuma::xtb::gpu {
namespace {
namespace B = oneapi::mkl::blas::column_major;
using oneapi::mkl::transpose;
using Mode = oneapi::mkl::blas::compute_mode;
using sz = std::size_t;
constexpr auto N = transpose::N, T = transpose::T;
constexpr sz W = 4096;              // columns of C per exchange
constexpr sz PIECE = sz(16) << 20;  // floats per piece of a sum over the cards
const Mode FULL = Mode::float_to_bf16x3 | Mode::prefer_alternate, CORR = Mode::float_to_bf16x2 | Mode::prefer_alternate, EXACT = Mode::standard;

template <class V>
struct Buf {
    V* p = nullptr; sz n = 0; sycl::queue* q = nullptr; sz* sum = nullptr; sz* peak = nullptr;
    Buf() = default;
    Buf(const Buf&) = delete;
    Buf& operator=(const Buf&) = delete;
    ~Buf() { free(); }
    void free() { if (p) { q->wait(); sycl::free(p, *q); *sum -= n * sizeof(V); } p = nullptr; n = 0; }
    V* need(sz len) {
        if (n >= len) return p;
        free();
        p = sycl::malloc_device<V>(len, *q);
        if (!p) throw std::runtime_error("no device memory for " + std::to_string(len * sizeof(V) >> 20) + " MB");
        n = len; *sum += n * sizeof(V); *peak = std::max(*peak, *sum);
        return p;
    }
    operator V*() const { return p; }
};

double grid_of(double q)   // 2^-12 times the next power of two above the norm sqrt(q), see densitySplit in xtb_gpu_context.cu
{
    const double lim = 1.02 * sycl::sqrt(q) / 4096.0;
    double h = 1.0 / 4096.0;
    while (h < lim && h < 1.0e6) h *= 2.0;
    while (0.5 * h >= lim && h > 1.0e-12) h *= 0.5;
    return h;
}

/// Meeting point of the host threads (std::barrier is C++20).
class Barrier {
public:
    explicit Barrier(int n) : m_n(n), m_left(n) {}
    void arrive_and_wait() { std::unique_lock<std::mutex> l(m_mtx); const long r = m_round; if (--m_left == 0) next(); else m_cv.wait(l, [&] { return m_round != r; }); }
    void arrive_and_drop() { std::lock_guard<std::mutex> l(m_mtx); --m_n; if (--m_left == 0) next(); }
private:
    void next() { m_left = m_n; ++m_round; m_cv.notify_all(); }
    std::mutex m_mtx;
    std::condition_variable m_cv;
    int m_n, m_left;
    long m_round = 0;
};

struct Span { sz r, h, a, b, off; };   // rows r .. r + h - 1, columns a .. b - 1, place in the packed values

struct Card {
    int id = 0;
    sycl::queue q, q2;              // products; exchange of the next piece
    sz used = 0, peak = 0, r0 = 0, r1 = 0, m = 0, nF = 0, nP = 0;
    std::vector<Span> F, P;
    std::vector<std::vector<std::pair<sz, sz>>> take;   // rows needed, per owner
    std::vector<sz> ntake;
    float *H = nullptr, *HR = nullptr;                  // host memory: rows for the others, pieces of sums
    sz nH = 0;
    Buf<float> C, Vf, Vs, X1, X2, S1, SR, B1, B2, Goo, Gvv, th, r, z, p, A, E, Pa, Pb, small;
    Buf<double> Co, To, Xo, g, d, dS, h, D, Vd, Xd;   // Vd, Xd: FP64 products of tight SCF thresholds
    Buf<int> dstF, dstP;
    template <class V> void bind(Buf<V>& b) { b.q = &q; b.sum = &used; b.peak = &peak; }
    void bindAll() {
        for (auto* b : { &C, &Vf, &Vs, &X1, &X2, &S1, &SR, &B1, &B2, &Goo, &Gvv, &th, &r, &z, &p, &A, &E, &Pa, &Pb, &small }) bind(*b);
        for (auto* b : { &Co, &To, &Xo, &g, &d, &dS, &h, &D, &Vd, &Xd }) bind(*b);
        bind(dstF); bind(dstP);
    }
};
}   // namespace

struct XtbSplitOrbitals::Impl {
    std::vector<std::unique_ptr<Card>> K;
    int np = 0;
    sz n = 0, no = 0, nv = 0, nnz = 0, nup = 0;
    std::vector<sz> border;                      // rows of card k: border[k] .. border[k + 1] - 1
    std::vector<std::vector<int>> hsrc, hsrcP;   // sizes only; the lists are on the first card
    std::vector<std::unique_ptr<Buf<int>>> srcF, srcP;
    std::vector<int> pos;
    const double* S = nullptr;
    const int *perm = nullptr, *colptr = nullptr;
    Buf<int> diag;                               // first card: entry of the diagonal element of spatial function p
    Buf<double> gridS;                           // first card: grid of every row of S, caller's order
    Buf<double> gridF;                           // the same for F, tight thresholds only
    Buf<int> drow;
    Buf<float> stage; Buf<double> stageD;
    std::unique_ptr<Barrier> sync;
    std::mutex mtx;
    std::atomic<bool> failed { false };
    std::string err;
    std::vector<double> g;
    std::vector<double> shared;                  // scalars of the first card for all
    float max_theta = 0.0f;
    bool orth = false;                           // C_o^T S C_o was measured in this geometry
    double orth_rest = 0.0;                      // what is left of its elements between different orbitals since
    bool have = false, exact64 = false, fc = false, gvv = false, trace = false, prof = false;
    int s_kind = -1;                             // 0 = S in FP32, 1 = part on the grid, 2 = rest
    double t_last = 0.0;

    // ---- the cards ---------------------------------------------------------------------------------------------------
    bool run(const std::function<void(Card&)>& f)
    {
        failed = false;
        sync = std::make_unique<Barrier>(np);
        t_last = now();
        const auto one = [&](Card& k) {
            try { f(k); k.q.wait_and_throw(); k.q2.wait_and_throw(); }
            catch (const std::exception& e) {
                { std::lock_guard<std::mutex> l(mtx); if (err.empty()) err = std::string("card ") + std::to_string(k.id) + ": " + e.what(); }
                failed = true;
                sync->arrive_and_drop();
            }
        };
        std::vector<std::thread> t;
        for (int i = 1; i < np; ++i) t.emplace_back(one, std::ref(*K[i]));
        one(*K[0]);
        for (auto& x : t) x.join();
        return !failed;
    }
    static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
    void lap(Card& k, const char* what)
    {
        if (!prof) return;
        k.q.wait();
        meet(k);
        if (k.id == 0) { const double t = now(); fprintf(stderr, "SPLIT %8.1f ms  %s\n", t - t_last, what); t_last = t; }
    }
    void meet(Card&) { sync->arrive_and_wait(); if (failed) throw std::runtime_error("stopped by another card"); }
    template <class F> void single(Card& k, F f) { k.q.wait(); meet(k); if (k.id == 0) f(); meet(k); }
    template <class V> void fromFirst(Card& k, V* v, sz len)   // host values of the first card for all
    {
        single(k, [&] { shared.assign(v, v + len); });
        for (sz i = 0; i < len; ++i) v[i] = static_cast<V>(shared[i]);
        meet(k);
    }

    /// M += M of the other cards (same bits on every card for two cards).
    template <class V> void sum(Card& k, V* M, sz len)
    {
        k.q.wait();
        if (np == 1) return;
        const sz piece = PIECE * sizeof(float) / sizeof(V);
        V* SR = reinterpret_cast<V*>(k.SR.need(PIECE));
        for (sz o = 0; o < len; o += piece) {
            const sz l = std::min(piece, len - o);
            V* x = M + o;
            k.q.memcpy(k.HR, x, l * sizeof(V)).wait();
            meet(k);
            if (np > 2) k.q.memset(x, 0, l * sizeof(V));
            for (int j = 0; j < np; ++j) {
                if (np == 2 && j == k.id) continue;
                k.q.memcpy(SR, K[j]->HR, l * sizeof(V));
                k.q.parallel_for(sycl::range<1>(l), [=](sycl::id<1> e) { x[e] += SR[e]; });
            }
            k.q.wait();
            meet(k);
        }
    }
    double sumHost(Card& k, double v)
    {
        std::vector<double> all(1, v);
        single(k, [&] { shared.assign(np, 0.0); });
        shared[k.id] = v;
        meet(k);
        double s = 0.0;
        for (int j = 0; j < np; ++j) s += shared[j];
        meet(k);
        return s;
    }
    /// Every card has the columns lo[k] .. lo[k + 1] - 1 (ld rows) of M; afterwards all have all.
    void gatherColumns(Card& k, float* M, sz ld, const std::vector<sz>& lo)
    {
        k.q.wait();
        if (np == 1) return;
        for (int s = 0; s < np; ++s) {   // one sender at a time per slot, all cards at once
            const int from = (k.id + s) % np;
            if (s == 0) continue;
            sz most = 0;
            for (int j = 0; j < np; ++j) most = std::max(most, (lo[j + 1] - lo[j]) * ld);
            for (sz o = 0; o < most; o += PIECE) {
                const auto len = [&](int j) { const sz t = (lo[j + 1] - lo[j]) * ld; return o < t ? std::min(PIECE, t - o) : sz(0); };
                if (len(k.id)) k.q.memcpy(k.HR, M + lo[k.id] * ld + o, 4 * len(k.id)).wait();
                meet(k);
                if (len(from)) k.q.memcpy(M + lo[from] * ld + o, K[from]->HR, 4 * len(from)).wait();
                meet(k);
            }
        }
    }
    void broadcast(Card& k, float* M, sz len)
    {
        k.q.wait();
        for (sz o = 0; o < len && np > 1; o += PIECE) {
            const sz l = std::min(PIECE, len - o);
            if (k.id == 0) k.q.memcpy(k.HR, M + o, 4 * l).wait();
            meet(k);
            if (k.id != 0) k.q.memcpy(M + o, K[0]->HR, 4 * l).wait();
            meet(k);
        }
    }

    // ---- rows of the other cards ---------------------------------------------------------------------------------------
    /// X (n rows, all functions this card needs) = columns j .. j + w - 1 of the matrices src, one after the other.
    void fetch(Card& k, const std::vector<const float*>& src, sz j, sz w, float* X)
    {
        sycl::queue& q = k.q2;
        const sz m = k.m, r0 = k.r0, n = this->n, ns = src.size();
        float* S1 = k.S1;
        for (sz s = 0; s < ns; ++s) {
            const float* C = src[s] + j * m;
            float* x = X + s * w * n;
            q.parallel_for(sycl::range<2>(w, m), [=](sycl::id<2> d) { x[r0 + d[1] + d[0] * n] = C[d[1] + d[0] * m]; });
        }
        if (np == 1) { q.wait(); return; }
        sz at = 0;
        for (int to = 0; to < np; ++to) {
            if (to == k.id) continue;
            const sz ld = K[to]->ntake[k.id];
            for (sz s = 0; s < ns; ++s) {
                const float* C = src[s] + j * m;
                sz o = at + s * w * ld;
                for (const auto& r : K[to]->take[k.id]) {
                    const sz a = r.first - r0, h = r.second - r.first, oo = o;
                    q.parallel_for(sycl::range<2>(w, h), [=](sycl::id<2> d) { S1[oo + d[1] + d[0] * ld] = C[a + d[1] + d[0] * m]; });
                    o += h;
                }
            }
            at += ns * w * ld;
        }
        if (at) q.memcpy(k.H, S1, 4 * at);
        q.wait();
        meet(k);
        for (int from = 0; from < np; ++from) {
            if (from == k.id) continue;
            sz start = 0;   // place of this card's rows in the sender's memory
            for (int to = 0; to < k.id; ++to) if (to != from) start += ns * w * K[to]->ntake[from];
            const sz ld = k.ntake[from];
            if (!ld) continue;
            q.memcpy(S1, K[from]->H + start, 4 * ns * w * ld);
            for (sz s = 0; s < ns; ++s) {
                float* x = X + s * w * n;
                sz o = s * w * ld;
                for (const auto& r : k.take[from]) {
                    const sz a = r.first, h = r.second - r.first, oo = o;
                    q.parallel_for(sycl::range<2>(w, h), [=](sycl::id<2> d) { x[a + d[1] + d[0] * n] = S1[oo + d[1] + d[0] * ld]; });
                    o += h;
                }
            }
        }
        q.wait();
        meet(k);
    }
    /// use(X, j, w) for all columns in pieces; the next piece is fetched while the products of this one run.
    template <class Use> void pieces(Card& k, const std::vector<const float*>& src, sz nc, Use use)
    {
        const sz step = W / src.size();
        k.X1.need(n * W); k.X2.need(n * W);
        k.q.wait();
        std::future<void> next = std::async(std::launch::async, [&] { fetch(k, src, 0, std::min(step, nc), k.X1); });
        for (sz j = 0, i = 0; j < nc; j += step, ++i) {
            float *X = i & 1 ? k.X2 : k.X1, *Y = i & 1 ? k.X1 : k.X2;
            next.get();
            k.q.wait();
            if (j + step < nc) next = std::async(std::launch::async, [&, j, Y] { fetch(k, src, j + step, std::min(step, nc - j - step), Y); });
            use(X, j, std::min(step, nc - j));
        }
        k.q.wait();
    }
    /// Y = A C + diag C in FP32, A packed values of F or S without the diagonal.
    void product(Card& k, const float* A, const double* diag, const float* C, sz nc, float* Y, Mode mode)
    {
        const sz m = k.m, r0 = k.r0, n = this->n;
        pieces(k, { C }, nc, [&](const float* X, sz j, sz w) {
            sz last = sz(-1);
            for (const Span& s : k.F) {
                B::gemm(k.q, N, N, s.h, w, s.b - s.a, 1.0f, A + s.off, s.h, X + s.a, n, s.r == last ? 1.0f : 0.0f, Y + s.r - r0 + j * m, m, mode);
                last = s.r;
            }
        });
        k.q.parallel_for(sycl::range<2>(nc, m), [=](sycl::id<2> d) { const sz e = d[1] + d[0] * m; Y[e] += static_cast<float>(diag[r0 + d[1]]) * C[e]; });
    }
    /// Y += A C, FP32 products over chunks of columns of A summed in FP64; chunk = 0: a whole row of blocks in FP32 (sums on a grid are exact).
    void product64(Card& k, const float* A, const float* C, sz nc, double* Y, sz chunk, Mode mode)
    {
        const sz m = k.m, r0 = k.r0, n = this->n;
        float* t = k.small.need(sz(BLOCK) * W);
        pieces(k, { C }, nc, [&](const float* X, sz j, sz w) {
            for (sz i = 0; i < k.F.size();) {
                const sz r = k.F[i].r, h = k.F[i].h;
                bool open = false;
                const auto add = [&] {
                    double* y = Y + r - r0 + j * m;
                    k.q.parallel_for(sycl::range<2>(w, h), [=](sycl::id<2> d) { y[d[1] + d[0] * m] += t[d[1] + d[0] * h]; });
                    open = false;
                };
                for (; i < k.F.size() && k.F[i].r == r; ++i) {
                    const Span& s = k.F[i];
                    const sz c = chunk ? chunk : s.b - s.a;
                    for (sz a = s.a; a < s.b; a += c) {
                        B::gemm(k.q, N, N, h, w, std::min(c, s.b - a), 1.0f, A + s.off + (a - s.a) * h, h, X + a, n, open ? 1.0f : 0.0f, t, h, mode);
                        open = true;
                        if (chunk) add();
                    }
                }
                if (open) add();
            }
        });
    }

    /// Y += A (C1 + C2) in FP64, A packed in FP64 without the diagonal, C1 and C2 the FP32 parts of an FP64 matrix.
    void productFP64(Card& k, const double* A, const float* C1, const float* C2, sz nc, double* Y)
    {
        const sz m = k.m, r0 = k.r0, n = this->n;
        double* X = k.Xd.need(n * (W / 2));
        pieces(k, { C1, C2 }, nc, [&](const float* Xf, sz j, sz w) {
            k.q.parallel_for(sycl::range<1>(n * w), [=](sycl::id<1> e) { X[e] = double(Xf[e]) + Xf[e + n * w]; });
            for (const Span& s : k.F) oneapi::mkl::blas::column_major::gemm(k.q, N, N, s.h, w, s.b - s.a, 1.0, A + s.off, s.h, X + s.a, n, 1.0, Y + s.r - r0 + j * m, m);
        });
    }
    /// k.Vd = F or S in FP64, sent as two FP32 parts.
    template <class First, class Second> void loadFP64(Card& k, Buf<float> Card::*V, First first, Second second)
    {
        double* D = k.Vd.need(k.nF);
        single(k, first);
        copy(k, D, static_cast<float*>(k.*V), k.nF);
        k.q.wait();
        single(k, second);
        add(k, D, static_cast<float*>(k.*V), k.nF);
        k.q.wait();
    }

    // ---- vector work ---------------------------------------------------------------------------------------------------
    /// g_j = sum_i A_ij B_ij over all cards, FP64.
    template <class Va, class Vb> std::vector<double> coldot(Card& k, const Va* Ap, const Vb* Bp, sz nc)
    {
        const sz m = k.m;
        double* out = k.h.need(n);
        k.q.submit([&](sycl::handler& c) {
            sycl::local_accessor<double, 1> loc(256, c);
            c.parallel_for(sycl::nd_range<1>(nc * 256, 256), [=](sycl::nd_item<1> it) {
                const sz j = it.get_group(0);
                double s = 0.0;
                for (sz i = it.get_local_id(0); i < m; i += 256) s += double(Ap[i + j * m]) * double(Bp[i + j * m]);
                const double r = sycl::reduce_over_group(it.get_group(), s, sycl::plus<double>());
                if (it.get_local_id(0) == 0) out[j] = r;
            });
        });
        sum(k, out, nc);
        std::vector<double> v(nc);
        k.q.memcpy(v.data(), out, nc * sizeof(double)).wait();
        return v;
    }
    /// M (na x nb) = A^T B summed over the cards; the split of oneMKL's FP32 sums does not matter here.
    void gram(Card& k, const float* Ap, sz na, const float* Bp, sz nb, float* M, Mode mode)
    {
        B::gemm(k.q, T, N, na, nb, k.m, 1.0f, Ap, k.m, Bp, k.m, 0.0f, M, na, mode);
        sum(k, M, na * nb);
    }
    template <class To, class From> void copy(Card& k, To* to, const From* from, sz len)
    {
        k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { to[e] = static_cast<To>(from[e]); });
    }
    template <class To, class From> void add(Card& k, To* to, const From* from, sz len)
    {
        k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { to[e] += static_cast<To>(from[e]); });
    }
    double maxRowSum(Card& k, const float* M, sz nc)
    {
        double* v = k.h.need(n);
        k.q.submit([&](sycl::handler& c) {
            c.parallel_for(sycl::nd_range<1>(nc * 256, 256), [=](sycl::nd_item<1> it) {
                const sz j = it.get_group(0);
                double s = 0.0;
                for (sz i = it.get_local_id(0); i < nc; i += 256) s += sycl::fabs(double(M[i + j * nc]));
                const double r = sycl::reduce_over_group(it.get_group(), s, sycl::plus<double>());
                if (it.get_local_id(0) == 0) v[j] = r;
            });
        });
        std::vector<double> x(nc);
        k.q.memcpy(x.data(), v, nc * sizeof(double)).wait();
        double most = 0.0;
        for (double y : x) most = std::isfinite(y) ? std::max(most, y) : 1.0e30;
        fromFirst(k, &most, 1);
        return most;
    }

    // ---- matrices on the pattern ---------------------------------------------------------------------------------------
    /// Values of the entries src of card j (caller's order, first card) into its packed blocks V; f(entry) in FP32. First card's thread only.
    template <class Fn> void load(Buf<float> Card::*V, Fn f)
    {
        Card& a = *K[0];
        for (int j = 0; j < np; ++j) {
            Card& c = *K[j];
            const sz len = srcF[j]->n;
            const int *src = *srcF[j], *dst = c.dstF;
            float *s = stage.need(len), *v = (c.*V).need(c.nF), *in = c.SR.need(PIECE);
            a.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { s[e] = src[e] < 0 ? 0.0f : f(src[e]); }).wait();
            c.q.memset(v, 0, 4 * c.nF);
            if (j == 0) { c.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { v[dst[e]] = s[e]; }).wait(); continue; }
            for (sz o = 0; o < len; o += PIECE) {
                const sz l = std::min(PIECE, len - o);
                a.q.memcpy(a.HR, s + o, 4 * l).wait();
                c.q.memcpy(in, a.HR, 4 * l);
                c.q.parallel_for(sycl::range<1>(l), [=](sycl::id<1> e) { v[dst[o + e]] = in[e]; }).wait();
            }
        }
    }
    void loadDiagonal(const double* A, Buf<double> Card::*D)
    {
        Card& a = *K[0];
        const int* de = diag;
        double* s = stageD.need(n);
        a.q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> p) { s[p] = A[de[p]]; });
        std::vector<double> h(n);
        a.q.memcpy(h.data(), s, n * sizeof(double)).wait();
        for (auto& c : K) c->q.memcpy((c.get()->*D).need(n), h.data(), n * sizeof(double)).wait();
    }
    void loadF(const double* F) { load(&Card::Vf, [=](int e) { return static_cast<float>(F[e]); }); loadDiagonal(F, &Card::d); }
    /// F on grids (part 1) and the rest (part 2), a power-of-two grid per row (the sums run along a row); after part 2 loadF() again for the whole.
    void loadFPart(const double* F, int part)
    {
        Card& a = *K[0];
        const int *cp = colptr, *de = diag, *row = drow;
        double* h = gridF.need(n);
        if (part == 1) {   // without the diagonal, which is much larger and multiplied in FP64
            a.q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> p) { h[row[de[p]]] = de[p]; }).wait();
            a.q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) {
                const int own = static_cast<int>(h[i]);
                double q = 0.0;
                for (int e = cp[i]; e < cp[i + 1]; ++e) q += e == own ? 0.0 : F[e] * F[e];
                h[i] = q > 0.0 ? grid_of(q) : 0.0;
            }).wait();
        }
        load(&Card::Vf, [=](int e) { const double x = h[row[e]], g = x > 0.0 ? sycl::rint(F[e] / x) * x : 0.0; return static_cast<float>(part == 1 ? g : F[e] - g); });
    }
    void loadS(int kind)
    {
        if (s_kind == kind) return;
        const double *S = this->S, *h = gridS;
        const int* row = drow;
        if (kind == 0) load(&Card::Vs, [=](int e) { return static_cast<float>(S[e]); });
        else load(&Card::Vs, [=](int e) { const double x = h[row[e]], g = sycl::rint(S[e] / x) * x; return static_cast<float>(kind == 1 ? g : S[e] - g); });
        s_kind = kind;
    }

    // ---- orbitals ------------------------------------------------------------------------------------------------------
    /// All orbitals: C^T S C = R^T R, C <- C R^-1; the occupied ones mix among themselves only.
    void orthonormaliseAll(Card& k)
    {
        single(k, [&] { loadS(0); });
        const sz m = k.m, n = this->n, nb = 1024;
        float *Y = k.B1.need(m * n), *C = k.C;
        product(k, k.Vs, k.dS, C, n, Y, FULL);
        const std::vector<double> dg = coldot(k, C, Y, n);
        k.E.free();
        float* M = k.E.need(n * n);
        k.q.memset(M, 0, 4 * n * n);
        for (sz j = 0; j < n; j += nb) {
            const sz w = std::min(nb, n - j);
            B::gemm(k.q, T, N, j + w, w, m, 1.0f, C, m, Y + j * m, m, 0.0f, M + j * n, n, FULL);
        }
        sum(k, M, n * n);
        double* d = k.h.need(n);
        k.q.memcpy(d, dg.data(), n * sizeof(double)).wait();
        k.q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) { M[i[0] * (n + 1)] = static_cast<float>(d[i]); }).wait();
        {
            namespace L = oneapi::mkl::lapack;
            const auto up = oneapi::mkl::uplo::upper;
            Buf<float> work;
            k.bind(work);
            const sz lw = L::potrf_scratchpad_size<float>(k.q, up, n, n);
            L::potrf(k.q, up, n, M, n, work.need(lw), lw).wait_and_throw();
        }
        B::trsm(k.q, oneapi::mkl::side::right, oneapi::mkl::uplo::upper, N, oneapi::mkl::diag::nonunit, m, n, 1.0f, M, n, C, m).wait();
        k.E.free();
        lap(k, "all orbitals orthonormal");
    }
    /// C <- C (1 - E/2 + 3/8 E^2) for the occupied orbitals from E = C^T S C - 1; Y: m x no. false: E too large, C unchanged.
    bool series(Card& k, float* E, float* Q)
    {
        const double e = maxRowSum(k, E, no);
        if (trace && k.id == 0) fprintf(stderr, "PSTRACE split: |C^T S C - 1| <= %.3g\n", e);
        if (!(e < 3.0e-3)) return false;
        copy(k, Q, E, no * no);
        B::gemm(k.q, N, N, no, no, no, -0.375f, E, no, E, no, 0.5f, Q, no, CORR);
        return true;
    }
    void rotate(Card& k, const float* th, float* D)   // D = C_v theta, C_v -= C_o theta^T; C_o is left to the caller
    {
        const sz m = k.m;
        float *C = k.C, *Cv = C + no * m;
        B::gemm(k.q, N, N, m, no, nv, 1.0f, Cv, m, th, nv, 0.0f, D, m, CORR);
        B::gemm(k.q, N, T, m, nv, no, -1.0f, C, m, th, nv, 1.0f, Cv, m, CORR);
    }
    /// theta = G / (g_i - g_a); returns the largest one.
    float angles(Card& k, float* G)
    {
        const sz nv = this->nv, no = this->no;
        const double* g = k.g;
        float r = 0.0f;
        sycl::buffer<float> rb(&r, 1);
        k.q.submit([&](sycl::handler& c) {
            auto red = sycl::reduction(rb, c, sycl::maximum<float>());
            c.parallel_for(sycl::range<1>(nv * no), red, [=](sycl::id<1> e, auto& a) {
                G[e] = static_cast<float>(G[e] / (g[e[0] / nv] - g[no + e[0] % nv]));
                a.combine(sycl::fabs(G[e]));
            });
        }).wait();
        float v = rb.get_host_access()[0];
        fromFirst(k, &v, 1);
        return v;
    }
    void setG(Card& k, const std::vector<double>& v, sz at)
    {
        k.q.memcpy(k.g.need(n) + at, v.data(), v.size() * sizeof(double)).wait();
        single(k, [&] { std::copy(v.begin(), v.end(), g.begin() + at); });
    }
    /**
     * Outermost eigenvalue of a symmetric operator of size len: block Krylov space of 32 vectors from the outermost diagonal elements,
     * as edgeEigenvalue in xtb_gpu_context.cu. apply(X, Y): Y = A X for 32 columns, the same on every card.
     */
    template <class Apply> double edge(Card& k, const double* diagonal, sz len, bool highest, int blocks, Apply apply)
    {
        const sz w = std::min<sz>(32, len);
        blocks = static_cast<int>(std::min<sz>(blocks, len / w));
        const sz all = len * w * blocks, dim = w * blocks;
        Buf<float> buf;
        k.bind(buf);
        float *Q = buf.need(2 * all + dim * dim + w * w), *Y = Q + all, *P = Y + all, *R = P + dim * dim;
        std::vector<int> order(len);
        std::iota(order.begin(), order.end(), 0);
        std::partial_sort(order.begin(), order.begin() + w, order.end(), [&](int a, int b) {
            return diagonal[a] == diagonal[b] ? a < b : highest ? diagonal[a] > diagonal[b] : diagonal[a] < diagonal[b]; });
        std::vector<float> start(len * w, 0.0f);
        for (sz c = 0; c < w; ++c) start[order[c] + c * len] = 1.0f;
        k.q.memcpy(Q, start.data(), 4 * len * w).wait();
        int used = 0;
        std::vector<float> G(dim * dim), Ri(w * w);
        for (int j = 0; j < blocks; ++j) {
            apply(Q + j * len * w, Y + j * len * w);
            used = j + 1;
            if (used == blocks) break;
            float* X = Q + used * len * w;
            k.q.memcpy(X, Y + j * len * w, 4 * len * w);
            double good = 1.0;
            for (int pass = 0; pass < 2 && good > 0.0; ++pass) {
                B::gemm(k.q, T, N, used * w, w, len, 1.0f, Q, len, X, len, 0.0f, P, dim, EXACT);
                B::gemm(k.q, N, N, len, w, used * w, -1.0f, Q, len, P, dim, 1.0f, X, len, EXACT);
                B::gemm(k.q, T, N, w, w, len, 1.0f, X, len, X, len, 0.0f, P, w, EXACT);
                k.q.memcpy(G.data(), P, 4 * w * w).wait();
                fromFirst(k, G.data(), w * w);
                std::vector<double> L(w * w, 0.0), I(w * w, 0.0);   // G = U^T U, X <- X U^-1
                for (sz a = 0; a < w && good > 0.0; ++a)
                    for (sz b = a; b < w; ++b) {
                        double v = G[a + b * w];
                        for (sz c = 0; c < a; ++c) v -= L[c + a * w] * L[c + b * w];
                        if (a == b) { if (!(v > 1.0e-12 * G[a + a * w])) { good = 0.0; break; } L[a + a * w] = std::sqrt(v); }
                        else L[a + b * w] = v / L[a + a * w];
                    }
                if (good == 0.0) break;
                for (sz b = 0; b < w; ++b)
                    for (sz a = b + 1; a-- > 0;) {
                        double v = a == b ? 1.0 : 0.0;
                        for (sz c = a + 1; c <= b; ++c) v -= L[a + c * w] * I[c + b * w];
                        I[a + b * w] = v / L[a + a * w];
                    }
                for (sz e = 0; e < w * w; ++e) Ri[e] = static_cast<float>(I[e]);
                k.q.memcpy(R, Ri.data(), 4 * w * w).wait();
                B::gemm(k.q, N, N, len, w, w, 1.0f, X, len, R, w, 0.0f, Y + used * len * w, len, EXACT);
                k.q.memcpy(X, Y + used * len * w, 4 * len * w);
            }
            if (good == 0.0) break;   // the space is exhausted
        }
        const sz d = used * w;
        B::gemm(k.q, T, N, d, d, len, 1.0f, Q, len, Y, len, 0.0f, P, d, EXACT);
        k.q.memcpy(G.data(), P, 4 * d * d).wait();
        double value = highest ? -1.0e30 : 1.0e30;
        if (k.id == 0) {
            std::vector<double> A(d * d), e(d);
            for (sz a = 0; a < d; ++a) for (sz b = 0; b < d; ++b) A[a + b * d] = 0.5 * (double(G[a + b * d]) + G[b + a * d]);
            if (!curcuma::hostlapack::syevd(static_cast<int>(d), A.data(), e.data(), 1)) throw std::runtime_error("eigenvalues of the small matrix");
            value = highest ? e[d - 1] : e[0];
        }
        fromFirst(k, &value, 1);
        return value;
    }
    double homoOf(Card& k, const float* Goo)
    {
        const sz no = this->no;
        return edge(k, g.data(), no, true, 6, [&](const float* x, float* y) { B::gemm(k.q, N, N, no, std::min<sz>(32, no), no, 1.0f, Goo, no, x, no, 0.0f, y, no, EXACT); });
    }
    /// Lowest eigenvalue of F among the empty orbitals, with the F loaded now.
    double lumoOf(Card& k)
    {
        const sz m = k.m, w = std::min<sz>(32, nv);
        const float* Cv = k.C + no * m;
        Buf<float> t;
        k.bind(t);
        float *a = t.need(2 * m * w), *b = a + m * w;
        return edge(k, g.data() + no, nv, false, 9, [&](const float* x, float* y) {
            B::gemm(k.q, N, N, m, w, nv, 1.0f, Cv, m, x, nv, 0.0f, a, m, EXACT);
            product(k, k.Vf, k.d, a, w, b, EXACT);
            B::gemm(k.q, T, N, nv, w, m, 1.0f, Cv, m, b, m, 0.0f, y, nv, EXACT);
            sum(k, y, nv * w);
        });
    }
    /// G_vv theta - theta G_oo = -G_ov by conjugate gradients, see solveAngles in xtb_gpu_context.cu; th: start on entry. Columns split over the cards.
    void coupledAngles(Card& k)
    {
        std::vector<sz> lo(np + 1);
        for (int j = 0; j <= np; ++j) lo[j] = no * j / np;
        const sz c0 = lo[k.id], nc = lo[k.id + 1] - c0, len = nv * nc, nv = this->nv, no = this->no;
        const float *Gvv = k.Gvv, *Goo = k.Goo;
        const double* g = k.g;
        float *th = k.th, *r = k.r.need(len), *z = k.z.need(len), *A = k.A.need(len), *p = k.p.need(nv * no);
        const auto apply = [&](const float* v) {
            B::gemm(k.q, N, N, nv, nc, nv, 1.0f, Gvv, nv, v + c0 * nv, nv, 0.0f, A, nv, CORR);
            B::gemm(k.q, N, N, nv, nc, no, -1.0f, v, nv, Goo + c0 * no, no, 1.0f, A, nv, CORR);
        };
        const auto dot = [&](const float* x, const float* y) {
            double s = 0.0;
            sycl::buffer<double> sb(&s, 1);
            k.q.submit([&](sycl::handler& c) {
                auto red = sycl::reduction(sb, c, sycl::plus<double>());
                c.parallel_for(sycl::range<1>(len), red, [=](sycl::id<1> e, auto& a) { a += double(x[e]) * y[e]; });
            }).wait();
            return sumHost(k, sb.get_host_access()[0]);
        };
        float *own = th + c0 * nv, *po = p + c0 * nv;
        apply(th);
        k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) {
            const float d = static_cast<float>(g[no + e[0] % nv] - g[c0 + e[0] / nv]);
            r[e] = d * own[e] - A[e]; z[e] = r[e] / d; po[e] = z[e]; });
        double rz = dot(r, z);
        const double first = rz;
        int it = 0;
        for (; it < 12 && rz > 1.0e-4 * first && rz > 0.0; ++it) {
            gatherColumns(k, p, nv, lo);
            apply(p);
            const double pA = dot(po, A);
            if (!(pA > 0.0)) break;
            const float al = static_cast<float>(rz / pA);
            k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) {
                own[e] += al * po[e]; r[e] -= al * A[e]; z[e] = r[e] / static_cast<float>(g[no + e[0] % nv] - g[c0 + e[0] / nv]); });
            const double next = dot(r, z);
            const float be = static_cast<float>(next / rz);
            k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { po[e] = z[e] + be * po[e]; });
            rz = next;
        }
        gatherColumns(k, th, nv, lo);
        k.r.free(); k.z.free(); k.A.free(); k.p.free();
        if (!std::isfinite(rz)) throw std::runtime_error("angles of the coupled orbitals");
        if (trace && k.id == 0) fprintf(stderr, "PSTRACE split angles: %d steps, residual^2 %.3g -> %.3g\n", it, first, rz);
        lap(k, "coupled angles");
    }
    /// F among the empty orbitals diagonal: C_v <- C_v V, G_ov <- V^T G_ov, g_v <- eigenvalues.
    void diagonaliseEmpty(Card& k)
    {
        const sz nv = this->nv, m = k.m;
        std::vector<double> e(nv);
        float *V = k.Gvv, *Cv = k.C + no * m, *th = k.th;
        single(k, [&] {
            SyclrtLib lib;
            lib.stream = stream0;
            int lw = 0, info = 1;
            Buf<float> w, work;
            k.bind(w); k.bind(work);
            w.need(nv);
            if (cusolverDnSsyevd_bufferSize(&lib, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, nv, V, nv, w, &lw) != CUSOLVER_STATUS_SUCCESS
                || cusolverDnSsyevd(&lib, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, nv, V, nv, w, work.need(std::max(1, lw)), lw, &infoOnDevice(k)[0]) != CUSOLVER_STATUS_SUCCESS)
                throw std::runtime_error("eigenvalues of F among the empty orbitals");
            k.q.memcpy(&info, infoBuf, sizeof(int)).wait();
            if (info != 0) throw std::runtime_error("eigenvalues of F among the empty orbitals did not converge");
            std::vector<float> wf(nv);
            k.q.memcpy(wf.data(), w, 4 * nv).wait();
            std::copy(wf.begin(), wf.end(), e.begin());
        });
        fromFirst(k, e.data(), nv);
        broadcast(k, V, nv * nv);
        float* t = k.B1.need(std::max(m * nv, nv * no));
        B::gemm(k.q, N, N, m, nv, nv, 1.0f, Cv, m, V, nv, 0.0f, t, m, FULL);
        k.q.memcpy(Cv, t, 4 * m * nv);
        B::gemm(k.q, T, N, nv, no, nv, 1.0f, V, nv, th, nv, 0.0f, t, nv, FULL);
        k.q.memcpy(th, t, 4 * nv * no);
        k.q.memset(V, 0, 4 * nv * nv).wait();
        setG(k, e, no);
        const double* gd = k.g;
        const sz no = this->no;
        k.q.parallel_for(sycl::range<1>(nv), [=](sycl::id<1> i) { V[i[0] * (nv + 1)] = static_cast<float>(gd[no + i[0]]); });
        lap(k, "empty orbitals diagonalised");
    }
    cudaStream_t stream0 = nullptr;
    Buf<int> infoBuf;
    int* infoOnDevice(Card&) { return infoBuf.need(1); }

    /// Memory for rows that travel; called with idle cards.
    void hostMemory(Card& k)
    {
        sz len = 0;
        for (int to = 0; to < np; ++to) if (to != k.id) len += K[to]->ntake[k.id];
        sz in = 0;
        for (sz t : k.ntake) in = std::max(in, t);
        k.S1.need(std::max<sz>(1, std::max(len, in) * W));
        if (k.nH < len * W) {
            if (k.H) sycl::free(k.H, k.q);
            k.H = sycl::malloc_host<float>(len * W, k.q);
            k.nH = len * W;
            if (!k.H) throw std::runtime_error("no host memory for the exchange");
        }
        if (!k.HR) k.HR = sycl::malloc_host<float>(PIECE, k.q);
        if (!k.HR) throw std::runtime_error("no host memory for the exchange");
    }
};

XtbSplitOrbitals::XtbSplitOrbitals(const std::vector<cudaStream_t>& cards) : m(std::make_unique<Impl>())
{
    m->np = static_cast<int>(cards.size());
    m->stream0 = cards.at(0);
    for (int i = 0; i < m->np; ++i) {
        auto c = std::make_unique<Card>();
        c->id = i;
        const sycl::queue& q = syclrt::queue_for(cards[i]);
        c->q = sycl::queue(q.get_context(), q.get_device(), sycl::property::queue::in_order());
        c->q2 = sycl::queue(q.get_context(), q.get_device(), sycl::property::queue::in_order());
        c->bindAll();
        m->K.push_back(std::move(c));
    }
    Card& a = *m->K[0];
    a.bind(m->diag); a.bind(m->gridS); a.bind(m->gridF); a.bind(m->drow); a.bind(m->stage); a.bind(m->stageD); a.bind(m->infoBuf);
    m->trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    m->prof = std::getenv("CURCUMA_GPU_PROFILE") != nullptr;
}

XtbSplitOrbitals::~XtbSplitOrbitals()
{
    for (auto& k : m->K) {
        k->q.wait(); k->q2.wait();
        if (k->H) sycl::free(k->H, k->q);
        if (k->HR) sycl::free(k->HR, k->q);
    }
}

const std::vector<double>& XtbSplitOrbitals::quotients() const { return m->g; }
float XtbSplitOrbitals::maxAngle() const { return m->max_theta; }
const std::string& XtbSplitOrbitals::error() const { return m->err; }
size_t XtbSplitOrbitals::bytes(int card) const { return m->K.at(card)->peak; }
bool XtbSplitOrbitals::haveOrbitals() const { return m->have; }
void XtbSplitOrbitals::dropOrbitals() { m->have = false; }

bool XtbSplitOrbitals::setPattern(const SplitPattern& p, int nocc)
{
    Impl& I = *m;
    I.err.clear();
    const int np = I.np;
    const sz n = p.n, no = nocc, nblk = (n + BLOCK - 1) / BLOCK;
    if (nocc <= 0 || no >= n) { I.err = "no occupied or no empty orbitals"; return false; }
    // Rows of each card: borders at blocks, equal work. The orbitals stay where they are as long as the borders do.
    std::vector<double> work(nblk, 0.0);
    for (const auto& s : p.spans) work[s.row / BLOCK] += s.count;
    const double all = std::accumulate(work.begin(), work.end(), 0.0);
    std::vector<sz> border(np + 1, n);
    border[0] = 0;
    double before = 0.0;
    for (sz b = 0, k = 1; b < nblk && k < sz(np); ++b) { before += work[b]; while (k < sz(np) && before >= all * k / np) border[k++] = std::min(n, (b + 1) * BLOCK); }
    const bool same = I.have && n == I.n && no == I.no && std::equal(p.pos, p.pos + n, I.pos.begin(), I.pos.end());
    if (same) border = I.border;   // a little less balanced, but no orbital moves
    else I.have = false;
    for (int k = 0; k < np; ++k) if (border[k + 1] <= border[k]) { I.err = "too few functions for the number of cards"; return false; }
    I.n = n; I.no = no; I.nv = n - no; I.nnz = p.nnz; I.border = border;
    I.pos.assign(p.pos, p.pos + n);
    I.g.resize(n, 0.0);
    I.perm = p.perm; I.colptr = p.colptr;
    I.s_kind = -1;
    I.exact64 = I.fc = I.gvv = I.orth = false;
    const auto cardOf = [&](sz r) { return static_cast<int>(std::upper_bound(border.begin(), border.end(), r) - border.begin()) - 1; };

    std::vector<std::vector<int>> lutF(np), lutP(np);   // per block and column: place of the column in the packed values / BLOCK rows, -1 = not stored
    try {
        for (int i = 0; i < np; ++i) {
            Card& k = *I.K[i];
            k.r0 = border[i]; k.r1 = border[i + 1]; k.m = k.r1 - k.r0;
            k.F.clear(); k.P.clear(); k.nF = k.nP = 0;
            for (const auto& s : p.spans) {
                const sz r = s.row, h = std::min<sz>(BLOCK, n - r), a = s.first, b = a + s.count;
                const int own = cardOf(r);
                if (own == i) { k.F.push_back({ r, h, a, b, k.nF }); k.nF += h * (b - a); }
                // Density, each pair of blocks once: inside a card the lower triangle, between two cards the rows of the lower card, blocks in turn
                const auto part = [&](sz lo, sz hi) { if (lo < hi) { k.P.push_back({ r, h, lo, hi, k.nP }); k.nP += h * (hi - lo); } };
                if (own == i) part(std::max(a, k.r0), std::min(b, r + h));
                for (int c = own + 1; c < np; ++c)
                    if (((r / BLOCK) & 1 ? c : own) == i) part(std::max(a, border[c]), std::min(b, border[c + 1]));
            }
            std::vector<char> want(n, 0);
            const auto mark = [&](sz a, sz b) { std::fill(want.begin() + a, want.begin() + b, 1); };
            for (const Span& s : k.F) mark(s.a, s.b);
            for (const Span& s : k.P) { mark(s.a, s.b); mark(s.r, s.r + s.h); }
            k.take.assign(np, {}); k.ntake.assign(np, 0);
            for (int j = 0; j < np; ++j) {
                if (j == i) continue;
                for (sz x = border[j]; x < border[j + 1];) {
                    if (!want[x]) { ++x; continue; }
                    sz y = x;
                    while (y < border[j + 1] && want[y]) ++y;
                    k.take[j].push_back({ x, y }); k.ntake[j] += y - x;
                    x = y;
                }
            }
            lutF[i].assign(nblk * n, -1); lutP[i].assign(nblk * n, -1);
            for (const Span& s : k.F) for (sz c = s.a; c < s.b; ++c) lutF[i][s.r / BLOCK * n + c] = static_cast<int>(s.off + (c - s.a) * s.h);
            for (const Span& s : k.P) for (sz c = s.a; c < s.b; ++c) lutP[i][s.r / BLOCK * n + c] = static_cast<int>(s.off + (c - s.a) * s.h);
        }
        // Places of the stored entries
        const int nth = std::max(1, syclrtHostThreads());
        struct List { std::vector<int> src, dst; };
        std::vector<std::vector<List>> f(nth, std::vector<List>(np)), d(nth, std::vector<List>(np));
        std::vector<int> diag(n, -1);
        std::atomic<bool> good { true };
        std::vector<std::thread> pool;
        for (int t = 0; t < nth; ++t)
            pool.emplace_back([&, t] {
                const sz e0 = sz(p.nnz) * t / nth, e1 = sz(p.nnz) * (t + 1) / nth;
                for (sz e = e0; e < e1; ++e) {
                    const sz x = p.pos[p.row[e]], y = p.pos[p.col[e]], bx = x / BLOCK, by = y / BLOCK;
                    const int own = cardOf(x), other = cardOf(y);
                    if (x == y) diag[x] = static_cast<int>(e);
                    const int at = lutF[own][bx * n + y];
                    if (at < 0) { good = false; return; }
                    f[t][own].src.push_back(x == y ? -1 : static_cast<int>(e));
                    f[t][own].dst.push_back(at + static_cast<int>(x - bx * BLOCK));
                    if (p.row[e] > p.col[e]) continue;
                    // the pair (x, y) once, where the density stores it
                    sz r = own == other ? std::max(x, y) : std::min(x, y), c = own == other ? std::min(x, y) : std::max(x, y);
                    const int lower = std::min(own, other), who = own == other ? own : ((r / BLOCK) & 1 ? std::max(own, other) : lower);
                    const int ap = lutP[who][r / BLOCK * n + c];
                    if (ap < 0) { good = false; return; }
                    d[t][who].src.push_back(static_cast<int>(e));
                    d[t][who].dst.push_back(ap + static_cast<int>(r % BLOCK));
                    (void)by;
                }
            });
        for (auto& t : pool) t.join();
        if (!good || std::count(diag.begin(), diag.end(), -1)) { I.err = "an entry of the pair pattern lies outside the blocks"; return false; }
        Card& a = *I.K[0];
        const auto upload = [](sycl::queue& q, Buf<int>& b, const std::vector<int>& v) { q.memcpy(b.need(std::max<sz>(1, v.size())), v.data(), 4 * v.size()).wait(); };
        I.srcF.clear(); I.srcP.clear();
        for (int i = 0; i < np; ++i) {
            const auto join = [&](std::vector<std::vector<List>>& l, Buf<int>& src, Buf<int>& dst) {
                List all;
                for (auto& t : l) { all.src.insert(all.src.end(), t[i].src.begin(), t[i].src.end()); all.dst.insert(all.dst.end(), t[i].dst.begin(), t[i].dst.end()); t[i] = List(); }
                src.free(); dst.free();
                upload(a.q, src, all.src); upload(I.K[i]->q, dst, all.dst);
            };
            I.srcF.push_back(std::make_unique<Buf<int>>()); I.srcP.push_back(std::make_unique<Buf<int>>());
            a.bind(*I.srcF[i]); a.bind(*I.srcP[i]);
            join(f, *I.srcF[i], I.K[i]->dstF);
            join(d, *I.srcP[i], I.K[i]->dstP);
        }
        upload(a.q, I.diag, diag);
        I.drow.free();
        a.q.memcpy(I.drow.need(p.nnz), p.row, 4 * sz(p.nnz)).wait();
        for (auto& k : I.K) I.hostMemory(*k);
    } catch (const std::exception& e) { I.err = e.what(); return false; }
    if (I.trace)
        for (auto& k : I.K) fprintf(stderr, "PSTRACE split card %d: rows %zu, blocks of F %.2f GB, density %.2f GB\n", k->id, k->m, 4e-9 * k->nF, 4e-9 * k->nP);
    return true;
}

void XtbSplitOrbitals::setOverlap(const double* S)
{
    Impl& I = *m;
    I.S = S;
    I.s_kind = -1;
    Card& a = *I.K[0];
    double* h = I.gridS.need(I.n);
    const int* cp = I.colptr;
    a.q.parallel_for(sycl::range<1>(I.n), [=](sycl::id<1> i) {
        double q = 0.0;
        for (int e = cp[i]; e < cp[i + 1]; ++e) q += S[e] * S[e];
        h[i] = grid_of(q);
    }).wait();
    I.loadDiagonal(S, &Card::dS);
}

bool XtbSplitOrbitals::setOrbitals(const std::vector<SplitMolecule>& mol)
{
    Impl& I = *m;
    I.err.clear();
    I.have = I.run([&](Card& k) {
        std::vector<int> at, col;
        std::vector<float> v;
        for (const auto& x : mol)
            for (sz i = 0; i < x.ao.size(); ++i) {
                const sz r = I.pos[x.ao[i]];
                if (r < k.r0 || r >= k.r1) continue;
                for (sz c = 0; c < x.place.size(); ++c) { at.push_back(static_cast<int>(r - k.r0)); col.push_back(x.place[c]); v.push_back(static_cast<float>(x.c[i + c * x.ao.size()])); }
            }
        const sz mm = k.m, len = v.size();
        float* C = k.C.need(mm * I.n);
        k.q.memset(C, 0, 4 * mm * I.n);
        Buf<int> a, b; Buf<float> x;
        k.bind(a); k.bind(b); k.bind(x);
        int *pa = a.need(len), *pb = b.need(len);
        float* px = x.need(len);
        k.q.memcpy(pa, at.data(), 4 * len); k.q.memcpy(pb, col.data(), 4 * len); k.q.memcpy(px, v.data(), 4 * len);
        k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { C[pa[e] + pb[e] * mm] = px[e]; }).wait();
    });
    I.exact64 = false;
    return I.have;
}

XtbSplitOrbitals::Result XtbSplitOrbitals::firstStep(const double* F, bool diagonalise, double kT)
{
    Impl& I = *m;
    I.err.clear();
    I.exact64 = I.fc = I.orth = false;
    std::atomic<int> result { Failed };
    const bool ok = I.run([&](Card& k) {
        const sz mm = k.m, n = I.n, no = I.no, nv = I.nv;
        for (auto* b : { &k.Co, &k.To, &k.Xo }) b->free();
        for (auto* b : { &k.B2, &k.Goo, &k.Pa, &k.Pb }) b->free();
        I.orthonormaliseAll(k);
        I.single(k, [&] { I.loadF(F); });
        float *C = k.C, *Cv = C + no * mm, *Y = k.B1.need(mm * n);
        I.product(k, k.Vf, k.d, C, n, Y, FULL);
        I.setG(k, I.coldot(k, C, Y, n), 0);
        I.lap(k, "F C");
        I.gram(k, Cv, nv, Y + no * mm, nv, k.Gvv.need(nv * nv), FULL);
        I.gram(k, C, no, Y, no, k.Goo.need(no * no), FULL);
        I.gram(k, Cv, nv, Y, no, k.th.need(nv * no), FULL);
        I.lap(k, "G_vv, G_oo, G_ov");
        if (diagonalise) I.diagonaliseEmpty(k);
        const double homo = I.homoOf(k, k.Goo);
        const double lumo = diagonalise ? I.g[no] : I.edge(k, I.g.data() + no, nv, false, 5, [&](const float* x, float* y) {
            B::gemm(k.q, N, N, nv, std::min<sz>(32, nv), nv, 1.0f, k.Gvv, nv, x, nv, 0.0f, y, nv, EXACT); });
        const float most = I.angles(k, k.th);
        if (k.id == 0) {
            I.max_theta = most;
            if (I.trace) fprintf(stderr, "PSTRACE split first step: homo %.9g lumo %.9g max_theta %.4g\n", homo, lumo, most);
        }
        if (!(lumo - homo > std::max(30.0 * kT, 0.05)) || !(most < 0.15f)) { result = Rejected; return; }
        I.coupledAngles(k);
        float* D = k.B1;
        I.rotate(k, k.th, D);
        I.add(k, C, D, mm * no);
        I.lap(k, "rotation");
        k.Goo.free(); k.th.free();
        I.orthonormaliseAll(k);
        k.B1.free();
        I.setG(k, { homo, lumo }, no - 1);
        result = Done;
    });
    I.gvv = ok && result == Done;
    if (!ok) I.have = false;
    return ok ? static_cast<Result>(result.load()) : Failed;
}

XtbSplitOrbitals::Result XtbSplitOrbitals::stepFP32(const double* F, double last_dq, double kT)
{
    Impl& I = *m;
    I.err.clear();
    I.fc = I.exact64 = false;
    std::atomic<int> result { Failed };
    const bool ok = I.run([&](Card& k) {
        const sz mm = k.m, n = I.n, no = I.no, nv = I.nv;
        for (auto* b : { &k.Co, &k.To, &k.Xo }) b->free();
        I.single(k, [&] { I.loadF(F); });
        const bool all = !(last_dq < 0.05);   // the empty quotients only divide; near convergence the old ones do
        float *C = k.C, *Cv = C + no * mm, *Y = k.B1.need(mm * (all ? n : std::max(no, nv)));
        I.product(k, k.Vf, k.d, C, all ? n : no, Y, FULL);
        I.setG(k, I.coldot(k, C, Y, all ? n : no), 0);
        I.lap(k, "F C");
        I.gram(k, Cv, nv, Y, no, k.th.need(nv * no), FULL);
        const float most = I.angles(k, k.th);
        const double homo = *std::max_element(I.g.begin(), I.g.begin() + no), lumo = *std::min_element(I.g.begin() + no, I.g.end());
        if (k.id == 0) {
            I.max_theta = most;
            if (I.trace) fprintf(stderr, "PSTRACE split FP32 step: homo %.9g lumo %.9g max_theta %.4g\n", homo, lumo, most);
        }
        if (!(lumo - homo > std::max(30.0 * kT, 1.0e-3)) || !(most < 0.1f)) { result = Rejected; return; }
        I.lap(k, "G_ov, angles");
        I.rotate(k, k.th, Y);
        I.add(k, C, Y, mm * no);
        I.lap(k, "rotation");
        // After a small rotation of an orthonormal set C_o^T S C_o = 1 + theta^T theta: norms only or the series from the angles, no product with S;
        // limits as in normaliseOccF (xtb_gpu_context.cu)
        if (I.orth && most < 3.0e-3f) {
            const float* th = k.th;
            std::vector<double> t(no);
            double* v = k.h.need(n);
            k.q.submit([&](sycl::handler& c) {
                c.parallel_for(sycl::nd_range<1>(no * 256, 256), [=](sycl::nd_item<1> it) {
                    const sz j = it.get_group(0);
                    double x = 0.0;
                    for (sz i = it.get_local_id(0); i < nv; i += 256) x += double(th[i + j * nv]) * th[i + j * nv];
                    const double y = sycl::reduce_over_group(it.get_group(), x, sycl::plus<double>());
                    if (it.get_local_id(0) == 0) v[j] = y;
                });
            });
            k.q.memcpy(t.data(), v, no * sizeof(double)).wait();
            double tmax = *std::max_element(t.begin(), t.end()), rest = I.orth_rest;
            I.fromFirst(k, &tmax, 1); I.fromFirst(k, &rest, 1);
            if (tmax < 3.0e-8 || rest + tmax < 1.0e-4 * last_dq) {
                k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) { C[i[1] + i[0] * mm] -= static_cast<float>(0.5 * v[i[0]]) * C[i[1] + i[0] * mm]; });
                I.single(k, [&] { I.orth_rest += tmax; });
                I.lap(k, "norms of the occupied orbitals");
                result = Done;
                return;
            }
            float *E = k.E.need(no * no), *Q = k.Goo.need(no * no);
            B::gemm(k.q, T, N, no, no, nv, 1.0f, th, nv, th, nv, 0.0f, E, no, CORR);
            if (I.series(k, E, Q)) {
                B::gemm(k.q, N, N, mm, no, no, -1.0f, C, mm, Q, no, 0.0f, Y, mm, CORR);
                I.add(k, C, Y, mm * no);
                I.lap(k, "occupied orbitals orthonormal, from the angles");
                result = Done;
                return;
            }
        }
        I.single(k, [&] { I.loadS(0); I.orth = true; I.orth_rest = 0.0; });
        I.product(k, k.Vs, k.dS, C, no, Y, FULL);
        const std::vector<double> dg = I.coldot(k, C, Y, no);
        float* E = k.E.need(no * no);
        I.gram(k, C, no, Y, no, E, FULL);
        double* d = k.h.need(n);
        k.q.memcpy(d, dg.data(), no * sizeof(double)).wait();
        k.q.parallel_for(sycl::range<1>(no), [=](sycl::id<1> i) { E[i[0] * (no + 1)] = static_cast<float>(d[i] - 1.0); });
        float* Q = k.Goo.need(no * no);
        if (I.series(k, E, Q)) {
            B::gemm(k.q, N, N, mm, no, no, -1.0f, C, mm, Q, no, 0.0f, Y, mm, CORR);
            I.add(k, C, Y, mm * no);
            I.lap(k, "occupied orbitals orthonormal");
        } else {
            I.orthonormaliseAll(k);
        }
        result = Done;
    });
    if (!ok) I.have = false;
    return ok ? static_cast<Result>(result.load()) : Failed;
}

XtbSplitOrbitals::Result XtbSplitOrbitals::stepFP64(const double* F, double kT, bool exact)
{
    Impl& I = *m;
    I.err.clear();
    I.fc = false;
    if (!I.gvv) return Rejected;
    std::atomic<int> result { Failed };
    const bool ok = I.run([&](Card& k) {
        const sz mm = k.m, n = I.n, no = I.no, nv = I.nv, oo = mm * no;
        k.Pa.free(); k.Pb.free();
        float *C = k.C, *Cv = C + oo, *B1 = k.B1.need(mm * std::max(no, nv)), *B2 = k.B2.need(oo);
        double *Co = k.Co.need(oo), *To = k.To.need(oo), *Xo = k.Xo.need(oo);
        if (!I.exact64) I.copy(k, Co, C, oo);
        // F C_o: diagonal in FP64, the rest from FP32 products over 1024 functions
        I.single(k, [&] { I.loadF(F); });
        const double *d = k.d, *dS = k.dS;
        const sz r0 = k.r0;
        k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) { const sz e = i[1] + i[0] * mm; To[e] = d[r0 + i[1]] * Co[e]; Xo[e] = dS[r0 + i[1]] * Co[e]; });
        if (!exact) I.product64(k, k.Vf, C, no, To, 1024, EXACT);
        if (!exact && I.exact64) {
            k.q.parallel_for(sycl::range<1>(oo), [=](sycl::id<1> e) { B2[e] = static_cast<float>(Co[e] - double(C[e])); });
            I.product64(k, k.Vf, B2, no, To, 1024, EXACT);
        }
        // S C_o = S_g C_g + S_g C_d + S_d C, S_g and C_g on grids (exact sums), see exactOverlapTimesC
        const auto grids = [&](const double* A, Buf<double>& h) {
            std::vector<double> v = I.coldot(k, A, A, no);
            for (double& x : v) x = grid_of(x);
            k.q.memcpy(h.need(no), v.data(), no * sizeof(double)).wait();
        };
        Buf<double> hc, hx;
        k.bind(hc); k.bind(hx);
        grids(Co, hc);
        const double* Hc = hc;
        const auto part = [&](const double* A, const double* h, float* out, bool rest, sz nc) {
            k.q.parallel_for(sycl::range<2>(nc, mm), [=](sycl::id<2> i) {
                const sz e = i[1] + i[0] * mm; const double x = h[i[0]], g = sycl::rint(A[e] / x) * x; out[e] = static_cast<float>(rest ? A[e] - g : g); });
        };
        part(Co, Hc, B1, false, no); part(Co, Hc, B2, true, no);
        if (exact) {
            I.loadFP64(k, &Card::Vf, [&] { I.loadFPart(F, 1); }, [&] { I.loadFPart(F, 2); });
            I.productFP64(k, k.Vd, B1, B2, no, To);
            I.single(k, [&] { I.loadF(F); });
        }
        I.setG(k, I.coldot(k, Co, To, no), 0);
        I.lap(k, "FP64: F C_o");
        if (exact) {
            I.loadFP64(k, &Card::Vs, [&] { I.loadS(1); }, [&] { I.loadS(2); });
            I.productFP64(k, k.Vd, B1, B2, no, Xo);
        } else {
            I.single(k, [&] { I.loadS(1); });
            I.product64(k, k.Vs, B1, no, Xo, 0, EXACT);
            I.product64(k, k.Vs, B2, no, Xo, 0, FULL);
            I.single(k, [&] { I.loadS(2); });
            I.product64(k, k.Vs, C, no, Xo, 0, FULL);
        }
        I.lap(k, "FP64: S C_o");
        // E = C_o^T S C_o - 1 in the same way
        const std::vector<double> norm = I.coldot(k, Co, Xo, no);
        grids(Xo, hx);
        const double* Hx = hx;
        float* E = k.E.need(no * no);
        {
            const sz nb = 512;
            float *x = k.small.need(std::max(sz(BLOCK) * W, 2 * mm * nb + no * nb)), *xd = x + mm * nb, *t = xd + mm * nb;
            double* D = k.D.need(no * nb);
            for (sz j = 0; j < no; j += nb) {
                const sz w = std::min(nb, no - j), rows = j + w, len = rows * w;
                if (exact) oneapi::mkl::blas::column_major::gemm(k.q, T, N, rows, w, mm, 1.0, Co, mm, Xo + j * mm, mm, 0.0, D, rows);
                else {
                    part(Xo + j * mm, Hx + j, x, false, w); part(Xo + j * mm, Hx + j, xd, true, w);
                    k.q.memset(D, 0, len * sizeof(double));
                    const float* left[3] = { B1, B2, C };
                    for (int s = 0; s < 3; ++s) {
                        B::gemm(k.q, T, N, rows, w, mm, 1.0f, left[s], mm, s == 2 ? xd : x, mm, 0.0f, t, rows, s == 0 ? EXACT : FULL);
                        I.add(k, D, t, len);
                    }
                }
                I.sum(k, D, len);
                k.q.parallel_for(sycl::range<2>(w, rows), [=](sycl::id<2> i) {
                    const float v = static_cast<float>(D[i[1] + i[0] * rows]);
                    if (i[1] <= j + i[0]) { E[i[1] + (j + i[0]) * no] = v; E[(j + i[0]) + i[1] * no] = v; } }).wait();
            }
            double* nd = k.h.need(n);
            k.q.memcpy(nd, norm.data(), no * sizeof(double)).wait();
            k.q.parallel_for(sycl::range<1>(no), [=](sycl::id<1> i) { E[i[0] * (no + 1)] = static_cast<float>(nd[i] - 1.0); });
        }
        I.lap(k, "FP64: C_o^T S C_o");
        // residual R = F C_o - S C_o g, angles
        const double* gd = k.g;
        if (exact) {   // R = F C_o - S C_o G_oo: the part G_oo - g along S C_o is large, and C_v^T S C_o = 0 holds to FP32 rounding only
            double *M = k.D.need(no * std::max<sz>(no, 512)), *R = k.Xd.need(oo);
            oneapi::mkl::blas::column_major::gemm(k.q, T, N, no, no, mm, 1.0, Co, mm, To, mm, 0.0, M, no);
            I.sum(k, M, no * no);
            I.copy(k, R, To, oo);
            oneapi::mkl::blas::column_major::gemm(k.q, N, N, mm, no, no, -1.0, Xo, mm, M, no, 1.0, R, mm);
            I.copy(k, B1, R, oo);
        } else
            k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) { const sz e = i[1] + i[0] * mm; B1[e] = static_cast<float>(To[e] - Xo[e] * gd[i[0]]); });
        I.gram(k, Cv, nv, B1, no, k.th.need(nv * no), FULL);
        k.Xo.free();
        const float most = I.angles(k, k.th);
        if (k.id == 0) {
            I.max_theta = most;
            if (I.trace) fprintf(stderr, "PSTRACE split FP64 step: max_theta %.4g\n", most);
        }
        if (!(most < 1.0e-3f)) { k.To.free(); result = Rejected; return; }
        I.copy(k, B1, To, oo);
        I.gram(k, C, no, B1, no, k.Goo.need(no * no), FULL);
        const double homo = I.homoOf(k, k.Goo), lumo = I.lumoOf(k);
        if (k.id == 0 && I.trace) fprintf(stderr, "PSTRACE split eigenvalues: homo %.9g lumo %.9g\n", homo, lumo);
        if (!(lumo - homo > std::max(30.0 * kT, 1.0e-3))) { k.To.free(); result = Rejected; return; }
        I.lap(k, "FP64: G_oo, HOMO and LUMO");
        I.coupledAngles(k);
        // rotation; F C_o follows
        const float* th = k.th;
        I.rotate(k, th, B1);
        I.add(k, Co, B1, oo);
        I.product(k, k.Vf, k.d, B1, no, B2, FULL);
        I.add(k, To, B2, oo);
        B::gemm(k.q, T, N, no, no, nv, 1.0f, th, nv, th, nv, 1.0f, E, no, CORR);
        I.lap(k, "FP64: rotation");
        float* Q = k.Goo;
        if (!I.series(k, E, Q)) throw std::runtime_error("occupied orbitals too far from orthonormal in the FP64 step");
        I.copy(k, C, Co, oo);
        B::gemm(k.q, N, N, mm, no, no, -1.0f, C, mm, Q, no, 0.0f, B1, mm, CORR);
        I.add(k, Co, B1, oo);
        I.copy(k, B2, To, oo);
        B::gemm(k.q, N, N, mm, no, no, -1.0f, B2, mm, Q, no, 0.0f, B1, mm, CORR);
        I.add(k, To, B1, oo);
        I.copy(k, C, Co, oo);
        I.setG(k, { homo, lumo }, no - 1);
        I.lap(k, "FP64: orthonormal");
        result = Done;
    });
    if (!ok) I.have = false;
    if (ok && result == Done) I.exact64 = I.fc = true;
    if (ok && result == Rejected) for (auto& k : I.K) k->Xo.free();
    return ok ? static_cast<Result>(result.load()) : Failed;
}

/// Packed blocks of the cards to the stored entries on the first card: out[e] = out[perm[e]] = f(e, value).
template <class Impl, class Value, class Fn>
static void collect(Impl& I, Card& k, Value value, double* out, Fn f)
{
    const sz len = k.dstP.n;
    const int* dst = k.dstP;
    float* t = k.B2.need(len);
    k.q.parallel_for(sycl::range<1>(len), [=](sycl::id<1> e) { t[e] = value(dst[e]); }).wait();
    I.meet(k);
    if (k.id == 0) {
        for (int j = 0; j < I.np; ++j) {
            const sz lj = I.K[j]->dstP.n;
            const int *src = *I.srcP[j], *perm = I.perm;
            const float* in = I.K[j]->B2;
            if (j > 0) {
                float* s = I.stage.need(lj);
                for (sz o = 0; o < lj; o += PIECE) {
                    const sz l = std::min(PIECE, lj - o);
                    I.K[j]->q.memcpy(k.HR, in + o, 4 * l).wait();
                    k.q.memcpy(s + o, k.HR, 4 * l).wait();
                }
                in = s;
            }
            k.q.parallel_for(sycl::range<1>(lj), [=](sycl::id<1> t) { const int e = src[t]; const double v = f(e, in[t]); out[e] = v; out[perm[e]] = v; }).wait();
        }
    }
    I.meet(k);
}

bool XtbSplitOrbitals::density(double* P, bool fp32, bool exact)
{
    Impl& I = *m;
    I.err.clear();
    return I.run([&](Card& k) {
        const sz mm = k.m, n = I.n, no = I.no, oo = mm * no;
        const float* C = k.C;
        const auto outer = [&](float* out, sz shift, Mode mode) {
            return [&, out, shift, mode](const float* X, sz j, sz w) {   // P += A B^T (+ B A^T), B = columns shift w ..
                for (const Span& s : k.P) {
                    float* p = out + s.off;
                    B::gemm(k.q, N, T, s.h, s.b - s.a, w, 1.0f, X + s.r, n, X + s.a + shift * w * n, n, j ? 1.0f : 0.0f, p, s.h, mode);
                    if (shift) B::gemm(k.q, N, T, s.h, s.b - s.a, w, 1.0f, X + s.r + shift * w * n, n, X + s.a, n, 1.0f, p, s.h, mode);
                }
            };
        };
        float* Pa = k.Pa.need(k.nP);
        if (fp32) {
            I.pieces(k, { C }, no, outer(Pa, 0, FULL));
            collect(I, k, [=](int e) { return Pa[e]; }, P, [=](int, float v) { return 2.0 * v; });
        } else {   // 2 G G^T + D S^T + S D^T, G = C on a grid per row, D = C - G, S = C + G, see densitySplit
            float *B1 = k.B1.need(mm * std::max(no, I.nv)), *B2 = k.B2.need(oo);
            const double* Co = k.Co;
            const bool e64 = I.exact64;
            Buf<double> rows;
            k.bind(rows);
            double *Q = rows.need(2 * mm), *H = Q + mm;
            k.q.parallel_for(sycl::range<1>(mm), [=](sycl::id<1> i) {
                double q = 0.0;
                for (sz c = 0; c < no; ++c) { const double x = e64 ? Co[i + c * mm] : double(C[i + c * mm]); q += x * x; }
                Q[i] = q; H[i] = grid_of(q); });
            if (exact) {   // C C^T in FP64
                k.q.parallel_for(sycl::range<1>(oo), [=](sycl::id<1> e) { const double x = e64 ? Co[e] : double(C[e]); B1[e] = static_cast<float>(x); B2[e] = static_cast<float>(x - B1[e]); });
                double *D = k.Vd.need(std::max(k.nP, k.nF)), *X = k.Xd.need(n * (W / 2));
                I.pieces(k, { B1, B2 }, no, [&](const float* Xf, sz j, sz w) {
                    k.q.parallel_for(sycl::range<1>(n * w), [=](sycl::id<1> e) { X[e] = double(Xf[e]) + Xf[e + n * w]; });
                    for (const Span& s : k.P)
                        oneapi::mkl::blas::column_major::gemm(k.q, N, T, s.h, s.b - s.a, w, 1.0, X + s.r, n, X + s.a, n, j ? 1.0 : 0.0, D + s.off, s.h);
                });
                collect(I, k, [=](int e) { return static_cast<float>(D[e]); }, P, [=](int, float v) { return 2.0 * v; });
                collect(I, k, [=](int e) { return static_cast<float>(D[e] - static_cast<float>(D[e])); }, P, [=](int e, float v) { return P[e] + 2.0 * v; });
                I.lap(k, "density, FP64 products");
                return;
            }
            const auto split = [&](bool rest) {
                k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) {
                    const sz e = i[1] + i[0] * mm; const double x = e64 ? Co[e] : double(C[e]), h = H[i[1]], g = sycl::rint(x / h) * h;
                    B1[e] = static_cast<float>(rest ? x - g : g); if (rest) B2[e] = static_cast<float>(x + g); });
            };
            split(false);
            I.pieces(k, { B1 }, no, outer(Pa, 0, EXACT));
            float* Pb = k.Pb.need(k.nP);
            split(true);
            I.pieces(k, { B1, B2 }, no, outer(Pb, 1, FULL));
            collect(I, k, [=](int e) { return Pa[e]; }, P, [=](int, float v) { return 2.0 * v; });
            collect(I, k, [=](int e) { return Pb[e]; }, P, [=](int e, float v) { return P[e] + v; });
            // the diagonal in FP64
            std::vector<double> q(mm);
            k.q.memcpy(q.data(), Q, mm * sizeof(double)).wait();
            I.single(k, [&] { I.shared.assign(n, 0.0); });
            std::copy(q.begin(), q.end(), I.shared.begin() + k.r0);
            I.single(k, [&] {
                double* s = I.stageD.need(n);
                const int* de = I.diag;
                k.q.memcpy(s, I.shared.data(), n * sizeof(double)).wait();
                k.q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> p) { P[de[p]] = 2.0 * s[p]; }).wait();
            });
            k.Pb.free();
        }
        I.lap(k, fp32 ? "density, FP32" : "density");
    });
}

bool XtbSplitOrbitals::haveFockTimesC() const { return m->fc; }

bool XtbSplitOrbitals::weightedDensity(const double* dF, bool whole, const double* P, double* Wsp, bool exact)
{
    Impl& I = *m;
    I.err.clear();
    if (!I.fc && !whole) { I.err = "no F C_o of an FP64 step"; return false; }
    if (whole && !dF) { I.err = "no Fock matrix"; return false; }
    I.fc = false;
    return I.run([&](Card& k) {
        const sz mm = k.m, n = I.n, no = I.no, oo = mm * no;
        float *C = k.C, *Tf = k.B1.need(mm * std::max(no, I.nv)), *A = k.B2.need(oo);
        double *Co = k.Co.need(oo), *To = k.To.need(oo);
        if (!I.exact64) I.copy(k, Co, C, oo);
        if (whole) {
            I.single(k, [&] { I.loadF(dF); });
            const double* d = k.d;
            const sz r0 = k.r0;
            k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) { const sz e = i[1] + i[0] * mm; To[e] = d[r0 + i[1]] * Co[e]; });
            I.product64(k, k.Vf, C, no, To, 1024, EXACT);
        } else if (dF) {
            I.single(k, [&] { I.loadF(dF); });
            I.product(k, k.Vf, k.d, C, no, A, FULL);
            I.add(k, To, A, oo);
        }
        const std::vector<double> e = I.coldot(k, Co, To, no);
        if (exact) {   // W = C (2 G) C^T, products in FP64
            double *Gd = k.D.need(no * std::max<sz>(no, 512)), *Aw = k.Xo.need(oo), *D = k.Vd.need(std::max(k.nP, k.nF)), *X = k.Xd.need(n * W);
            oneapi::mkl::blas::column_major::gemm(k.q, T, N, no, no, mm, 1.0, Co, mm, To, mm, 0.0, Gd, no);
            I.sum(k, Gd, no * no);
            oneapi::mkl::blas::column_major::gemm(k.q, N, N, mm, no, no, 2.0, Co, mm, Gd, no, 0.0, Aw, mm);
            const auto send = [&](const double* from) {   // as two FP32 parts
                k.q.parallel_for(sycl::range<1>(oo), [=](sycl::id<1> e) { Tf[e] = static_cast<float>(from[e]); A[e] = static_cast<float>(from[e] - Tf[e]); });
            };
            const sz step = W / 2;
            for (sz j = 0; j < no; j += step) {
                const sz w = std::min(step, no - j);
                for (int part = 0; part < 2; ++part) {
                    send(part ? Aw : Co);
                    I.pieces(k, { Tf + j * mm, A + j * mm }, w, [&](const float* Xf, sz, sz) {
                        double* to = X + part * n * w;
                        k.q.parallel_for(sycl::range<1>(n * w), [=](sycl::id<1> e) { to[e] = double(Xf[e]) + Xf[e + n * w]; }); });
                }
                for (const Span& t : k.P)
                    oneapi::mkl::blas::column_major::gemm(k.q, N, T, t.h, t.b - t.a, w, 1.0, X + t.r, n, X + n * w + t.a, n, j ? 1.0 : 0.0, D + t.off, t.h);
            }
            collect(I, k, [=](int x) { return static_cast<float>(D[x]); }, Wsp, [=](int, float v) { return double(v); });
            collect(I, k, [=](int x) { return static_cast<float>(D[x] - static_cast<float>(D[x])); }, Wsp, [=](int x, float v) { return Wsp[x] + v; });
            I.lap(k, "energy-weighted density, FP64 products");
            for (auto* b : { &k.Goo, &k.E, &k.th, &k.Pa, &k.B1, &k.B2 }) b->free();
            for (auto* b : { &k.Co, &k.To, &k.Xo, &k.Vd, &k.Xd, &k.D }) b->free();
            return;
        }
        double s = 0.0;
        for (double x : e) s += 2.0 * x / no;
        I.copy(k, Tf, To, oo);
        k.To.free();
        float* G = k.Goo.need(no * no);
        I.gram(k, C, no, Tf, no, G, FULL);
        double* ed = k.h.need(n);
        k.q.memcpy(ed, e.data(), no * sizeof(double)).wait();
        // O = G + G^T - s, W = C O C^T + s/2 P
        float* O = k.E.need(no * no);
        k.q.parallel_for(sycl::range<2>(no, no), [=](sycl::id<2> i) {
            O[i[1] + i[0] * no] = i[0] == i[1] ? 0.0f : G[i[1] + i[0] * no] + G[i[0] + i[1] * no]; });
        B::gemm(k.q, N, N, mm, no, no, 1.0f, C, mm, O, no, 0.0f, A, mm, FULL);
        k.q.parallel_for(sycl::range<2>(no, mm), [=](sycl::id<2> i) { const sz x = i[1] + i[0] * mm; A[x] += static_cast<float>((2.0 * ed[i[0]] - s) * Co[x]); });
        float* Pa = k.Pa.need(k.nP);
        I.pieces(k, { C, A }, no, [&](const float* X, sz j, sz w) {
            for (const Span& t : k.P) B::gemm(k.q, N, T, t.h, t.b - t.a, w, 1.0f, X + t.r, n, X + t.a + w * n, n, j ? 1.0f : 0.0f, Pa + t.off, t.h, FULL); });
        const double c = 0.5 * s;
        collect(I, k, [=](int x) { return Pa[x]; }, Wsp, [=](int x, float v) { return v + c * P[x]; });
        I.lap(k, "energy-weighted density");
        for (auto* b : { &k.Goo, &k.E, &k.th, &k.Pa, &k.B1, &k.B2 }) b->free();
        k.Co.free();
    }) && ((I.exact64 = false), true);
}

}   // namespace curcuma::xtb::gpu
