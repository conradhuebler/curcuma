// One FP32 SCF step (F C_o, G_ov, angles, rotation, density) with the orbitals split by rows over 1 or 2 cards. Claude Generated (Dec 2026)
// Usage: dist_rotation n cards p<n> [repeats] [dump]; p<n> from dist_pattern.py. Results: docs/SQM_DISTRIBUTED_2026-12.md
// icpx -fsycl -O2 -std=c++20 -fp-model=precise -DMKL_ILP64 -I$MKLROOT/include dist_rotation.cpp -o dist_rotation \
//   -L$MKLROOT/lib -lmkl_sycl_blas -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -qopenmp
#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#include <cstdio>
#include <chrono>
#include <vector>
#include <thread>
#include <future>
#include <barrier>
#include <cmath>
#include <string>
#include <algorithm>
namespace B = oneapi::mkl::blas::column_major; using oneapi::mkl::transpose; using cm = oneapi::mkl::blas::compute_mode; using Q = sycl::queue; using sz = size_t;
constexpr auto NT = transpose::N, TR = transpose::T;
const cm m3 = cm::float_to_bf16x3 | cm::prefer_alternate, m2 = cm::float_to_bf16x2 | cm::prefer_alternate;
constexpr sz W = 4096, PIECE = 16u << 20;   // columns per piece, floats per exchange piece
struct Span { sz r, h, a, b; };
double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// deterministic values from the global index, so that both layouts hold the same matrix
inline float rnd(sz i, sz j) { unsigned v = unsigned(i) * 2654435761u ^ unsigned(j) * 40503u * 65537u; v ^= v >> 15; v *= 2246822519u; v ^= v >> 13; v *= 3266489917u; v ^= v >> 16; return float(v) * 2.3283e-10f - 0.5f; }
struct Card {
    Q q, q2; sz r0, r1, used = 0; std::vector<std::pair<sz, sz>> give, take;   // rows for / from the other card
    std::vector<Span> F, P; std::vector<sz> Fo, Po;
    float *C, *T, *G, *Fp, *Pp, *X, *X2, *H, *S; double t[6] = {};
    template <class T_> T_* dev(sz k) { used += k * sizeof(T_); T_* p = sycl::malloc_device<T_>(k, q); if (!p) { printf("no memory\n"); exit(2); } return p; }
};
int main(int c, char** v)
{
    const sz n = atol(v[1]), no = n * 2 / 3, nv = n - no; const int np = atoi(v[2]), reps = c > 4 ? atoi(v[4]) : 3;
    std::vector<Span> L; { FILE* f = fopen(v[3], "r"); Span s; while (fscanf(f, "%zu %zu %zu %zu", &s.r, &s.h, &s.a, &s.b) == 4) L.push_back(s); fclose(f); }
    auto D = sycl::device::get_devices(sycl::info::device_type::gpu); if ((int)D.size() < np) return 1;
    // border of the rows at a block of 512 with half of the products
    sz half = n; if (np == 2) { double all = 0, s = 0; for (auto& x : L) all += x.b - x.a; for (auto& x : L) { if (s >= all / 2) { half = x.r; break; } s += x.b - x.a; } }
    std::vector<Card> K; float* host[2] = {};
    for (int i = 0; i < np; ++i) { sycl::context x(D[i]); K.push_back({ Q(x, D[i], sycl::property::queue::in_order()), Q(x, D[i], sycl::property::queue::in_order()), i ? half : 0, i ? n : half }); }
    for (int i = 0; i < np; ++i) {
        Card& k = K[i]; sz fo = 0, po = 0;
        for (auto& s : L) {
            const bool mine = s.r >= k.r0 && s.r < k.r1;
            if (mine) { k.F.push_back(s); k.Fo.push_back(fo); fo += s.h * (s.b - s.a); }
            // density: each pair of blocks once. Inside a half the lower triangle, across the border even row blocks of card 0 there, odd ones on card 1
            const sz g = s.r / 512; const bool low = s.r < half;
            if (np == 1 || !low) { if (mine) { Span t = s; t.b = std::min(s.b, s.r + s.h); t.a = np == 2 ? std::max(s.a, half) : s.a; if (t.a < t.b) { k.P.push_back(t); k.Po.push_back(po); po += t.h * (t.b - t.a); } } }
            else {
                if (i == 0) { Span t = s; t.b = std::min(s.b, s.r + s.h); if (t.a < t.b) { k.P.push_back(t); k.Po.push_back(po); po += t.h * (t.b - t.a); } }
                if ((g & 1) == (sz)i) { Span t = s; t.a = std::max(s.a, half); if (t.a < t.b) { k.P.push_back(t); k.Po.push_back(po); po += t.h * (t.b - t.a); } }
            }
        }
        std::vector<char> need(n, 0); auto mark = [&](sz a, sz b) { for (sz x = a; x < b; ++x) if (x < k.r0 || x >= k.r1) need[x] = 1; };
        for (auto& s : k.F) mark(s.a, s.b); for (auto& s : k.P) { mark(s.a, s.b); mark(s.r, s.r + s.h); }
        for (sz x = 0; x < n;) { if (!need[x]) { ++x; continue; } sz y = x; while (y < n && need[y]) ++y; k.take.push_back({ x, y }); x = y; }
        const sz m = k.r1 - k.r0;
        k.C = k.dev<float>(m * n); k.T = k.dev<float>(m * std::max(no, nv)); k.G = k.dev<float>(nv * no); k.X = k.dev<float>(n * W); k.X2 = k.dev<float>(n * W); k.S = k.dev<float>(std::max(PIECE, n * W));
        k.Fp = k.dev<float>(fo); k.Pp = k.dev<float>(po);
        host[i] = sycl::malloc_host<float>(PIECE + n * W, k.q); k.H = host[i];
        const sz r0 = k.r0; float* C = k.C; k.q.parallel_for(sycl::range<2>(n, m), [=](sycl::id<2> d) { C[d[1] + d[0] * m] = rnd(d[1] + r0, d[0]) * 0.01f; });
        for (sz x = 0; x < k.F.size(); ++x) { const Span s = k.F[x]; float* P = k.Fp + k.Fo[x]; k.q.parallel_for(sycl::range<2>(s.b - s.a, s.h), [=](sycl::id<2> d) { const sz i = s.r + d[1], j = s.a + d[0]; P[d[1] + d[0] * s.h] = rnd(std::min(i, j), std::max(i, j)); }); }
        k.q.wait();
    }
    if (np == 2) { K[0].give = K[1].take; K[1].give = K[0].take; }
    std::barrier sync(np);
    std::vector<float> dump[2]; double stepms = 0;
    auto work = [&](int i) {
        Card& k = K[i]; Q& q = k.q; const sz m = k.r1 - k.r0, r0 = k.r0; double t0;
        sz ng = 0, nt = 0; for (auto& r : k.give) ng += r.second - r.first; for (auto& r : k.take) nt += r.second - r.first;
        auto lap = [&](int j) { q.wait(); const double x = now(); k.t[j] += x - t0; t0 = x; };
        // X (n x w, global rows) = the columns j .. j + w of C: own rows, and the rows of the other card this one needs
        auto gather = [&, m, r0](sz j, sz w, float* X) {
            Q& q = k.q2; float *C = k.C + j * m, *S = k.S;
            q.parallel_for(sycl::range<2>(w, m), [=](sycl::id<2> d) { X[d[1] + r0 + d[0] * n] = C[d[1] + d[0] * m]; });
            if (np == 1) { q.wait(); return; }
            sz o = 0; for (auto& r : k.give) { const sz a = r.first - r0, h = r.second - r.first, oo = o, g = ng; q.parallel_for(sycl::range<2>(w, h), [=](sycl::id<2> d) { S[oo + d[1] + d[0] * g] = C[a + d[1] + d[0] * m]; }); o += h; }
            if (ng) q.memcpy(k.H, S, 4 * ng * w); q.wait(); sync.arrive_and_wait();
            if (nt) q.memcpy(S, host[1 - i], 4 * nt * w);
            o = 0; for (auto& r : k.take) { const sz a = r.first, h = r.second - r.first, oo = o, g = nt; q.parallel_for(sycl::range<2>(w, h), [=](sycl::id<2> d) { X[a + d[1] + d[0] * n] = S[oo + d[1] + d[0] * g]; }); o += h; }
            q.wait(); sync.arrive_and_wait();
        };
        std::future<void> next;
        for (int rep = 0; rep <= reps; ++rep) {
            if (rep == 1) { q.wait(); sync.arrive_and_wait(); for (double& x : k.t) x = 0; if (i == 0) stepms = now(); }
            t0 = now();
            next = std::async(std::launch::async, gather, sz(0), std::min(W, no), k.X);
            for (sz j = 0; j < no; j += W) {                                  // T = F C_o
                const sz w = std::min(W, no - j); float* X = (j / W) & 1 ? k.X2 : k.X; next.get(); q.wait(); if (j + W < no) next = std::async(std::launch::async, gather, j + W, std::min(W, no - j - W), X == k.X ? k.X2 : k.X); long last = -1;
                for (sz x = 0; x < k.F.size(); ++x) { const Span& s = k.F[x]; B::gemm(q, NT, NT, s.h, w, s.b - s.a, 1.f, k.Fp + k.Fo[x], s.h, X + s.a, n, (long)s.r == last ? 1.f : 0.f, k.T + s.r - r0 + j * m, m, m3); last = s.r; }
            }
            lap(0);
            B::gemm(q, TR, NT, nv, no, m, 1.f, k.C + no * m, m, k.T, m, 0.f, k.G, nv, m3); lap(1);
            if (np == 2) for (sz o = 0; o < nv * no; o += PIECE) {              // sum over the cards
                const sz l = std::min(PIECE, nv * no - o); float *G = k.G + o, *S = k.S;
                q.memcpy(k.H, G, 4 * l).wait(); sync.arrive_and_wait(); q.memcpy(S, host[1 - i], 4 * l); q.parallel_for(sycl::range<1>(l), [=](sycl::id<1> e) { G[e] += S[e]; }).wait(); sync.arrive_and_wait();
            }
            lap(2);
            { float *G = k.G, *C = k.C, *T = k.T; q.parallel_for(sycl::range<1>(nv * no), [=](sycl::id<1> e) { G[e] *= 1e-3f / (0.5f + float(e[0] % nv) / nv); });
              q.memcpy(T, C + no * m, 4 * m * nv);
              B::gemm(q, NT, TR, m, nv, no, -1.f, C, m, G, nv, 1.f, C + no * m, m, m2); B::gemm(q, NT, NT, m, no, nv, 1.f, T, m, G, nv, 1.f, C, m, m2); } lap(3);
            next = std::async(std::launch::async, gather, sz(0), std::min(W, no), k.X);
            for (sz j = 0; j < no; j += W) {                                  // P = 2 C_o C_o^T on the pattern
                const sz w = std::min(W, no - j); float* X = (j / W) & 1 ? k.X2 : k.X; next.get(); q.wait(); if (j + W < no) next = std::async(std::launch::async, gather, j + W, std::min(W, no - j - W), X == k.X ? k.X2 : k.X);
                for (sz x = 0; x < k.P.size(); ++x) { const Span& s = k.P[x]; B::gemm(q, NT, TR, s.h, s.b - s.a, w, 2.f, X + s.r, n, X + s.a, n, j ? 1.f : 0.f, k.Pp + k.Po[x], s.h, m3); }
            }
            lap(4);
        }
        q.wait(); sync.arrive_and_wait(); if (i == 0) stepms = (now() - stepms) / reps;
        if (c > 5) { dump[i].resize(m * n); q.memcpy(dump[i].data(), k.C, 4 * m * n).wait(); }
    };
    std::vector<std::thread> th; for (int i = 1; i < np; ++i) th.emplace_back(work, i); work(0); for (auto& x : th) x.join();
    printf("n %zu, %d card(s): step %7.1f ms", n, np, stepms);
    for (auto& k : K) { sz nt = 0; for (auto& r : k.take) nt += r.second - r.first;
        printf("\n   rows %zu, from the other %zu, memory %.2f GB | F C %.0f  G_ov %.0f  sum %.0f  rotation %.0f  density %.0f", k.r1 - k.r0, nt, k.used / 1e9, k.t[0] / reps, k.t[1] / reps, k.t[2] / reps, k.t[3] / reps, k.t[4] / reps); }
    puts("");
    double ps = 0; for (auto& k : K) { sz len = k.Po.back() + k.P.back().h * (k.P.back().b - k.P.back().a); double* r = sycl::malloc_shared<double>(1, k.q); *r = 0; float* P = k.Pp;
        k.q.parallel_for(sycl::range<1>(len), sycl::reduction(r, sycl::plus<double>()), [=](sycl::id<1> e, auto& a) { a += double(P[e]) * P[e]; }).wait(); ps += *r; }
    printf("   sum of P^2 %.10g\n", ps);
    if (c > 5) { FILE* f = fopen(v[5], "wb"); for (sz j = 0; j < n; ++j) for (int i = 0; i < np; ++i) { const sz m = K[i].r1 - K[i].r0; fwrite(&dump[i][j * m], 4, m, f); } fclose(f);
        for (int i = 0; i < np; ++i) { FILE* g = fopen((std::string(v[5]) + ".P" + std::to_string(i)).c_str(), "wb"); Card& k = K[i];
            for (sz x = 0; x < k.P.size(); ++x) { const Span& s = k.P[x]; const sz len = s.h * (s.b - s.a); std::vector<float> t(len); k.q.memcpy(t.data(), k.Pp + k.Po[x], 4 * len).wait(); long h[4] = { (long)s.r, (long)s.h, (long)s.a, (long)s.b }; fwrite(h, 8, 4, g); fwrite(t.data(), 4, len, g); }
            fclose(g); } }
}
