/*
 * < Native GFN1/GFN2: density matrix from localised occupied orbitals, CPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026).
 */
#include "xtb_native.h"   // MklThreadScope
#include "xtb_local_density.h"
#include "xtb_local_device.h"
#include "tile_products.h"
#include "xtb_pieces.h"
#include "parameters/xtb_params_extra.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <memory>
#include <numeric>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace curcuma::xtb {
namespace {

using Mat = Eigen::MatrixXd;
using View = Eigen::Map<Eigen::MatrixXd>;
using CView = Eigen::Map<const Eigen::MatrixXd>;

/// Numbers below the smallest normal float count as zero in this thread while this object lives. The blocks far from an orbital hold such
/// numbers, and the processor takes about a hundred cycles for each of them: the FP32 kernel ran at a fifth of its rate. Claude Generated.
struct FlushSubnormals {
#ifdef CURCUMA_SIMD_X86
    const unsigned csr = _mm_getcsr();
    FlushSubnormals() { _mm_setcsr(csr | 0x8040); }   // FTZ and DAZ
    ~FlushSubnormals() { _mm_setcsr(csr); }
#endif
};

/// Which blocks of rows each block column has.
struct Pattern {
    int nb = 0;
    std::vector<std::vector<int>> rows;
    std::vector<int> at;   // nb x nb: place in rows, -1 = none
    std::vector<std::vector<std::pair<int, int>>> across;   // per row b: the columns k that have it, and its place in rows[k]
    void set(int n, std::vector<std::vector<int>> r)
    {
        nb = n; rows = std::move(r);
        at.assign(static_cast<std::size_t>(n) * n, -1);
        across.assign(n, {});
        for (int k = 0; k < n; ++k)
            for (std::size_t i = 0; i < rows[k].size(); ++i) {
                at[rows[k][i] + static_cast<std::size_t>(k) * n] = static_cast<int>(i);
                across[rows[k][i]].push_back({ k, static_cast<int>(i) });
            }
    }
    int find(int b, int k) const { return at[b + static_cast<std::size_t>(k) * nb]; }
};

/// Elements of one block column: own memory, or a part of the memory of another matrix that is not needed at the same time.
template <typename T> struct Column {
    std::unique_ptr<double[]> own;
    T* x = nullptr;
    std::size_t n = 0;
    void make(std::size_t count) { n = count; own.reset(new double[(count * sizeof(T) + 7) / 8 + 1]()); x = reinterpret_cast<T*>(own.get()); }
    template <typename U> void share(Column<U>& c, std::size_t count, std::size_t first) { own.reset(); n = count; x = reinterpret_cast<T*>(c.x) + first; }
    T* data() { return x; }
    const T* data() const { return x; }
    std::size_t size() const { return n; }
    T* begin() { return x; }
    T* end() { return x + n; }
    const T* begin() const { return x; }
    const T* end() const { return x + n; }
    void operator=(const Column& c) { std::copy(c.x, c.x + n, x); }
    Column() = default;
    Column(Column&&) = default;
};

/// Matrix in tiles (column-major), rows by the sizes nr and columns by nc of the blocks.
template <typename T> struct TilesT {
    using MatT = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
    using View = Eigen::Map<MatT>;
    using CView = Eigen::Map<const MatT>;
    const Pattern* p = nullptr;
    const std::vector<int>*nr = nullptr, *nc = nullptr;
    std::vector<std::vector<std::size_t>> off;
    std::vector<Column<T>> col;
    /// with: the elements lie in the memory of this matrix of doubles, behind `behind` other matrices of the same size, or
    /// in their own if they do not fit. That matrix must never be swapped with another one.
    void shape(const Pattern& pat, const std::vector<int>& r, const std::vector<int>& c, TilesT<double>* with = nullptr, int behind = 0)
    {
        p = &pat; nr = &r; nc = &c;
        off.assign(pat.nb, {}); col = std::vector<Column<T>>(pat.nb);
        for (int k = 0; k < pat.nb; ++k) {
            std::size_t n = 0;
            for (int b : pat.rows[k]) { off[k].push_back(n); n += static_cast<std::size_t>(r[b]) * c[k]; }
            if (with && (behind + 1) * n * sizeof(T) <= with->col[k].size() * sizeof(double)) col[k].share(with->col[k], n, behind * n);
            else col[k].make(n);
        }
    }
    void zero(int k) { std::fill(col[k].begin(), col[k].end(), T(0)); }
    View tile(int i, int k) { return View(col[k].data() + off[k][i], (*nr)[p->rows[k][i]], (*nc)[k]); }
    CView tile(int i, int k) const { return CView(col[k].data() + off[k][i], (*nr)[p->rows[k][i]], (*nc)[k]); }
    Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, 1>> flat(int k) { return { col[k].data(), static_cast<Eigen::Index>(col[k].size()) }; }
};

using Tiles = TilesT<double>;
using TilesF = TilesT<float>;

} // namespace

struct LocalDensity::Impl {
    static constexpr double kShift = 1.5;    // sigma: above the width of the occupied levels
    static constexpr double kFix = 3.0e-4;   // largest correction from which on the reference orbitals stay
    static constexpr double kMetric = 1.0e-2; // largest C^T S C - 1 that the inverse metric takes
    static constexpr double kDrop = 1.0e-9;  // blocks of F and S whose overlap is smaller are left out
    LocalDensityInput in;
    int nat = 0, n = 0, nb = 0;
    std::vector<int> block, inside;          // per atom: block and first function in it
    std::vector<int> nao, no;                // per block: functions, occupied orbitals
    std::vector<std::vector<int>> atoms;     // per block
    std::vector<Piece> pieces;
    std::vector<std::vector<int>> of;        // pieces per block
    Pattern near, wide, ints, guess, meet, oo;         // orbitals; S C and F C; F, S and P; orbitals of the pieces
    Tiles C, SC, FC, X, R, G, S, F, P;
    // The correction: residuals are made in double precision, the steps towards their solution in single precision
    TilesF Ff, Sf, Uf, Gf, SCf, Xf, SXf, Rf, Zf, Df, ADf, Bf;
    std::vector<std::vector<double>> level;  // per block: energies of Uf, the no[q] occupied ones first
    std::vector<Eigen::VectorXd> g;          // diagonal of G
    static constexpr int kSingleSteps = 25;  // SCF steps of a geometry after which the residual is made in FP64 in any case
    int steps = 0;
    bool have = false, released = false;
    bool charged = false;                    // formal charges, see planPieces()
    double homo = 0.0, lumo = 0.0, angle = 0.0;
    std::string err;
    std::shared_ptr<LocalCgDevice> device;
    std::uint64_t s_id = 0, u_id = 0;   // new with every S, and every set of piece orbitals: what the device keeps
    static std::uint64_t newId() { static std::atomic<std::uint64_t> n { 0 }; return ++n; }
    const bool device_check = std::getenv("CURCUMA_LOCAL_DEVICE_CHECK") != nullptr;
    const bool trace = std::getenv("CURCUMA_LOCAL_TRACE") != nullptr;
    std::chrono::steady_clock::time_point t0;

    void lap(const char* what)
    {
        if (!trace) return;
        const auto t = std::chrono::steady_clock::now();
        std::fprintf(stderr, "LOCAL %8.2f ms  %s\n", std::chrono::duration<double, std::milli>(t - t0).count(), what);
        t0 = t;
    }
    /// f(k) for all blocks; every tile is written by one task in a fixed order, so the result does not depend on the number of threads.
    template <class Fn> void each(int count, Fn&& f) const
    {
        std::atomic<bool> bad { false };
#pragma omp parallel num_threads(std::max(1, in.threads))
        {
            MklThreadScope one(1);
            const FlushSubnormals flush;
#pragma omp for schedule(dynamic, 1)
            for (int k = 0; k < count; ++k) { try { f(k); } catch (...) { bad = true; } }
        }
        if (bad) throw std::runtime_error("local density: no memory");
    }

    void makeBlocks()
    {
        // pieces, small ones together: halves along the longest side until a block has at most kMost functions
        constexpr int kMost = 110;
        const int np = static_cast<int>(pieces.size());
        std::vector<std::array<double, 3>> mid(np, { 0, 0, 0 });
        std::vector<int> size(np, 0);
        for (int k = 0; k < np; ++k) {
            int c = 0;
            for (std::size_t i = 0; i < pieces[k].atoms.size(); ++i)
                if (pieces[k].core[i]) { const int a = pieces[k].atoms[i]; ++c; size[k] += in.n_ao[a]; for (int x = 0; x < 3; ++x) mid[k][x] += in.xyz[3 * a + x]; }
            for (double& x : mid[k]) x /= std::max(1, c);
        }
        of.clear();
        std::vector<std::vector<int>> todo(1, std::vector<int>(np));
        std::iota(todo[0].begin(), todo[0].end(), 0);
        while (!todo.empty()) {
            std::vector<int> l = std::move(todo.back());
            todo.pop_back();
            int s = 0;
            for (int k : l) s += size[k];
            if (l.size() == 1 || s <= kMost) { of.push_back(l); continue; }
            int axis = 0; double most = -1.0;
            for (int x = 0; x < 3; ++x) {
                double lo = 1e30, hi = -1e30;
                for (int k : l) { lo = std::min(lo, mid[k][x]); hi = std::max(hi, mid[k][x]); }
                if (hi - lo > most) { most = hi - lo; axis = x; }
            }
            std::sort(l.begin(), l.end(), [&](int a, int b) { return mid[a][axis] != mid[b][axis] ? mid[a][axis] < mid[b][axis] : a < b; });
            // the cut that leaves whole blocks on the left
            const int parts = (s + kMost - 1) / kMost, left = parts / 2;
            std::size_t c = 0; int have_ = 0;
            while (c + 1 < l.size() && (c == 0 || have_ + size[l[c]] / 2 < static_cast<double>(s) * left / parts)) have_ += size[l[c++]];
            todo.emplace_back(l.begin(), l.begin() + c);
            todo.emplace_back(l.begin() + c, l.end());
        }
        nb = static_cast<int>(of.size());
        block.assign(nat, -1); inside.assign(nat, 0);
        nao.assign(nb, 0); no.assign(nb, 0);
        atoms.assign(nb, {});
        for (int q = 0; q < nb; ++q)
            for (int k : of[q]) {
                no[q] += pieces[k].nocc;
                for (std::size_t i = 0; i < pieces[k].atoms.size(); ++i)
                    if (pieces[k].core[i]) { const int a = pieces[k].atoms[i]; block[a] = q; inside[a] = nao[q]; nao[q] += in.n_ao[a]; atoms[q].push_back(a); }
            }
    }

    void makePatterns()
    {
        std::vector<std::array<double, 4>> ball(nb);
        for (int q = 0; q < nb; ++q) {
            double c[3] = {}, r = 0.0;
            for (int a : atoms[q]) for (int x = 0; x < 3; ++x) c[x] += in.xyz[3 * a + x] / atoms[q].size();
            for (int a : atoms[q]) { double d = 0.0; for (int x = 0; x < 3; ++x) d += std::pow(in.xyz[3 * a + x] - c[x], 2); r = std::max(r, std::sqrt(d)); }
            ball[q] = { c[0], c[1], c[2], r };
        }
        const double r1 = in.reach, r2 = in.reach + extra();
        std::vector<std::vector<int>> a(nb), b(nb);
        each(nb, [&](int k) {
            for (int q = 0; q < nb; ++q) {
                double d = 0.0;
                for (int x = 0; x < 3; ++x) d += std::pow(ball[q][x] - ball[k][x], 2);
                double lim = r2 + ball[q][3] + ball[k][3];
                if (d > lim * lim) continue;
                double best = 1e30;
                for (int i : atoms[q]) for (int j : atoms[k]) {
                    double e = 0.0;
                    for (int x = 0; x < 3; ++x) { const double v = in.xyz[3 * i + x] - in.xyz[3 * j + x]; e += v * v; }
                    best = std::min(best, e);
                }
                if (best <= r2 * r2) b[k].push_back(q);
                if (best <= r1 * r1) a[k].push_back(q);
            }
        });
        near.set(nb, std::move(a)); oo.set(nb, std::move(b));
        // Rows of F C_l and S C_l: those of every orbital k paired with l, so that the residual is the exact derivative of the energy that is
        // used, 2 Tr(Inv G) with the pairs oo. With fewer rows the steps never come to rest.
        const auto joined = [&](const Pattern& p) {
            std::vector<std::vector<int>> c(nb);
            each(nb, [&](int k) {
                std::vector<char> on(nb, 0);
                for (int r : p.rows[k]) for (int l : near.rows[r]) on[l] = 1;
                for (int l = 0; l < nb; ++l) if (on[l]) c[k].push_back(l);
            });
            return c;
        };
        wide.set(nb, joined(oo)); meet.set(nb, joined(near));
    }
    /// Orbital pairs beyond the reach. Around ions they count: Mg2+ in water -220 uEh and 1.6e-4 Eh/Bohr without them, 25 and 2.3e-5 with 2 Bohr;
    /// neutral molecules do not gain (docs/SQM_LOCAL_DENSITY_2026-12.md).
    double extra() const
    {
        static const char* c = std::getenv("CURCUMA_LOCAL_EXTRA");
        return c ? std::atof(c) : charged ? 2.0 : 0.0;
    }

    /// Blocks of atom pairs to tiles, both triangles.
    void gather(const Pairs& from, Tiles& to)
    {
        each(nb, [&](int k) { to.zero(k); });
        // the tile (block of iat, block of jat) and its transpose may belong to other tasks, but no element is written twice
        each(nat, [&](int j) {
            const int nj = in.n_ao[j], qj = block[j], oj = inside[j];
            from(j, [&](int i, double* x) {
                const int ni = in.n_ao[i], qi = block[i], oi = inside[i], t = ints.find(qi, qj);
                if (t < 0) return;
                View A = to.tile(t, qj), B = to.tile(ints.find(qj, qi), qi);
                for (int a = 0; a < ni; ++a) for (int b = 0; b < nj; ++b) { A(oi + a, oj + b) = x[a * nj + b]; B(oj + b, oi + a) = x[a * nj + b]; }
            });
        });
    }
    void scatter(const Tiles& from, const Pairs& to) const
    {
        each(nat, [&](int j) {
            const int nj = in.n_ao[j], qj = block[j], oj = inside[j];
            to(j, [&](int i, double* x) {
                const int ni = in.n_ao[i], qi = block[i], oi = inside[i];
                const bool up = qi <= qj;   // only this triangle is made
                const int t = up ? ints.find(qi, qj) : ints.find(qj, qi);
                if (t < 0) { std::fill_n(x, ni * nj, 0.0); return; }
                const CView A = from.tile(t, up ? qj : qi);
                for (int a = 0; a < ni; ++a) for (int b = 0; b < nj; ++b) x[a * nj + b] = up ? A(oi + a, oj + b) : A(oj + b, oi + a);
            });
        });
    }
    /// Y (+)= f A B or f A^T B on the tiles Y has. A task makes some block rows of Y: each tile of A is loaded once and multiplied with all
    /// tiles of B that meet it. By columns of Y the time goes into loading A again and again (Dec 28, 2026).
    template <typename T> void multiply(TilesT<T>& Y, const TilesT<T>& A, bool transposed, const TilesT<T>& B, double f, bool clear, bool upper = false,
        const Pattern* only = nullptr) const
    {
        const int group = transposed ? 4 : 1;
        each((nb + group - 1) / group, [&](int g) {
            const int first = g * group, last = std::min(nb, first + group);
            if (clear)
                for (int b = first; b < last; ++b) for (const auto& [k, i] : Y.p->across[b]) Y.tile(i, k).setZero();
            thread_local tiles::Packed<T> a[4];
            // the middle blocks of all rows of the group, ascending: { block, row, place in the column of A }
            std::vector<std::array<int, 3>> work;
            for (int b = first; b < last; ++b)
                if (transposed) for (std::size_t i = 0; i < A.p->rows[b].size(); ++i) { if (!only || only->find(A.p->rows[b][i], b) >= 0) work.push_back({ A.p->rows[b][i], b, static_cast<int>(i) }); }
                else for (const auto& [c, i] : A.p->across[b]) if (!only || only->find(b, c) >= 0) work.push_back({ c, b, i });
            std::sort(work.begin(), work.end());
            for (std::size_t w = 0, e = 0; w < work.size(); w = e) {
                const int c = work[w][0];
                for (e = w; e < work.size() && work[e][0] == c; ++e) {
                    const auto t = transposed ? A.tile(work[e][2], work[e][1]) : A.tile(work[e][2], c);
                    a[e - w].set(t.data(), static_cast<int>(transposed ? t.cols() : t.rows()), static_cast<int>(transposed ? t.rows() : t.cols()), transposed);
                }
                for (const auto& [k, i] : B.p->across[c]) {
                    const auto t = B.tile(i, k);
                    for (std::size_t v = w; v < e; ++v) {
                        const int b = work[v][1], to = upper && b > k ? -1 : Y.p->find(b, k);
                        if (to >= 0) tiles::multiply(a[v - w], t.data(), static_cast<int>(t.cols()), static_cast<T>(f), Y.tile(to, k).data());
                    }
                }
            }
        });
    }
    /// Y = M V, on the rows Y has
    template <typename T> void product(const TilesT<T>& M, const TilesT<T>& V, TilesT<T>& Y) const { multiply(Y, M, false, V, 1.0, true); }
    /// H(l, k) = A_l^T B_k; symmetric: only l <= k is computed
    template <typename T> void gram(const TilesT<T>& A, const TilesT<T>& B, TilesT<T>& H, bool symmetric) const
    {
        multiply(H, A, true, B, 1.0, true, symmetric);
        if (symmetric)
            each(nb, [&](int k) {
                for (std::size_t i = 0; i < H.p->rows[k].size(); ++i)
                    if (const int l = H.p->rows[k][i]; l > k) H.tile(i, k) = H.tile(H.p->find(k, l), l).transpose();
                    else if (l == k) { auto h = H.tile(i, k); const typename TilesT<T>::MatT t = T(0.5) * (h + h.transpose()); h = t; }
            });
    }
    double dot(TilesF& a, TilesF& b) const
    {
        std::vector<double> s(nb, 0.0);
        each(nb, [&](int k) { s[k] = a.flat(k).dot(b.flat(k)); });
        return std::accumulate(s.begin(), s.end(), 0.0);
    }
    /// Inv = (C^T S C)^-1 = 1 - E + E^2 - E^3. E is small, so V = Inv - 1 is made in FP32 (Ef, Vf, Wf) and added to 1 in FP64.
    void invert()
    {
        each(nb, [&](int k) { copy(E, Ef, k); Vf.flat(k) = -Ef.flat(k); });
        for (int it = 0; it < 2; ++it) {   // V <- -E (1 + V)
            each(nb, [&](int k) { Wf.flat(k) = -Ef.flat(k); });
            multiply(Wf, Ef, false, Vf, -1.0, false);
            std::swap(Wf.col, Vf.col);
        }
        each(nb, [&](int k) { Inv.flat(k) = Vf.flat(k).cast<double>(); Inv.tile(oo.find(k, k), k).diagonal().array() += 1.0; });
    }
    /// C <- C (C^T S C)^-1/2 by the series, only while E = C^T S C - 1 is above `limit`. Orbitals cut at the reach are not exactly orthonormal
    /// at the minimum of the energy: forcing them to be would undo a part of every correction. The metric is kept instead (Inv).
    /// S C of the reference (C, after the swap of rotate()) where the device has kept it and the host needs it. Claude Generated.
    void freshSC()
    {
        if (sc_stale) product(S, C, SC);
        sc_stale = false;
    }
    bool orthonormalise(double limit, bool have_x = false)
    {
        p_ok = false;
        Tiles& SC = fixed ? FC : this->SC;   // S C of the reference stays; FC is free here
        double before = 1e30;
        for (int it = 0; it < 20; ++it) {
            if (it == 0 && have_x) {   // C = reference + X: S C = its S C + S X, and FP32 is enough for the small part
                product(Sf, Xf, SXf);
                // SXf may lie in the upper half of FC = SC: going up, no element is overwritten before it is read
                each(nb, [&](int k) {
                    const double* a = this->SC.col[k].data();
                    const float* x = SXf.col[k].data();
                    double* y = SC.col[k].data();
                    for (std::size_t i = 0; i < SC.col[k].size(); ++i) { const double v = x[i]; y[i] = a[i] + v; }
                });
            } else product(S, C, SC);
            gram(C, SC, E, true);
            std::vector<double> big(nb, 0.0);
            each(nb, [&](int k) {
                E.tile(oo.find(k, k), k).diagonal().array() -= 1.0;
                big[k] = E.flat(k).size() ? E.flat(k).cwiseAbs().maxCoeff() : 0.0;
            });
            const double e = *std::max_element(big.begin(), big.end());
            if (trace) std::fprintf(stderr, "LOCAL               |C^T S C - 1| %.2e\n", e);
            if (e < limit) { invert(); return true; }
            if (!(e < 2.0) || (it > 2 && e > 0.7 * before)) return false;
            before = e;
            // 1 - E/2 + 3/8 E^2
            each(nb, [&](int k) { D_.zero(k); for (std::size_t i = 0; i < oo.rows[k].size(); ++i) D_.tile(i, k) = -0.5 * E.tile(i, k); });
            multiply(D_, E, false, E, 0.375, false);
            multiply(X, C, false, D_, 1.0, true);
            each(nb, [&](int k) { C.flat(k) += X.flat(k); });
        }
        return false;
    }
    Tiles B;            // occupied x occupied, all pairs with common rows
    Tiles Cr, Invr;
    // orthonormalisation on the device: its S C and C^T S C - 1 (state), and what of the host's copy is out of date
    std::uint64_t state_id = 0;   // 0: the device has no valid state
    bool ref_new = false;         // the reference was taken after the last call of the device
    bool sc_stale = false;        // SC is not that of the reference
    bool updated = false;         // the device has made the metric of this step, its largest element is emax
    bool p_ok = false;            // P is the density of the orbitals of the last step (its memory is that of FC)
    bool p_made = false;          // the device has made P of this step
    bool dev_p = false;           // the device has the density of the last step of the state state_id
    bool p_off = false;           // C of this step is not reference + X (orthonormalised on the host with a fixed reference)
    double emax = 0.0;
    TilesF X0;   // reference orbitals and the correction of the step before
    TilesF Ef, Vf, Wf;   // invert()
    bool fixed = false;
    double taken = 0.0, before = 1.0e30;   // largest correction when the reference was taken, and of the step before
    Tiles D_, E, H, Inv;   // occupied x occupied

    /// Z = approximate inverse of the operator, times R: with the orbitals of the pieces
    static void copy(const Tiles& from, TilesF& to, int k) { std::copy(from.col[k].begin(), from.col[k].end(), to.col[k].begin()); }
    void precondition(const TilesF& r, TilesF& z) const
    {
        each(nb, [&](int k) {
            z.zero(k);
            Eigen::MatrixXf t;
            for (const int q : near.rows[k]) {
                t.setZero(nao[q], no[k]);
                for (std::size_t i = 0; i < guess.rows[q].size(); ++i)
                    if (const int a = near.find(guess.rows[q][i], k); a >= 0) t.noalias() += Uf.tile(i, q).transpose() * r.tile(a, k);
                for (int j = 0; j < no[k]; ++j) for (int v = 0; v < nao[q]; ++v) t(v, j) /= static_cast<float>(v < no[q] ? kShift : std::max(0.1, level[q][v] - g[k](j)));
                for (std::size_t i = 0; i < guess.rows[q].size(); ++i)
                    if (const int a = near.find(guess.rows[q][i], k); a >= 0) z.tile(a, k).noalias() += Uf.tile(i, q) * t;
            }
        });
    }
    /// AD = F D - S D G + sigma S C (C^T S D), on the rows of the orbitals
    void apply()
    {
        product(Ff, Df, ADf);
        product(Sf, Df, SXf);
        // Directions cut off at the reach have parts of occupied orbitals further out: these are shifted as well, or the curvature is negative.
        multiply(Bf, SCf, true, Df, 1.0, true, false, &near);
        multiply(ADf, SXf, false, Gf, -1.0, false);
        multiply(ADf, SCf, false, Bf, kShift, false, false, &near);
    }
    /// R = -dE/dC = S C Inv G Inv - F C Inv (G = C^T F C) on the rows of each orbital, so that R = 0 is the minimum within the reach
    void residual()
    {
        p_ok = false;
        product(F, C, FC);
        gram(C, FC, G, true);
        sandwich();
        each(nb, [&](int k) {
            g[k] = G.tile(oo.find(k, k), k).diagonal();
        });
        multiply(R, FC, false, Inv, -1.0, true);
        multiply(R, SC, false, H, 1.0, false);
        each(nb, [&](int k) { copy(R, Rf, k); copy(G, Gf, k); copy(SC, SCf, k); Xf.zero(k); });
        lap("F C, G, residual");
    }
    /// The coupled first-order correction for the present F, then C <- C + X
    bool rotate(double accuracy, int most)
    {
        if (fixed) { std::swap(C, Cr); std::swap(Inv, Invr); }
        // FP32 residual on the device: changes the correction by about 6e-7, enough for the default threshold, not for 1e-7 (docs).
        const bool single = device && in.single_residual && ++steps <= kSingleSteps;
        static const bool host_ortho = std::getenv("CURCUMA_LOCAL_HOST_ORTHO") != nullptr;
        const bool resident = single && !device_check && !host_ortho && device->residentState();
        updated = p_made = false;
        if (!resident) { freshSC(); state_id = 0; }
        if (!single || device_check) residual();
        const bool on_device = device && !device_check && solveOnDevice(accuracy, most, single, resident);
        if (!err.empty()) return false;
        if (!on_device) {
        freshSC();
        state_id = 0;
        if (single && !device_check) residual();
        if (fixed) {   // start with the correction of the step before
            each(nb, [&](int k) { Df.col[k] = X0.col[k]; });
            apply();
            each(nb, [&](int k) { Xf.col[k] = X0.col[k]; Rf.flat(k) -= ADf.flat(k); });
        }
        precondition(Rf, Zf);
        each(nb, [&](int k) { Df.col[k] = Zf.col[k]; });
        double rz = dot(Rf, Zf);
        const double r0 = rz;
        int it = 0;
        for (; it < most && rz > accuracy * accuracy * r0 && rz > 1.0e-22 * n; ++it) {
            apply();
            const double dad = dot(Df, ADf);
            if (trace) std::fprintf(stderr, "LOCAL               cg %d r.z %.3e d.A.d %.3e\n", it, rz, dad);
            if (!(dad > 0.0)) { err = "the occupied orbitals are not the lowest ones, or the gap is too small"; return false; }
            const float a = static_cast<float>(rz / dad);
            each(nb, [&](int k) { Xf.flat(k) += a * Df.flat(k); Rf.flat(k) -= a * ADf.flat(k); });
            precondition(Rf, Zf);
            const double next = dot(Rf, Zf);
            const float b = static_cast<float>(next / rz);
            rz = next;
            each(nb, [&](int k) { Df.flat(k) = Zf.flat(k) + b * Df.flat(k); });
        }
        if (trace) std::fprintf(stderr, "LOCAL               r.z %.2e -> %.2e in %d steps (CPU)\n", r0, rz, it);
        if (device && device_check) {
            std::vector<std::vector<float>> mine(nb);
            for (int k = 0; k < nb; ++k) mine[k].assign(Xf.col[k].begin(), Xf.col[k].end());
            if (!single) residual();   // the loop above used the right-hand side up
            if (solveOnDevice(accuracy, most, single, false)) {
                float d = 0.0f, big = 0.0f;
                for (int k = 0; k < nb; ++k)
                    for (std::size_t i = 0; i < mine[k].size(); ++i) { d = std::max(d, std::fabs(mine[k][i] - Xf.col[k].data()[i])); big = std::max(big, std::fabs(mine[k][i])); }
                std::fprintf(stderr, "[local device check] max |X_cpu - X_dev| %.2e, max |X| %.2e\n", d, big);
                for (int k = 0; k < nb; ++k) std::copy(mine[k].begin(), mine[k].end(), Xf.col[k].begin());
            }
        }
        }
        if (fixed) {   // the reference stays
            each(nb, [&](int k) { X0.col[k] = Xf.col[k]; Cr.col[k] = C.col[k]; });
            std::swap(Inv, Invr);
        }
        std::vector<double> big(nb, 0.0);
        each(nb, [&](int k) { big[k] = Xf.flat(k).size() ? Xf.flat(k).cwiseAbs().maxCoeff() : 0.0; C.flat(k) += Xf.flat(k).cast<double>(); });
        angle = *std::max_element(big.begin(), big.end());
        if (trace) std::fprintf(stderr, "LOCAL               largest correction %.2e\n", angle);
        lap("conjugate gradients");
        if (!(angle < 1.0)) { err = "the orbitals change too much"; return false; }
        if (updated && emax < kMetric) {   // Inv = 1 + V, made on the device
            each(nb, [&](int k) { Inv.flat(k) = Wf.flat(k).cast<double>(); Inv.tile(oo.find(k, k), k).diagonal().array() += 1.0; });
            sc_stale = true;
            if (trace) std::fprintf(stderr, "LOCAL               |C^T S C - 1| %.2e (device)\n", emax);
        } else {
            if (updated) { state_id = 0; if (fixed) p_off = true; else sc_stale = false; }   // too large for the series: all on the host from C (writes SC if not fixed)
            if (!orthonormalise(kMetric, !updated)) { err = "the occupied orbitals cannot be made orthonormal within the reach"; return false; }
        }
        lap("orthonormal");
        // Mixing of the occupied orbitals with each other hardly changes the energy, but the cut at the reach leaves a force along it, and the
        // orbitals would drift for hundreds of steps. With a fixed reference the density depends on F only.
        // The correction is linear in F: the smaller it is when the reference is taken, the better. Where the drift itself is above kFix
        // the corrections stop falling, and the reference is taken there.
        const bool stalled = angle < 10.0 * kFix && angle > 0.5 * before;
        before = angle;
        if (fixed && angle > 3.0 * std::max(kFix, taken)) { fixed = false; before = 1.0e30; each(nb, [&](int k) { SC.col[k] = FC.col[k]; }); }
        else if (!fixed && (angle < kFix || stalled)) {
            fixed = true;
            taken = angle;
            ref_new = true;
            each(nb, [&](int k) { Cr.col[k] = C.col[k]; Invr.col[k] = Inv.col[k]; X0.zero(k); });
        }
        return true;
    }
    /// residual() and the conjugate-gradient loop of rotate() on the device; true: Xf is filled. false with err empty: the CPU does it. Claude Generated.
    bool solveOnDevice(double accuracy, int most, bool single, bool resident)
    {
        struct Flat {
            std::vector<int> first, row;
            explicit Flat(const Pattern& p)
            {
                first.push_back(0);
                for (const auto& r : p.rows) { row.insert(row.end(), r.begin(), r.end()); first.push_back(static_cast<int>(row.size())); }
            }
            LocalCgPattern get() const { return { first.data(), row.data() }; }
        };
        if (single) each(nb, [&](int k) { copy(C, Rf, k); copy(Inv, Gf, k); if (!resident) copy(SC, SCf, k); });   // Rf, Gf: C and Inv in FP32 here
        // Opt-in: saves 0.2-0.4 s, but the energy moves by up to 2e-6 Eh and the cause is not found (docs).
        static const bool device_density = std::getenv("CURCUMA_LOCAL_DEVICE_DENSITY") != nullptr;
        const bool send = resident && !state_id;
        if (send) dev_p = false;
        const bool dens = resident && device_density && (dev_p || p_ok);
        if (send) {   // the device gets S C and C^T S C - 1 of the reference; C is the reference here
            freshSC();
            gram(C, SC, E, true);
            each(nb, [&](int k) { E.tile(oo.find(k, k), k).diagonal().array() -= 1.0; });
            state_id = newId();
        }
        const Flat fnear(near), fwide(wide), fints(ints), fmeet(meet), foo(oo), fguess(guess);
        const auto ptr = [&](const TilesF& t) { std::vector<const float*> p(nb); for (int k = 0; k < nb; ++k) p[k] = t.col[k].data(); return p; };
        const auto F_ = ptr(Ff), S_ = ptr(Sf), G_ = ptr(Gf), SC_ = ptr(SCf), R_ = ptr(Rf), U_ = ptr(Uf), X0_ = ptr(X0);
        std::vector<float*> X_(nb);
        std::vector<const double*> level_(nb), g_(nb);
        for (int k = 0; k < nb; ++k) { X_[k] = Xf.col[k].data(); level_[k] = level[k].data(); g_[k] = g[k].data(); }
        LocalCgInput i;
        i.nb = nb; i.nao = nao.data(); i.no = no.data();
        i.near = fnear.get(); i.wide = fwide.get(); i.ints = fints.get(); i.meet = fmeet.get(); i.oo = foo.get(); i.guess = fguess.get();
        i.F = F_.data(); i.S = S_.data(); if (single) { i.C = R_.data(); i.Inv = G_.data(); } else { i.G = G_.data(); i.R = R_.data(); i.g = g_.data(); }
        i.SC = resident ? nullptr : SC_.data(); i.U = U_.data();
        std::vector<const double*> SC64_(nb), E_(nb), P0_(nb);
        std::vector<const float*> Vlast_(nb);
        std::vector<float*> V_(nb);
        std::vector<double*> P_(nb);
        i.X0 = fixed ? X0_.data() : nullptr;
        i.level = level_.data(); i.S_id = s_id; i.U_id = u_id;
        i.shift = kShift; i.accuracy = accuracy; i.floor = 1.0e-22 * n; i.max_steps = most;
        LocalCgOutput o;
        o.X = X_.data();
        if (resident) {
            for (int k = 0; k < nb; ++k) { V_[k] = Wf.col[k].data(); SC64_[k] = send ? SC.col[k].data() : nullptr; E_[k] = send ? E.col[k].data() : nullptr; }
            i.state_id = state_id;
            i.take = !fixed || ref_new;
            if (send) { i.SC64 = SC64_.data(); i.E = E_.data(); }
            o.V = V_.data();
            if (dens) {
                i.metric_limit = kMetric;
                for (int k = 0; k < nb; ++k) P_[k] = P.col[k].data();
                o.P = P_.data();
                if (!dev_p) {   // Inv of the last step: after the swap of rotate() it is in Invr with a fixed reference
                    for (int k = 0; k < nb; ++k) {
                        const Tiles& last = fixed ? Invr : Inv;   // 1 is taken off in FP64: V is small
                        copy(last, Vf, k);
                        Vf.tile(oo.find(k, k), k).diagonal() = (last.tile(oo.find(k, k), k).diagonal().array() - 1.0).matrix().cast<float>();
                        P0_[k] = P.col[k].data(); Vlast_[k] = Vf.col[k].data();
                    }
                    i.P = P0_.data(); i.Vlast = Vlast_.data();
                }
            }
        }
        char why[200] = "";
        if (!device->solve(i, o, why, sizeof why)) {
            std::fprintf(stderr, "local density: GPU steps failed: %s; CPU from here on\n", why);
            device.reset();
            state_id = 0;
            each(nb, [&](int k) { Xf.zero(k); });
            return false;
        }
        if (trace) std::fprintf(stderr, "LOCAL               r.z %.2e -> %.2e in %d steps (device)\n", o.r0, o.rz, o.steps);
        if (!o.positive) err = "the occupied orbitals are not the lowest ones, or the gap is too small";
        if (resident) { updated = true; emax = o.emax; ref_new = false; p_made = dev_p = o.density; }
        return true;
    }
    /// The orbitals of the pieces for the present F: start and preconditioner
    bool solvePieces(bool start, double least = 0.05)
    {
        const int np = static_cast<int>(pieces.size());
        std::vector<int> order(np), first_o(np, 0), first_v(np, 0);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return pieces[a].ao.size() != pieces[b].ao.size() ? pieces[a].ao.size() > pieces[b].ao.size() : a < b; });
        for (int q = 0; q < nb; ++q) {
            int o = 0, v = no[q];
            for (int k : of[q]) { first_o[k] = o; o += pieces[k].nocc; first_v[k] = v; v += pieces[k].nemp; }
            level[q].assign(nao[q], 0.0);
            Uf.zero(q);
            if (start) C.zero(q);
        }
        std::vector<int> home(np);
        for (int q = 0; q < nb; ++q) for (int k : of[q]) home[k] = q;
        std::vector<double> top(np, -1e30), low(np, 1e30), sepa(np, 1.0);
        std::atomic<bool> good { true };
        each(np, [&](int ii) {
            const int k = order[ii], q = home[k];
            const Piece& p = pieces[k];
            const int m = static_cast<int>(p.ao.size());
            std::vector<double> f(static_cast<std::size_t>(m) * m), s(f.size()), c, e;
            for (std::size_t ja = 0, oj = 0; ja < p.atoms.size(); oj += in.n_ao[p.atoms[ja++]])
                for (std::size_t ia = 0, oi = 0; ia < p.atoms.size(); oi += in.n_ao[p.atoms[ia++]]) {
                    const int a = p.atoms[ia], b = p.atoms[ja], t = ints.find(block[a], block[b]);
                    if (t < 0) continue;
                    const View tf = F.tile(t, block[b]), ts = S.tile(t, block[b]);
                    for (int y = 0; y < in.n_ao[b]; ++y)
                        for (int x = 0; x < in.n_ao[a]; ++x) {
                            f[oi + x + (oj + y) * m] = tf(inside[a] + x, inside[b] + y);
                            s[oi + x + (oj + y) * m] = ts(inside[a] + x, inside[b] + y);
                        }
                }
            double& sep = sepa[k];
            if (!solvePiece(p, f.data(), s.data(), c, e, sep)) { good = false; return; }
            for (int i = 0; i < p.nocc; ++i) { level[q][first_o[k] + i] = e[i]; top[k] = std::max(top[k], e[i]); }
            for (int i = 0; i < p.nemp; ++i) { level[q][first_v[k] + i] = e[p.nocc + i]; low[k] = std::min(low[k], e[p.nocc + i]); }
            for (std::size_t ia = 0, oi = 0; ia < p.atoms.size(); oi += in.n_ao[p.atoms[ia++]]) {
                const int a = p.atoms[ia], t = guess.find(block[a], q), tc = near.find(block[a], q);
                TilesF::View u = Uf.tile(t, q);
                for (int j = 0; j < p.nocc + p.nemp; ++j) {
                    const int to = j < p.nocc ? first_o[k] + j : first_v[k] + j - p.nocc;
                    for (int x = 0; x < in.n_ao[a]; ++x) u(inside[a] + x, to) = static_cast<float>(c[oi + x + static_cast<std::size_t>(j) * m]);
                    if (start && j < p.nocc && tc >= 0) { View co = C.tile(tc, q); for (int x = 0; x < in.n_ao[a]; ++x) co(inside[a] + x, to) = c[oi + x + static_cast<std::size_t>(j) * m]; }
                }
            }
        });
        u_id = newId();
        if (!good) { err = "diagonalisation of a piece failed"; return false; }
        homo = *std::max_element(top.begin(), top.end());
        lumo = *std::min_element(low.begin(), low.end());
        if (trace) std::fprintf(stderr, "LOCAL               %d pieces in %d blocks, homo %.4f lumo %.4f separation %.3f\n", np, nb, homo, lumo, *std::min_element(sepa.begin(), sepa.end()));
        lap("orbitals of the pieces");
        if (!(lumo - homo > least)) { err = "gap too small"; return false; }
        return true;
    }
    /// H = Inv G Inv
    void sandwich()
    {
        multiply(B, G, false, Inv, 1.0, true);
        multiply(H, Inv, false, B, 1.0, true);
    }
    /// 2 C W C^T, W = Inv (density) or H (energy-weighted), on the upper triangle of the integral blocks. Every pair of W counts: the rows of
    /// C W reach further than those of C, and without them the density is not that of the energy the steps minimise.
    void density(const Tiles& W)
    {
        each(nb, [&](int c) {
            for (std::size_t i = 0; i < ints.rows[c].size(); ++i) if (ints.rows[c][i] <= c) P.tile(static_cast<int>(i), c).setZero();
            thread_local tiles::Packed<double> a;
            // row[k] = (W C^T)(k, c), from the orbitals l that have rows in block c
            std::vector<int> at(nb, -1);
            std::vector<Eigen::MatrixXd> row;
            for (const auto& [l, t] : near.across[c]) {
                const Eigen::MatrixXd ct = std::as_const(C).tile(t, l).transpose();
                for (std::size_t i = 0; i < W.p->rows[l].size(); ++i) {
                    const int k = W.p->rows[l][i];
                    if (at[k] < 0) { at[k] = static_cast<int>(row.size()); row.emplace_back(Eigen::MatrixXd::Zero(no[k], nao[c])); }
                    a.set(W.tile(static_cast<int>(i), l).data(), no[k], no[l], false);
                    tiles::multiply(a, ct.data(), nao[c], 2.0, row[at[k]].data());
                }
            }
            for (std::size_t i = 0; i < ints.rows[c].size(); ++i) {
                const int b = ints.rows[c][i];
                if (b > c) continue;
                double* p = P.tile(static_cast<int>(i), c).data();
                for (const auto& [k, t] : near.across[b]) {
                    if (at[k] < 0) continue;
                    a.set(std::as_const(C).tile(t, k).data(), nao[b], no[k], false);
                    tiles::multiply(a, row[at[k]].data(), nao[c], 1.0, p);
                }
            }
        });
    }
};

LocalDensity::LocalDensity() : m(std::make_unique<Impl>()) {}
LocalDensity::~LocalDensity() = default;
void LocalDensity::setDevice(std::shared_ptr<LocalCgDevice> device) { m->device = std::move(device); }
double LocalDensity::homo() const { return m->homo; }
double LocalDensity::lumo() const { return m->lumo; }
double LocalDensity::maxAngle() const { return m->angle; }
const std::string& LocalDensity::error() const { return m->err; }

bool LocalDensity::begin(const LocalDensityInput& in, const Pairs& overlap)
{
    Impl& I = *m;
    I.err.clear();
    I.t0 = std::chrono::steady_clock::now();
    I.in = in;
    I.nat = static_cast<int>(in.z.size());
    I.have = I.fixed = I.released = I.charged = I.ref_new = I.sc_stale = I.p_off = I.p_ok = I.p_made = false;
    I.state_id = 0;
    I.before = 1.0e30;
    std::vector<int> ao2at;
    for (int a = 0; a < I.nat; ++a) ao2at.insert(ao2at.end(), in.n_ao[a], a);
    I.n = static_cast<int>(ao2at.size());
    // bonds: the same rule as on the GPU (XtbGpuContext::Impl::fragmentOrbitals)
    std::vector<double> rad(I.nat);
    double rmax = 0.0;
    for (int a = 0; a < I.nat; ++a) { rad[a] = 1.3 * 0.75 * covalent_rad_d3_au(in.z[a]); rmax = std::max(rmax, rad[a]); }
    std::vector<int> byx(I.nat);
    std::iota(byx.begin(), byx.end(), 0);
    std::sort(byx.begin(), byx.end(), [&](int a, int b) { return in.xyz[3 * a] < in.xyz[3 * b]; });
    std::vector<std::vector<int>> bonds(I.nat);
    for (int p = 0; p < I.nat; ++p)
        for (int q = p + 1; q < I.nat; ++q) {
            const int i = byx[p], j = byx[q];
            if (in.xyz[3 * j] - in.xyz[3 * i] > rad[i] + rmax) break;
            double d = 0.0;
            for (int x = 0; x < 3; ++x) d += std::pow(in.xyz[3 * i + x] - in.xyz[3 * j + x], 2);
            if (d < std::pow(rad[i] + rad[j], 2)) { bonds[i].push_back(j); bonds[j].push_back(i); }
        }
    static const int target = [] { const char* c = std::getenv("CURCUMA_LOCAL_PIECE"); return c ? std::max(20, std::atoi(c)) : 80; }();
    I.pieces = planPieces(in.z, in.valence, ao2at, bonds, in.nocc, target, target, I.err, in.q, &I.charged);
    if (I.pieces.empty()) return false;
    for (const Piece& p : I.pieces) if (p.ao.size() > 1500) { I.err = "a piece is too large, no bond to cut"; return false; }
    I.makeBlocks();
    I.makePatterns();
    // integral blocks: where the overlap is not negligible
    {
        std::vector<std::vector<char>> on(I.nb, std::vector<char>(I.nb, 0));
        std::vector<std::vector<int>> pairs(I.nat);
        I.each(I.nat, [&](int j) { overlap(j, [&](int i, double* x) {
            double big = 0.0;
            for (int e = 0; e < in.n_ao[i] * in.n_ao[j]; ++e) big = std::max(big, std::fabs(x[e]));
            if (big > Impl::kDrop) pairs[j].push_back(I.block[i]);
        }); });
        for (int j = 0; j < I.nat; ++j) for (int q : pairs[j]) on[q][I.block[j]] = on[I.block[j]][q] = 1;
        std::vector<std::vector<int>> r(I.nb), gu(I.nb);
        for (int k = 0; k < I.nb; ++k) for (int b = 0; b < I.nb; ++b) if (on[k][b]) r[k].push_back(b);
        I.ints.set(I.nb, std::move(r));
        for (int q = 0; q < I.nb; ++q) {
            for (int k : I.of[q]) for (int a : I.pieces[k].atoms) gu[q].push_back(I.block[a]);
            std::sort(gu[q].begin(), gu[q].end());
            gu[q].erase(std::unique(gu[q].begin(), gu[q].end()), gu[q].end());
        }
        I.guess.set(I.nb, std::move(gu));
    }
    for (Tiles* t : { &I.C, &I.Cr, &I.X }) t->shape(I.near, I.nao, I.no);
    for (Tiles* t : { &I.SC, &I.FC }) t->shape(I.wide, I.nao, I.no);
    for (TilesF* t : { &I.X0, &I.Xf, &I.Rf, &I.Df }) t->shape(I.near, I.nao, I.no);
    I.R.shape(I.near, I.nao, I.no, &I.X, 0);      // X is for orthonormalise(), R until it is copied to Rf, the other two after that
    I.Zf.shape(I.near, I.nao, I.no, &I.X, 0);
    I.ADf.shape(I.near, I.nao, I.no, &I.X, 1);
    I.SCf.shape(I.wide, I.nao, I.no, &I.FC, 0);   // FC is needed before, these during the conjugate gradients
    I.SXf.shape(I.wide, I.nao, I.no, &I.FC, 1);
    for (TilesF* t : { &I.Ff, &I.Sf }) t->shape(I.ints, I.nao, I.nao);
    for (TilesF* t : { &I.Gf, &I.Ef, &I.Vf, &I.Wf }) t->shape(I.oo, I.no, I.no);
    for (Tiles* t : { &I.D_, &I.E, &I.H, &I.Inv, &I.Invr }) t->shape(I.oo, I.no, I.no);
    I.G.shape(I.oo, I.no, I.no, &I.E, 0);         // E is for orthonormalise(), G is done after H and Gf
    I.B.shape(I.meet, I.no, I.no);
    I.Bf.shape(I.meet, I.no, I.no, &I.B, 0);
    for (Tiles* t : { &I.S, &I.F }) t->shape(I.ints, I.nao, I.nao);
    I.P.shape(I.ints, I.nao, I.nao, &I.FC, 0);    // FC is made again for every F
    I.Uf.shape(I.guess, I.nao, I.nao);
    I.level.assign(I.nb, {});
    I.g.assign(I.nb, {});
    I.steps = 0;
    I.gather(overlap, I.S);
    I.s_id = Impl::newId();
    I.each(I.nb, [&](int k) { I.copy(I.S, I.Sf, k); });
    if (I.trace) {
        const auto fill = [&](const Pattern& p) { double s = 0; for (const auto& r : p.rows) s += r.size(); return s / (double(I.nb) * I.nb); };
        std::fprintf(stderr, "LOCAL               %d functions, %d blocks, part of the blocks: orbitals %.3f, pairs %.3f, F C %.3f, integrals %.3f\n", I.n, I.nb, fill(I.near), fill(I.oo), fill(I.wide), fill(I.ints));
    }
    I.lap("pieces, blocks, overlap");
    return true;
}

bool LocalDensity::step(const Pairs& fock, double accuracy, const Pairs& density)
{
    Impl& I = *m;
    I.err.clear();
    I.t0 = std::chrono::steady_clock::now();
    I.gather(fock, I.F);
    I.each(I.nb, [&](int k) { I.copy(I.F, I.Ff, k); });
    I.lap("F to blocks");
    if (!I.have) {
        if (!I.solvePieces(true)) return false;
        if (!I.orthonormalise(Impl::kMetric)) { I.err = "the orbitals of the pieces cannot be made orthonormal"; return false; }
        I.lap("orthonormal");
        I.have = true;
    }
    const bool was = I.fixed;
    if (!I.rotate(accuracy, 30)) { I.have = false; return false; }
    // Electrons in the wrong piece would stay there: near convergence the levels of the pieces must still have a gap.
    if (I.charged && I.fixed && !was) {
        I.solvePieces(false, 0.01);
        if (!I.err.empty()) { I.err += ", charges in the wrong place"; I.have = false; return false; }
    }
    if (!I.p_made) I.density(I.Inv);
    I.p_ok = !I.p_off;   // P of such a step is not the one the device assumes
    I.p_off = false;
    I.scatter(I.P, density);
    I.lap("density");
    return true;
}

bool LocalDensity::released() const { return m->released; }

void LocalDensity::release()
{
    Impl& I = *m;
    I.released = true;
    for (Tiles* t : { &I.Cr, &I.D_, &I.Invr, &I.S, &I.SC }) t->col.clear();
    for (TilesF* t : { &I.X0, &I.Xf, &I.Rf, &I.Df, &I.Ff, &I.Sf, &I.Uf, &I.Gf, &I.SCf, &I.SXf, &I.Zf, &I.ADf, &I.Bf, &I.Ef, &I.Vf, &I.Wf }) t->col.clear();
#ifdef __GLIBC__
    malloc_trim(0);   // the columns are too small to go back to the system on their own
#endif
}

bool LocalDensity::weighted(const Pairs& w)
{
    Impl& I = *m;
    if (!I.have) return false;
    I.p_ok = false;
    I.state_id = 0;
    I.product(I.F, I.C, I.FC);
    I.gram(I.C, I.FC, I.G, true);
    I.sandwich();
    I.density(I.H);
    I.scatter(I.P, w);
    return true;
}

} // namespace curcuma::xtb

namespace curcuma::xtb {

/// Energy-weighted density of the last LocalDensity step on the blocks of atom pairs.
bool XTB::localWeightedPairs()
{
    auto& cols = m_pair_blocks.columns;
    return m_local->weighted([&](int j, const std::function<void(int, double*)>& visit) {
        double* x = cols[j].w.data();
        for (const int i : cols[j].atom) { visit(i, x); x += m_pair_blocks.n_ao[i] * m_pair_blocks.n_ao[j]; }
    });
}

/// P as a dense matrix after a LocalDensity step: zero for the pairs of atoms without overlap, where it is not calculated.
void XTB::completeLocalDensity()
{
    m_wfn.P = Matrix::Zero(m_basis.nao, m_basis.nao);
    scatterPairBlocks(&PairBlocks::Column::p, false, m_wfn.P);
}

/// The SCF can run on the blocks of atom pairs alone: with LocalDensity on every processor, else only with the split eigensolve (AVX2 or AVX-512).
bool XTB::pairSolverAllowed() const
{
    if (splitEigensolveAllowed()) return true;
    return m_local_reach > 0.0 && m_basis.nao >= 200 && !openShell() && !m_pbc && !m_gpu_scf && !m_external_eigensolver && !m_pseudo_cpu && !carryWanted()
        && m_scf_mode == ScfMode::Broyden && m_eigensolver != "native" && m_eigensolver != "dnc" && m_eigensolver != "lobpcg" && m_eigensolver != "purify";
}

/// One SCF step with LocalDensity on the blocks of atom pairs. false: not possible, the eigensolve takes over for this geometry.
bool XTB::localDensityStep()
{
    PairBlocks& B = m_pair_blocks;
    if (!m_density_pairs_ok || !B.valid || m_wfn.nocc != 2.0 * std::floor(m_wfn.nocc / 2.0)) { m_local_reach = 0.0; return false; }
    const auto t0 = std::chrono::steady_clock::now();
    const auto pairs = [&](std::vector<double> PairBlocks::Column::*what, bool integrals) -> LocalDensity::Pairs {
        return [&B, what, integrals](int j, const std::function<void(int, double*)>& visit) {
            PairBlocks::Column& c = B.columns[j];
            double* x = (c.*what).data();
            const unsigned char* far = c.far.data();
            for (const int i : c.atom) {
                const int ne = B.n_ao[i] * B.n_ao[j];
                visit(i, x);
                x += integrals ? PairBlocks::blockLength(ne, *far) : ne;
                ++far;
            }
        };
    };
    const auto refuse = [&](const std::string& why) {
        CurcumaLogger::warn("local density: " + why + "; eigensolves of the whole matrix instead");
        m_local_reach = 0.0;
        return false;
    };
    if (m_local_new || !m_local || m_local->released()) {
        LocalDensityInput in;
        in.first_ao = B.first_ao; in.n_ao = B.n_ao;
        in.nocc = static_cast<int>(m_wfn.nocc / 2.0);
        in.reach = m_local_reach;
        in.threads = effectiveIntraThreads(m_atomcount);
        in.single_residual = !m_scf_criterion_xtb && m_scf_threshold >= 1.0e-5;
        in.z.resize(m_atomcount); in.xyz.resize(3 * m_atomcount); in.valence.assign(m_atomcount, 0.0);
        for (int a = 0; a < m_atomcount; ++a) { in.z[a] = m_basis.z[a]; for (int x = 0; x < 3; ++x) in.xyz[3 * a + x] = B.geometry(a, x); }
        if (m_wfn.q_at.size() == m_atomcount) in.q.assign(m_wfn.q_at.data(), m_wfn.q_at.data() + m_atomcount);
        for (int s = 0; s < m_basis.nsh; ++s) in.valence[m_basis.sh2at[s]] += m_wfn.n0_sh(s);
        if (!m_local) m_local = std::make_shared<LocalDensity>();
        m_local->setDevice(m_local_device);
        if (!m_local->begin(in, B.integrals ? pairs(&PairBlocks::Column::data, true) : pairs(&PairBlocks::Column::s, false))) return refuse(m_local->error());
        m_local_new = false;
    }
    static const double accuracy = [] { const char* c = std::getenv("CURCUMA_LOCAL_ACCURACY"); return c ? std::atof(c) : 0.1; }();
    if (!m_local->step(pairs(&PairBlocks::Column::f, false), accuracy, pairs(&PairBlocks::Column::p, false))) return refuse(m_local->error());
    const int n = m_basis.nao, no = static_cast<int>(m_wfn.nocc / 2.0);
    m_wfn.eps = Vector::Constant(n, m_local->lumo());   // estimates: only the edges are known
    m_wfn.eps.head(no).setConstant(m_local->homo());
    m_wfn.focc = Eigen::VectorXd::Zero(n);
    m_wfn.focc.head(no).setConstant(2.0);
    m_wfn.C.resize(0, 0);
    m_density_pairs = m_local_last = true;
    m_t_diag += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

} // namespace curcuma::xtb
