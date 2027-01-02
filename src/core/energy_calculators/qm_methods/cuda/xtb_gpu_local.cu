/*
 * < Native GFN1/GFN2, localised orbitals: conjugate-gradient steps on an NVIDIA GPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). The residual and the loop of LocalDensity::Impl::rotate (xtb_local_density.cpp):
 * residual(), apply(), precondition() and the vector updates, in FP32, all data on the device. S and the orbitals
 * of the pieces stay on the device from one call to the next. Change both together.
 * The tiles are padded with zeros to the largest block (NA functions, NO occupied), so that every block product is
 * one cublasSgemmBatched of one size. A batch holds one contribution per result tile; the contributions of a tile
 * are spread over successive batches.
 */
#include "../xtb_local_device.h"
#include "../../gpu_plugin_abi.h"

#include <cuda_runtime.h>
#include <cublas_v2.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <functional>
#include <map>
#include <vector>

namespace curcuma::xtb {
namespace {

struct Buf {
    void* p = nullptr;
    std::size_t cap = 0;
    ~Buf() { if (p) cudaFree(p); }
    bool need(std::size_t bytes)
    {
        if (bytes <= cap) return true;
        if (p) cudaFree(p);
        p = nullptr; cap = 0;
        if (cudaMalloc(&p, bytes + bytes / 8) != cudaSuccess) { cudaGetLastError(); return false; }
        cap = bytes + bytes / 8;
        return true;
    }
    float* f() const { return static_cast<float*>(p); }
};

/// Matrix on the device: the tiles of all block columns in one array, each tile rows x cols (padded).
struct Mat {
    Buf data;
    std::vector<int> first, row;
    int rows = 0, cols = 0;
    std::size_t tile() const { return static_cast<std::size_t>(rows) * cols; }
    std::size_t size() const { return tile() * row.size(); }
    int find(int b, int k) const
    {
        for (int i = first[k]; i < first[k + 1]; ++i)
            if (row[i] == b) return i;
        return -1;
    }
    bool shape(int nb, const LocalCgPattern& p, int r, int c, std::size_t element = sizeof(float))
    {
        first.assign(p.first, p.first + nb + 1);
        row.assign(p.row, p.row + p.first[nb]);
        rows = r; cols = c;
        return data.need(std::max<std::size_t>(1, size()) * element);
    }
    float* at(int i) const { return data.f() + tile() * i; }
    double* d() const { return static_cast<double*>(data.p); }
};

#ifdef USE_SYCL
#include "../../sycl/xtb_local_product_sycl.h"   // own kernel, same interface
#else
/// Y += f op(A) B, as batches of equal size.
struct Product {
    struct Batch { int first, count; };
    std::vector<Batch> batches;
    std::vector<const float*> a, b;
    std::vector<float*> c;
    Buf da, db, dc;
    void clear() { batches.clear(); a.clear(); b.clear(); c.clear(); }
    /// terms: per result tile its (A, B) pairs
    void build(const std::vector<float*>& out, const std::vector<std::vector<std::pair<const float*, const float*>>>& terms)
    {
        clear();
        std::size_t depth = 0;
        for (const auto& t : terms) depth = std::max(depth, t.size());
        for (std::size_t l = 0; l < depth; ++l) {
            const int at = static_cast<int>(c.size());
            for (std::size_t o = 0; o < terms.size(); ++o)
                if (l < terms[o].size()) { a.push_back(terms[o][l].first); b.push_back(terms[o][l].second); c.push_back(out[o]); }
            batches.push_back({ at, static_cast<int>(c.size()) - at });
        }
    }
    bool upload()
    {
        const std::size_t n = std::max<std::size_t>(1, c.size()) * sizeof(float*);
        if (!da.need(n) || !db.need(n) || !dc.need(n)) return false;
        if (c.empty()) return true;
        cudaMemcpy(da.p, a.data(), a.size() * sizeof(float*), cudaMemcpyHostToDevice);
        cudaMemcpy(db.p, b.data(), b.size() * sizeof(float*), cudaMemcpyHostToDevice);
        return cudaMemcpy(dc.p, c.data(), c.size() * sizeof(float*), cudaMemcpyHostToDevice) == cudaSuccess;
    }
    bool run(cublasHandle_t h, bool transposed, int m, int n, int k, int lda, int ldb, float f, bool turned_b = false) const
    {
        const float one = 1.0f;
        for (const Batch& x : batches)
            if (cublasSgemmBatched(h, transposed ? CUBLAS_OP_T : CUBLAS_OP_N, turned_b ? CUBLAS_OP_T : CUBLAS_OP_N, m, n, k, &f,
                    static_cast<const float* const*>(da.p) + x.first, lda, static_cast<const float* const*>(db.p) + x.first, ldb, &one,
                    static_cast<float* const*>(dc.p) + x.first, m, x.count) != CUBLAS_STATUS_SUCCESS)
                return false;
        return true;
    }
};
#endif

/// Sum of a[i] b[i] in FP64, one partial sum per block of threads.
__global__ void k_local_dot(const float* a, const float* b, std::size_t n, int parts, double* out)
{
    __shared__ double s[256];
    const int t = threadIdx.x;
    double v = 0.0;
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + t; i < n; i += static_cast<std::size_t>(parts) * blockDim.x)
        v += static_cast<double>(a[i] * b[i]);
    s[t] = v;
    __syncthreads();
    for (int w = blockDim.x / 2; w > 0; w /= 2) {
        if (t < w) s[t] += s[t + w];
        __syncthreads();
    }
    if (t == 0) out[blockIdx.x] = s[0];
}

__global__ void k_local_axpy(float* x, const float* d, float* r, const float* ad, float a, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x) {
        x[i] += a * d[i];
        r[i] -= a * ad[i];
    }
}

/// d = z + b d
__global__ void k_local_direction(float* d, const float* z, float b, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        d[i] = z[i] + b * d[i];
}

__global__ void k_local_scale(float* t, const float* s, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        t[i] *= s[i];
}

/// Makes the symmetric matrix from its blocks l <= k: dst = src^T, a diagonal block (dst == src) the mean of both triangles.
/// y = a + b
__global__ void k_local_sum(float* y, const float* a, const float* b, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        y[i] = a[i] + b[i];
}

/// y = a + d, a and y FP64, d the FP32 change
__global__ void k_local_add(double* y, const double* a, const float* d, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        y[i] = a[i] + static_cast<double>(d[i]);
}

/// y = f a in FP32
__global__ void k_local_float(float* y, const double* a, float f, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        y[i] = f * static_cast<float>(a[i]);
}

/// Largest |a[i]|, one partial maximum per block of threads.
__global__ void k_local_absmax(const double* a, std::size_t n, int parts, double* out)
{
    __shared__ double s[256];
    const int t = threadIdx.x;
    double v = 0.0;
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + t; i < n; i += static_cast<std::size_t>(parts) * blockDim.x)
        v = fmax(v, fabs(a[i]));
    s[t] = v;
    __syncthreads();
    for (int w = blockDim.x / 2; w > 0; w /= 2) {
        if (t < w) s[t] = fmax(s[t], s[t + w]);
        __syncthreads();
    }
    if (t == 0) out[blockIdx.x] = s[0];
}

struct Mirror { long long dst, src; };

__global__ void k_local_mirror(const Mirror* list, float* m, int n)
{
    const Mirror t = list[blockIdx.x];
    for (int e = threadIdx.x; e < n * n; e += blockDim.x) {
        const int i = e % n, j = e / n;
        if (t.dst != t.src) m[t.dst + e] = m[t.src + i * static_cast<long long>(n) + j];
        else if (i < j) {
            const float v = 0.5f * (m[t.src + e] + m[t.src + i * static_cast<long long>(n) + j]);
            m[t.src + e] = v;
            m[t.src + i * static_cast<long long>(n) + j] = v;
        }
    }
}

/// block(k)(j, j) += 1
__global__ void k_local_unit(const long long* at, float* m, int n)
{
    for (int j = threadIdx.x; j < n; j += blockDim.x) m[at[blockIdx.x] + j * static_cast<long long>(n) + j] += 1.0f;
}

/// y = a + f b
__global__ void k_local_plus(float* y, const float* a, const float* b, float f, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        y[i] = a[i] + f * b[i];
}

/// out[k * n + j] = block(k)(j, j)
__global__ void k_local_diag(const long long* at, const float* m, float* out, int n)
{
    for (int j = threadIdx.x; j < n; j += blockDim.x)
        out[static_cast<long long>(blockIdx.x) * n + j] = m[at[blockIdx.x] + j * static_cast<long long>(n) + j];
}

/// A block in the host's block column (packed) and in the padded array.
struct Tile { long long raw, padded; int rows, cols; };

template <typename T> __global__ void k_local_pad(const Tile* tiles, const T* raw, T* padded, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows] = raw[t.raw + e];
}

template <typename T> __global__ void k_local_cut(const Tile* tiles, const T* padded, T* raw, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        raw[t.raw + e] = padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows];
}

class LocalCgCuda : public LocalCgDevice {
public:
    ~LocalCgCuda() override { if (m_blas) cublasDestroy(m_blas); }
    bool solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len) override;
#ifndef USE_SYCL   // not built or run there yet
    bool residentState() const override { return true; }
#endif

private:
    static constexpr int kParts = 256, kThreads = 256;
    cublasHandle_t m_blas = nullptr;
    double m_shift = 1.5;
    Mat F, S, G, SC, U, X, R, Z, D, AD, T, W, SX, B, inv, C, Inv, FC, H;
    Product p_fd, p_sd, p_scd, p_sxg, p_scb, p_ur, p_ut, p_fc, p_cfc, p_gi, p_ib, p_fci, p_sch, p_sx, p_xsc, p_scx, p_ev, p_ew;
    Mat SCref, SCcur, Eref, Ecur;   // FP64: S C and C^T S C - 1, reference and last state
    std::uint64_t m_state = 0, m_P_state = 0, m_P_lists = 0;   // state whose density is in Pd, geometry of the lists of density()
    // density(): X0, V of the last density, the rows (1 + V) C^T of the orbitals, the change of P and P
    Mat X0m, Vlast, Row1, Row2, dP, Pd;
    Product p_r1, p_r2, p_r3, p_p1, p_p2;
    std::vector<int> m_up_first, m_up_row;   // integral blocks with row <= column
    std::vector<int> m_row_first, m_row_row; // orbital blocks k whose rows reach block c
    Buf m_unit, m_sym;
    int m_syms = 0;
    Buf m_dot, m_raw, m_tiles, m_mirror, m_diag, m_g;
    int m_mirrors = 0;
    std::uint64_t m_S_id = 0, m_U_id = 0;
    std::vector<float> m_gdiag;
    std::vector<float> m_stage;
    std::vector<double> m_sum;

    template <typename E> bool transfer(const Mat& m, int nb, const E* const* from, E* const* to, const int* nr, const int* nc);
    bool update(int na, int no, double& emax);
    bool density(int nb, int na, int no, bool with_x0);
    void densityProducts(int nb, int na, int no);
    std::vector<int> m_ints_first, m_ints_row;
    std::vector<Mirror> m_sym_list;
    void products(int nb);
    bool apply(int na, int no);
    bool residual(int nb, int na, int no);
    bool metric(int na, int no);
    bool precondition(int na, int no);
    double dot(const Mat& a, const Mat& b);
    static int grid(std::size_t n) { return static_cast<int>(std::min<std::size_t>(4096, n / kThreads + 1)); }
};

template <typename E> bool LocalCgCuda::transfer(const Mat& m, int nb, const E* const* from, E* const* to, const int* nr, const int* nc)
{
    // block column by block column as it lies on the host, padded (or cut) on the device
    std::vector<Tile> tiles(m.row.size());
    std::vector<std::size_t> base(nb + 1, 0);
    for (int k = 0; k < nb; ++k) {
        std::size_t n = 0;
        for (int i = m.first[k]; i < m.first[k + 1]; ++i) {
            tiles[i] = { static_cast<long long>(base[k] + n), static_cast<long long>(m.tile() * i), nr[m.row[i]], nc[k] };
            n += static_cast<std::size_t>(nr[m.row[i]]) * nc[k];
        }
        base[k + 1] = base[k] + n;
    }
    if (tiles.empty()) return true;
    if (!m_raw.need(std::max<std::size_t>(1, base[nb]) * sizeof(E)) || !m_tiles.need(tiles.size() * sizeof(Tile))) return false;
    E* raw = static_cast<E*>(m_raw.p);
    E* padded = static_cast<E*>(m.data.p);
    cudaMemcpy(m_tiles.p, tiles.data(), tiles.size() * sizeof(Tile), cudaMemcpyHostToDevice);
    const int ntiles = static_cast<int>(tiles.size());
    if (from) {
        for (int k = 0; k < nb; ++k)
            cudaMemcpyAsync(raw + base[k], from[k], (base[k + 1] - base[k]) * sizeof(E), cudaMemcpyHostToDevice);
        cudaMemset(m.data.p, 0, m.size() * sizeof(E));
        k_local_pad<E><<<ntiles, kThreads>>>(static_cast<const Tile*>(m_tiles.p), raw, padded, m.rows);
    } else {
        k_local_cut<E><<<ntiles, kThreads>>>(static_cast<const Tile*>(m_tiles.p), padded, raw, m.rows);
        for (int k = 0; k < nb; ++k)
            cudaMemcpyAsync(to[k], raw + base[k], (base[k + 1] - base[k]) * sizeof(E), cudaMemcpyDeviceToHost);
        cudaDeviceSynchronize();
    }
    return cudaPeekAtLastError() == cudaSuccess;
}

/// The block products of apply() and precondition(), once per solve: patterns as in LocalDensity::Impl::multiply.
void LocalCgCuda::products(int nb)
{
    using Terms = std::vector<std::vector<std::pair<const float*, const float*>>>;
    std::vector<int> at(static_cast<std::size_t>(nb) * nb);
    // y(b, k) += sum_c a(b, c) b(c, k); only: a(b, c) must be a tile of it too
    auto plain = [&](Product& p, const Mat& y, const Mat& a, const Mat& b, const Mat* only) {
        std::fill(at.begin(), at.end(), -1);
        std::vector<float*> out(y.row.size());
        for (int k = 0; k < nb; ++k)
            for (int i = y.first[k]; i < y.first[k + 1]; ++i) { at[y.row[i] + static_cast<std::size_t>(k) * nb] = i; out[i] = y.at(i); }
        Terms t(y.row.size());
        for (int k = 0; k < nb; ++k)
            for (int j = b.first[k]; j < b.first[k + 1]; ++j) {
                const int c = b.row[j];
                for (int i = a.first[c]; i < a.first[c + 1]; ++i) {
                    const int r = a.row[i], o = at[r + static_cast<std::size_t>(k) * nb];
                    if (o >= 0 && (!only || only->find(r, c) >= 0)) t[o].push_back({ a.at(i), b.at(j) });
                }
            }
        p.build(out, t);
    };
    // y(b, k) += sum_c a(c, b)^T b(c, k); only: a(c, b) must be a tile of it too
    auto turned = [&](Product& p, const Mat& y, const Mat& a, const Mat& b, const Mat* only) {
        std::vector<float*> out(y.row.size());
        Terms t(y.row.size());
        std::vector<int> in_b(nb);
        for (int k = 0; k < nb; ++k) {
            std::fill(in_b.begin(), in_b.end(), -1);
            for (int j = b.first[k]; j < b.first[k + 1]; ++j) in_b[b.row[j]] = j;
            for (int o = y.first[k]; o < y.first[k + 1]; ++o) {
                const int r = y.row[o];
                out[o] = y.at(o);
                for (int i = a.first[r]; i < a.first[r + 1]; ++i) {
                    const int c = a.row[i];
                    if (in_b[c] >= 0 && (!only || only->find(c, r) >= 0)) t[o].push_back({ a.at(i), b.at(in_b[c]) });
                }
            }
        }
        p.build(out, t);
    };
    plain(p_fd, AD, F, D, nullptr);
    plain(p_sd, SX, S, D, nullptr);
    turned(p_scd, B, SC, D, &X);
    plain(p_sxg, AD, SX, G, nullptr);
    plain(p_scb, AD, SC, B, &X);
    // residual(): F C, C^T F C (blocks l <= k), G Inv, Inv (G Inv), then the two parts of R
    plain(p_fc, FC, F, C, nullptr);
    plain(p_gi, B, G, Inv, nullptr);
    plain(p_ib, H, Inv, B, nullptr);
    plain(p_fci, R, FC, Inv, nullptr);
    plain(p_sch, R, SC, H, nullptr);
    // metric(): S X, then the blocks l <= k of X^T (S C + S X) (the sum lies in FC) and of (S C)^T X
    plain(p_sx, SX, S, X, nullptr);
    {
        const auto upper = [&](Product& p, const Mat& a, const Mat& b) {
            std::vector<float*> out(G.row.size());
            Terms t(G.row.size());
            std::vector<int> in_b(nb);
            for (int k = 0; k < nb; ++k) {
                std::fill(in_b.begin(), in_b.end(), -1);
                for (int j = b.first[k]; j < b.first[k + 1]; ++j) in_b[b.row[j]] = j;
                for (int o = G.first[k]; o < G.first[k + 1]; ++o) {
                    const int l = G.row[o];
                    out[o] = G.at(o);
                    if (l > k) continue;
                    for (int i = a.first[l]; i < a.first[l + 1]; ++i)
                        if (in_b[a.row[i]] >= 0) t[o].push_back({ a.at(i), b.at(in_b[a.row[i]]) });
                }
            }
            p.build(out, t);
        };
        upper(p_xsc, X, FC);
        upper(p_scx, SC, X);
    }
    {
        std::vector<float*> out(G.row.size());
        Terms t(G.row.size());
        std::vector<int> in_fc(nb);
        for (int k = 0; k < nb; ++k) {
            std::fill(in_fc.begin(), in_fc.end(), -1);
            for (int j = FC.first[k]; j < FC.first[k + 1]; ++j) in_fc[FC.row[j]] = j;
            for (int o = G.first[k]; o < G.first[k + 1]; ++o) {
                const int l = G.row[o];
                out[o] = G.at(o);
                if (l > k) continue;
                for (int i = C.first[l]; i < C.first[l + 1]; ++i)
                    if (in_fc[C.row[i]] >= 0) t[o].push_back({ C.at(i), FC.at(in_fc[C.row[i]]) });
            }
        }
        p_cfc.build(out, t);
    }

    // update(): V <- -E (1 + V) twice, E in H, from Inv = -E over G to Inv
    plain(p_ev, G, H, Inv, nullptr);
    plain(p_ew, Inv, H, G, nullptr);

#ifndef USE_SYCL
    {
        // integral blocks with row <= column: the first tiles of every column
        m_up_first.assign(1, 0); m_up_row.clear();
        for (int c = 0; c < nb; ++c) {
            for (int i = m_ints_first[c]; i < m_ints_first[c + 1]; ++i)
                if (m_ints_row[i] <= c) m_up_row.push_back(m_ints_row[i]);
            m_up_first.push_back(static_cast<int>(m_up_row.size()));
        }
        // across[c]: the orbitals l with rows in block c, and the place of that tile
        std::vector<std::vector<std::pair<int, int>>> across(nb);
        for (int l = 0; l < nb; ++l)
            for (int i = X.first[l]; i < X.first[l + 1]; ++i) across[X.row[i]].push_back({ l, i });
        m_row_first.assign(1, 0); m_row_row.clear();
        std::vector<char> on(nb);
        for (int c = 0; c < nb; ++c) {
            std::fill(on.begin(), on.end(), 0);
            for (const auto& [l, i] : across[c])
                for (int o = G.first[l]; o < G.first[l + 1]; ++o) on[G.row[o]] = 1;
            for (int k = 0; k < nb; ++k) if (on[k]) m_row_row.push_back(k);
            m_row_first.push_back(static_cast<int>(m_row_row.size()));
        }
    }
#endif

    // preconditioner: T(q, k) = sum_a U(a, q)^T R(a, k) for (q, k) in near; Z(a, k) += U(a, q) T(q, k)
    std::vector<float*> out_t(T.row.size()), out_z(Z.row.size());
    Terms to_t(T.row.size()), to_z(Z.row.size());
    std::vector<int> in_near(nb);
    for (int k = 0; k < nb; ++k) {
        std::fill(in_near.begin(), in_near.end(), -1);
        for (int i = X.first[k]; i < X.first[k + 1]; ++i) { in_near[X.row[i]] = i; out_z[i] = Z.at(i); out_t[i] = T.at(i); }
        for (int o = X.first[k]; o < X.first[k + 1]; ++o) {
            const int q = X.row[o];
            for (int i = U.first[q]; i < U.first[q + 1]; ++i) {
                const int n = in_near[U.row[i]];
                if (n < 0) continue;
                to_t[o].push_back({ U.at(i), R.at(n) });
                to_z[n].push_back({ U.at(i), T.at(o) });
            }
        }
    }
    p_ur.build(out_t, to_t);
    p_ut.build(out_z, to_z);
}

#ifndef USE_SYCL
/// The block products of density(), once per geometry, after products(): row(k, c) = sum_l W(k, l) B(c, l)^T, then
/// P(b, c) = sum_k A(b, k) row(k, c) for b <= c.
void LocalCgCuda::densityProducts(int nb, int na, int no)
{
    using Lists = std::vector<std::vector<std::pair<const float*, const float*>>>;
    std::vector<std::vector<std::pair<int, int>>> across(nb);
    for (int l = 0; l < nb; ++l)
        for (int i = X.first[l]; i < X.first[l + 1]; ++i) across[X.row[i]].push_back({ l, i });
    const std::size_t rows = m_row_row.size();
    std::vector<float*> out1(rows), out2(rows);
    Lists r1(rows), r2(rows), r3(rows);
    std::vector<int> at(nb, -1);
    for (int c = 0; c < nb; ++c) {
        std::fill(at.begin(), at.end(), -1);
        for (int o = m_row_first[c]; o < m_row_first[c + 1]; ++o) { at[m_row_row[o]] = o; out1[o] = Row1.at(o); out2[o] = Row2.at(o); }
        for (const auto& [l, i] : across[c])
            for (int o = G.first[l]; o < G.first[l + 1]; ++o) {
                const int k = G.row[o], t = at[k], w = G.find(l, k);   // W(k, l): tile k of column l; its pair (l, k) is in the pattern too
                if (w < 0) continue;
                r1[t].push_back({ Inv.at(o), AD.at(i) });
                r2[t].push_back({ Inv.at(o), Z.at(i) });
                r3[t].push_back({ H.at(o), C.at(i) });
            }
    }
    const std::size_t up = m_up_row.size();
    std::vector<float*> outp(up);
    Lists p1(up), p2(up);
    std::vector<Mirror> sym;
    for (int c = 0; c < nb; ++c) {
        std::fill(at.begin(), at.end(), -1);
        for (int o = m_row_first[c]; o < m_row_first[c + 1]; ++o) at[m_row_row[o]] = o;
        for (int u = m_up_first[c]; u < m_up_first[c + 1]; ++u) {
            const int b = m_up_row[u];
            outp[u] = dP.at(u);
            if (b == c) sym.push_back({ static_cast<long long>(dP.tile() * u), static_cast<long long>(dP.tile() * u) });
            for (const auto& [k, i] : across[b]) {
                if (at[k] < 0) continue;
                p1[u].push_back({ Z.at(i), Row1.at(at[k]) });
                p2[u].push_back({ C.at(i), Row2.at(at[k]) });
            }
        }
    }
    p_r1.build(out1, r1);
    p_r2.build(out2, r2);
    p_r3.build(out2, r3);
    p_p1.build(outp, p1);
    p_p2.build(outp, p2);
    m_syms = static_cast<int>(sym.size());
    m_sym_list = sym;
}
#endif

/// R = S C Inv G Inv - F C Inv and the diagonal of G = C^T F C (to m_gdiag).
bool LocalCgCuda::residual(int nb, int na, int no)
{
    for (Mat* m : { &FC, &G, &B, &H, &R }) cudaMemset(m->data.p, 0, m->size() * sizeof(float));
    if (!p_fc.run(m_blas, false, na, no, na, na, na, 1.0f) || !p_cfc.run(m_blas, true, no, no, na, na, na, 1.0f)) return false;
    k_local_mirror<<<m_mirrors, kThreads>>>(static_cast<const Mirror*>(m_mirror.p), G.data.f(), no);
    k_local_diag<<<nb, kThreads>>>(static_cast<const long long*>(m_diag.p), G.data.f(), static_cast<float*>(m_g.p), no);
    m_gdiag.resize(static_cast<std::size_t>(nb) * no);
    cudaMemcpy(m_gdiag.data(), m_g.p, m_gdiag.size() * sizeof(float), cudaMemcpyDeviceToHost);
    return p_gi.run(m_blas, false, no, no, no, no, no, 1.0f)
        && p_ib.run(m_blas, false, no, no, no, no, no, 1.0f)
        && p_fci.run(m_blas, false, na, no, no, na, no, -1.0f)
        && p_sch.run(m_blas, false, na, no, no, na, no, 1.0f);
}

/// SX = S X and dE = X^T (S C + S X) + (S C)^T X (to G), with the S C the residual was made from. FC and G are free after
/// the steps. Claude Generated.
bool LocalCgCuda::metric(int na, int no)
{
    cudaMemset(SX.data.p, 0, SX.size() * sizeof(float));
    cudaMemset(G.data.p, 0, G.size() * sizeof(float));
    if (!p_sx.run(m_blas, false, na, no, na, na, na, 1.0f)) return false;
    k_local_sum<<<grid(SX.size()), kThreads>>>(FC.data.f(), SC.data.f(), SX.data.f(), SX.size());
    if (!p_xsc.run(m_blas, true, no, no, na, na, na, 1.0f) || !p_scx.run(m_blas, true, no, no, na, na, na, 1.0f)) return false;
    k_local_mirror<<<m_mirrors, kThreads>>>(static_cast<const Mirror*>(m_mirror.p), G.data.f(), no);
    return true;
}

/// The state of the reference plus X: S C and E = C^T S C - 1 in FP64 from the FP32 change of metric(), then Inv = (1 + E)^-1 - 1
/// as in LocalDensity::Impl::invert. Needs nothing of the conjugate gradients any more: G, H and Inv are overwritten. Claude Generated.
bool LocalCgCuda::update(int na, int no, double& emax)
{
    if (!metric(na, no)) return false;
    k_local_add<<<grid(SCcur.size()), kThreads>>>(SCcur.d(), SCref.d(), SX.data.f(), SCcur.size());
    k_local_add<<<grid(Ecur.size()), kThreads>>>(Ecur.d(), Eref.d(), G.data.f(), Ecur.size());
    k_local_absmax<<<kParts, kThreads>>>(Ecur.d(), Ecur.size(), kParts, static_cast<double*>(m_dot.p));
    m_sum.resize(kParts);
    cudaMemcpy(m_sum.data(), m_dot.p, kParts * sizeof(double), cudaMemcpyDeviceToHost);
    emax = *std::max_element(m_sum.begin(), m_sum.end());
    k_local_float<<<grid(H.size()), kThreads>>>(H.data.f(), Ecur.d(), 1.0f, H.size());
    k_local_float<<<grid(Inv.size()), kThreads>>>(Inv.data.f(), Ecur.d(), -1.0f, Inv.size());
    k_local_float<<<grid(G.size()), kThreads>>>(G.data.f(), Ecur.d(), -1.0f, G.size());
    if (!p_ev.run(m_blas, false, no, no, no, no, no, -1.0f)) return false;
    k_local_float<<<grid(Inv.size()), kThreads>>>(Inv.data.f(), Ecur.d(), -1.0f, Inv.size());
    return p_ew.run(m_blas, false, no, no, no, no, no, -1.0f);
}

#ifndef USE_SYCL
/// P += 2 [ (C_new Inv_new C_new^T) - (C_last Inv_last C_last^T) ] on the blocks with row <= column, all in FP32 but the sum:
/// with DC = X - X0, C_new = C + X, C_last = C + X0 (C: reference), Inv_new = 1 + V and dV = V - Vlast this is
/// DC (Inv_new C_new^T) + C_last (Inv_new DC^T + dV C_last^T). DC is small, so FP32 is enough. Overwrites C, AD, Z, Inv, H.
/// Claude Generated.
bool LocalCgCuda::density(int nb, int na, int no, bool with_x0)
{
    const std::size_t n = X.size();
    k_local_sum<<<grid(n), kThreads>>>(AD.data.f(), C.data.f(), X.data.f(), n);              // C_new
    if (with_x0) {
        k_local_plus<<<grid(n), kThreads>>>(Z.data.f(), X.data.f(), X0m.data.f(), -1.0f, n);  // DC
        k_local_sum<<<grid(n), kThreads>>>(C.data.f(), C.data.f(), X0m.data.f(), n);          // C_last
    } else cudaMemcpy(Z.data.p, X.data.p, n * sizeof(float), cudaMemcpyDeviceToDevice);
    k_local_plus<<<grid(H.size()), kThreads>>>(H.data.f(), Inv.data.f(), Vlast.data.f(), -1.0f, H.size());   // dV
    cudaMemcpy(Vlast.data.p, Inv.data.p, Inv.size() * sizeof(float), cudaMemcpyDeviceToDevice);
    k_local_unit<<<nb, kThreads>>>(static_cast<const long long*>(m_unit.p), Inv.data.f(), no);               // Inv_new
    for (Mat* m : { &Row1, &Row2, &dP }) cudaMemset(m->data.p, 0, m->size() * sizeof(float));
    if (!p_r1.run(m_blas, false, no, na, no, no, na, 1.0f, true) || !p_r2.run(m_blas, false, no, na, no, no, na, 1.0f, true)
        || !p_r3.run(m_blas, false, no, na, no, no, na, 1.0f, true)) return false;
    if (!p_p1.run(m_blas, false, na, na, no, na, no, 2.0f) || !p_p2.run(m_blas, false, na, na, no, na, no, 2.0f)) return false;
    k_local_mirror<<<m_syms, kThreads>>>(static_cast<const Mirror*>(m_sym.p), dP.data.f(), na);
    k_local_add<<<grid(Pd.size()), kThreads>>>(Pd.d(), Pd.d(), dP.data.f(), Pd.size());
    return true;
}
#endif

bool LocalCgCuda::apply(int na, int no)
{
    cudaMemset(AD.data.p, 0, AD.size() * sizeof(float));
    cudaMemset(SX.data.p, 0, SX.size() * sizeof(float));
    cudaMemset(B.data.p, 0, B.size() * sizeof(float));
    return p_fd.run(m_blas, false, na, no, na, na, na, 1.0f)
        && p_sd.run(m_blas, false, na, no, na, na, na, 1.0f)
        && p_scd.run(m_blas, true, no, no, na, na, na, 1.0f)
        && p_sxg.run(m_blas, false, na, no, no, na, no, -1.0f)
        && p_scb.run(m_blas, false, na, no, no, na, no, static_cast<float>(m_shift));
}

bool LocalCgCuda::precondition(int na, int no)
{
    cudaMemset(T.data.p, 0, T.size() * sizeof(float));
    cudaMemset(Z.data.p, 0, Z.size() * sizeof(float));
    if (!p_ur.run(m_blas, true, na, no, na, na, na, 1.0f)) return false;
    k_local_scale<<<grid(T.size()), kThreads>>>(T.data.f(), inv.data.f(), T.size());
    return p_ut.run(m_blas, false, na, no, na, na, na, 1.0f);
}

double LocalCgCuda::dot(const Mat& a, const Mat& b)
{
    k_local_dot<<<kParts, kThreads>>>(a.data.f(), b.data.f(), a.size(), kParts, static_cast<double*>(m_dot.p));
    m_sum.resize(kParts);
    cudaMemcpy(m_sum.data(), m_dot.p, kParts * sizeof(double), cudaMemcpyDeviceToHost);
    double s = 0.0;
    for (double v : m_sum) s += v;
    return s;
}

bool LocalCgCuda::solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len)
{
    auto refuse = [&](const char* what) {
        const cudaError_t e = cudaGetLastError();
        std::snprintf(why, why_len, "%s (%s)", what, cudaGetErrorString(e));
        return false;
    };
    if (!m_blas && cublasCreate(&m_blas) != CUBLAS_STATUS_SUCCESS) { m_blas = nullptr; return refuse("no cuBLAS handle"); }
    const int nb = in.nb;
    int na = 1, no = 1;
    for (int k = 0; k < nb; ++k) { na = std::max(na, in.nao[k]); no = std::max(no, in.no[k]); }
    m_shift = in.shift;
    static const bool trace = std::getenv("CURCUMA_LOCAL_TRACE") != nullptr;
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) {
        if (!trace) return;
        cudaDeviceSynchronize();
        const auto t = std::chrono::steady_clock::now();
        std::fprintf(stderr, "LOCALDEV %8.2f ms  %s\n", std::chrono::duration<double, std::milli>(t - t0).count(), what);
        t0 = t;
    };
    const bool have_S = in.S_id && in.S_id == m_S_id, have_U = in.U_id && in.U_id == m_U_id;
    const bool resident = in.state_id != 0, have_state = resident && in.state_id == m_state;
    const bool dens = resident && out.P;
    const bool have_P = have_state && in.state_id == m_P_state, have_lists = in.S_id && in.S_id == m_P_lists;
    m_P_state = 0;
    m_S_id = m_U_id = m_state = 0;   // until the upload has happened
    bool ok = F.shape(nb, in.ints, na, na) && S.shape(nb, in.ints, na, na) && G.shape(nb, in.oo, no, no)
        && SC.shape(nb, in.wide, na, no) && SX.shape(nb, in.wide, na, no) && B.shape(nb, in.meet, no, no)
        && U.shape(nb, in.guess, na, na) && FC.shape(nb, in.wide, na, no) && Inv.shape(nb, in.oo, no, no) && H.shape(nb, in.oo, no, no)
        && m_dot.need(kParts * sizeof(double)) && m_g.need(static_cast<std::size_t>(nb) * no * sizeof(float));
    if (resident) {
        for (Mat* m : { &SCref, &SCcur }) ok = ok && m->shape(nb, in.wide, na, no, sizeof(double));
        for (Mat* m : { &Eref, &Ecur }) ok = ok && m->shape(nb, in.oo, no, no, sizeof(double));
    }
    for (Mat* m : { &X, &R, &Z, &D, &AD, &T, &inv, &C }) ok = ok && m->shape(nb, in.near, na, no);
    if (!ok) return refuse("not enough device memory for the blocks");
    m_ints_first.assign(in.ints.first, in.ints.first + nb + 1);
    m_ints_row.assign(in.ints.row, in.ints.row + in.ints.first[nb]);
    auto up = [&](const Mat& m, const float* const* col, const int* nr, const int* nc) { return transfer<float>(m, nb, col, nullptr, nr, nc); };
    ok = up(F, in.F, in.nao, in.nao) && (have_S || up(S, in.S, in.nao, in.nao)) && (have_U || up(U, in.U, in.nao, in.nao));
    if (!resident) ok = ok && up(SC, in.SC, in.nao, in.no);
    else {
        if (!have_state) {
            if (!in.SC64 || !in.E) return refuse("the device has lost the state of the orbitals");
            ok = ok && transfer<double>(SCref, nb, in.SC64, nullptr, in.nao, in.no) && transfer<double>(Eref, nb, in.E, nullptr, in.no, in.no);
        } else if (in.take) {   // the state made by the last call becomes the reference
            std::swap(SCref.data.p, SCcur.data.p); std::swap(SCref.data.cap, SCcur.data.cap);
            std::swap(Eref.data.p, Ecur.data.p); std::swap(Eref.data.cap, Ecur.data.cap);
        }
        if (ok) k_local_float<<<grid(SC.size()), kThreads>>>(SC.data.f(), SCref.d(), 1.0f, SC.size());
    }
    if (in.C) ok = ok && up(C, in.C, in.nao, in.no) && up(Inv, in.Inv, in.no, in.no);
    else ok = ok && up(G, in.G, in.no, in.no) && up(R, in.R, in.nao, in.no);
    if (ok && in.X0) {
        ok = X0m.shape(nb, in.near, na, no) && up(X0m, in.X0, in.nao, in.no);
        if (ok) cudaMemcpy(D.data.p, X0m.data.p, X0m.size() * sizeof(float), cudaMemcpyDeviceToDevice);
    }
    if (!ok) return refuse("upload failed");
    lap("pack and upload");
    if (!have_S) {   // patterns, and with them the lists, are those of one geometry
        products(nb);
        for (Product* p : { &p_fd, &p_sd, &p_scd, &p_sxg, &p_scb, &p_ur, &p_ut, &p_fc, &p_cfc, &p_gi, &p_ib, &p_fci, &p_sch, &p_sx, &p_xsc, &p_scx, &p_ev, &p_ew })
            if (!p->upload()) return refuse("not enough device memory for the block lists");
        {
            std::vector<Mirror> mirror;
            std::vector<long long> diag(nb);
            for (int k = 0; k < nb; ++k)
                for (int o = G.first[k]; o < G.first[k + 1]; ++o) {
                    const int l = G.row[o];
                    if (l < k) continue;
                    const long long at = static_cast<long long>(G.tile() * o);
                    if (l == k) { diag[k] = at; mirror.push_back({ at, at }); }
                    else mirror.push_back({ at, static_cast<long long>(G.tile() * G.find(k, l)) });
                }
            m_mirrors = static_cast<int>(mirror.size());
            if (!m_mirror.need(mirror.size() * sizeof(Mirror)) || !m_diag.need(nb * sizeof(long long))) return refuse("not enough device memory for the block lists");
            cudaMemcpy(m_mirror.p, mirror.data(), mirror.size() * sizeof(Mirror), cudaMemcpyHostToDevice);
            cudaMemcpy(m_diag.p, diag.data(), nb * sizeof(long long), cudaMemcpyHostToDevice);
        }
    }
#ifndef USE_SYCL
    if (dens && !have_lists) {
        m_P_lists = 0;
        const LocalCgPattern up_pattern { m_up_first.data(), m_up_row.data() }, row_pattern { m_row_first.data(), m_row_row.data() };
        ok = Vlast.shape(nb, in.oo, no, no) && Row1.shape(nb, row_pattern, no, na) && Row2.shape(nb, row_pattern, no, na)
            && dP.shape(nb, up_pattern, na, na) && Pd.shape(nb, up_pattern, na, na, sizeof(double)) && m_unit.need(nb * sizeof(long long));
        if (!ok) return refuse("not enough device memory for the density");
        densityProducts(nb, na, no);
        for (Product* p : { &p_r1, &p_r2, &p_r3, &p_p1, &p_p2 })
            if (!p->upload()) return refuse("not enough device memory for the block lists");
        if (!m_sym.need(m_sym_list.size() * sizeof(Mirror))) return refuse("not enough device memory for the block lists");
        cudaMemcpy(m_sym.p, m_sym_list.data(), m_sym_list.size() * sizeof(Mirror), cudaMemcpyHostToDevice);
        std::vector<long long> unit(nb);
        for (int k = 0; k < nb; ++k) unit[k] = static_cast<long long>(Inv.tile() * Inv.find(k, k));
        cudaMemcpy(m_unit.p, unit.data(), nb * sizeof(long long), cudaMemcpyHostToDevice);
        m_P_lists = in.S_id;
    }
    if (dens && !have_P) {
        if (!in.P || !in.Vlast) return refuse("the device has lost the density");
        if (!transfer<double>(Pd, nb, in.P, nullptr, in.nao, in.nao) || !up(Vlast, in.Vlast, in.no, in.no)) return refuse("upload failed");
    }
#endif
    lap("block lists");
#ifdef USE_SYCL
    // the lists stay for a geometry, the tiles behind them (S C, C, U) do not: transpose them again
    for (Product* p : { &p_scd, &p_cfc, &p_ur, &p_xsc, &p_scx }) p->turned = false;
#endif
    if (in.C && !residual(nb, na, no)) return refuse("block product failed");
    m_S_id = in.S_id; m_U_id = in.U_id;
    lap("residual");
    // divisor of the preconditioner: (virtual, occupied) pairs of the pieces; T(q, k) has the functions of block q as rows
    m_stage.assign(inv.size(), 1.0f);
    for (int k = 0; k < nb; ++k)
        for (int i = inv.first[k]; i < inv.first[k + 1]; ++i) {
            const int q = inv.row[i];
            float* t = m_stage.data() + inv.tile() * i;
            for (int j = 0; j < in.no[k]; ++j) {
                const double g = in.C ? m_gdiag[static_cast<std::size_t>(k) * no + j] : in.g[k][j];
                for (int v = 0; v < in.nao[q]; ++v)
                    t[static_cast<std::size_t>(j) * na + v] = 1.0f / static_cast<float>(v < in.no[q] ? in.shift : std::max(0.1, in.level[q][v] - g));
            }
        }
    cudaMemcpy(inv.data.p, m_stage.data(), inv.size() * sizeof(float), cudaMemcpyHostToDevice);

    const std::size_t n = X.size();
    cudaMemset(X.data.p, 0, n * sizeof(float));
    if (in.X0) {   // start with the correction of the step before
        if (!apply(na, no)) return refuse("block product failed");
        k_local_axpy<<<grid(n), kThreads>>>(X.data.f(), D.data.f(), R.data.f(), AD.data.f(), 1.0f, n);
    }
    if (!precondition(na, no)) return refuse("block product failed");
    cudaMemcpy(D.data.p, Z.data.p, n * sizeof(float), cudaMemcpyDeviceToDevice);
    double rz = dot(R, Z);
    out.r0 = rz;
    out.positive = true;
    int it = 0;
    for (; it < in.max_steps && rz > in.accuracy * in.accuracy * out.r0 && rz > in.floor; ++it) {
        if (!apply(na, no)) return refuse("block product failed");
        const double dad = dot(D, AD);
        if (!(dad > 0.0)) { out.positive = false; break; }
        k_local_axpy<<<grid(n), kThreads>>>(X.data.f(), D.data.f(), R.data.f(), AD.data.f(), static_cast<float>(rz / dad), n);
        if (!precondition(na, no)) return refuse("block product failed");
        const double next = dot(R, Z);
        k_local_direction<<<grid(n), kThreads>>>(D.data.f(), Z.data.f(), static_cast<float>(next / rz), n);
        rz = next;
    }
    lap("steps");
    out.steps = it;
    out.rz = rz;
    if (resident) {
        if (!update(na, no, out.emax)) return refuse("block product failed");
        lap("metric");
        if (!transfer<float>(Inv, nb, nullptr, out.V, in.no, in.no)) return refuse("download failed");
    }
#ifndef USE_SYCL
    if (dens && out.emax < in.metric_limit) {
        if (!density(nb, na, no, in.X0 != nullptr)) return refuse("block product failed");
        lap("density");
        if (!transfer<double>(Pd, nb, nullptr, out.P, in.nao, in.nao)) return refuse("download failed");
        out.density = true;
        m_P_state = in.state_id;
    }
#endif
    if (!transfer<float>(X, nb, nullptr, out.X, in.nao, in.no)) return refuse("download failed");
    lap("download");
    if (cudaGetLastError() != cudaSuccess) return refuse("device error");
    m_state = in.state_id;
    return true;
}

} // namespace
} // namespace curcuma::xtb

extern "C" curcuma::xtb::LocalCgDevice* curcuma_cuda_create_xtb_local_cg()
{
    return new curcuma::xtb::LocalCgCuda();
}
