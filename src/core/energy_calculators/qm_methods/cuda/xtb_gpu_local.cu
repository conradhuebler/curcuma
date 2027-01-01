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
    bool shape(int nb, const LocalCgPattern& p, int r, int c)
    {
        first.assign(p.first, p.first + nb + 1);
        row.assign(p.row, p.row + p.first[nb]);
        rows = r; cols = c;
        return data.need(std::max<std::size_t>(1, size()) * sizeof(float));
    }
    float* at(int i) const { return data.f() + tile() * i; }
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
    bool run(cublasHandle_t h, bool transposed, int m, int n, int k, int lda, int ldb, float f) const
    {
        const float one = 1.0f;
        for (const Batch& x : batches)
            if (cublasSgemmBatched(h, transposed ? CUBLAS_OP_T : CUBLAS_OP_N, CUBLAS_OP_N, m, n, k, &f,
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

/// out[k * n + j] = block(k)(j, j)
__global__ void k_local_diag(const long long* at, const float* m, float* out, int n)
{
    for (int j = threadIdx.x; j < n; j += blockDim.x)
        out[static_cast<long long>(blockIdx.x) * n + j] = m[at[blockIdx.x] + j * static_cast<long long>(n) + j];
}

/// A block in the host's block column (packed) and in the padded array.
struct Tile { long long raw, padded; int rows, cols; };

__global__ void k_local_pad(const Tile* tiles, const float* raw, float* padded, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows] = raw[t.raw + e];
}

__global__ void k_local_cut(const Tile* tiles, const float* padded, float* raw, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        raw[t.raw + e] = padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows];
}

class LocalCgCuda : public LocalCgDevice {
public:
    ~LocalCgCuda() override { if (m_blas) cublasDestroy(m_blas); }
    bool solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len) override;

private:
    static constexpr int kParts = 256, kThreads = 256;
    cublasHandle_t m_blas = nullptr;
    double m_shift = 1.5;
    Mat F, S, G, SC, U, X, R, Z, D, AD, T, W, SX, B, inv, C, Inv, FC, H;
    Product p_fd, p_sd, p_scd, p_sxg, p_scb, p_ur, p_ut, p_fc, p_cfc, p_gi, p_ib, p_fci, p_sch;
    Buf m_dot, m_raw, m_tiles, m_mirror, m_diag, m_g;
    int m_mirrors = 0;
    std::uint64_t m_S_id = 0, m_U_id = 0;
    std::vector<float> m_gdiag;
    std::vector<float> m_stage;
    std::vector<double> m_sum;

    bool transfer(const Mat& m, int nb, const float* const* from, float* const* to, const int* nr, const int* nc);
    void products(int nb);
    bool apply(int na, int no);
    bool residual(int nb, int na, int no);
    bool precondition(int na, int no);
    double dot(const Mat& a, const Mat& b);
    static int grid(std::size_t n) { return static_cast<int>(std::min<std::size_t>(4096, n / kThreads + 1)); }
};

bool LocalCgCuda::transfer(const Mat& m, int nb, const float* const* from, float* const* to, const int* nr, const int* nc)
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
    if (!m_raw.need(std::max<std::size_t>(1, base[nb]) * sizeof(float)) || !m_tiles.need(tiles.size() * sizeof(Tile))) return false;
    cudaMemcpy(m_tiles.p, tiles.data(), tiles.size() * sizeof(Tile), cudaMemcpyHostToDevice);
    const int ntiles = static_cast<int>(tiles.size());
    if (from) {
        for (int k = 0; k < nb; ++k)
            cudaMemcpyAsync(m_raw.f() + base[k], from[k], (base[k + 1] - base[k]) * sizeof(float), cudaMemcpyHostToDevice);
        cudaMemset(m.data.p, 0, m.size() * sizeof(float));
        k_local_pad<<<ntiles, kThreads>>>(static_cast<const Tile*>(m_tiles.p), m_raw.f(), m.data.f(), m.rows);
    } else {
        k_local_cut<<<ntiles, kThreads>>>(static_cast<const Tile*>(m_tiles.p), m.data.f(), m_raw.f(), m.rows);
        for (int k = 0; k < nb; ++k)
            cudaMemcpyAsync(to[k], m_raw.f() + base[k], (base[k + 1] - base[k]) * sizeof(float), cudaMemcpyDeviceToHost);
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
    m_S_id = m_U_id = 0;   // until the upload has happened
    bool ok = F.shape(nb, in.ints, na, na) && S.shape(nb, in.ints, na, na) && G.shape(nb, in.oo, no, no)
        && SC.shape(nb, in.wide, na, no) && SX.shape(nb, in.wide, na, no) && B.shape(nb, in.meet, no, no)
        && U.shape(nb, in.guess, na, na) && FC.shape(nb, in.wide, na, no) && Inv.shape(nb, in.oo, no, no) && H.shape(nb, in.oo, no, no)
        && m_dot.need(kParts * sizeof(double)) && m_g.need(static_cast<std::size_t>(nb) * no * sizeof(float));
    for (Mat* m : { &X, &R, &Z, &D, &AD, &T, &inv, &C }) ok = ok && m->shape(nb, in.near, na, no);
    if (!ok) return refuse("not enough device memory for the blocks");
    auto up = [&](const Mat& m, const float* const* col, const int* nr, const int* nc) { return transfer(m, nb, col, nullptr, nr, nc); };
    ok = up(F, in.F, in.nao, in.nao) && (have_S || up(S, in.S, in.nao, in.nao)) && up(SC, in.SC, in.nao, in.no) && (have_U || up(U, in.U, in.nao, in.nao));
    if (in.C) ok = ok && up(C, in.C, in.nao, in.no) && up(Inv, in.Inv, in.no, in.no);
    else ok = ok && up(G, in.G, in.no, in.no) && up(R, in.R, in.nao, in.no);
    if (ok && in.X0) ok = up(D, in.X0, in.nao, in.no);
    if (!ok) return refuse("upload failed");
    lap("pack and upload");
    if (!have_S) {   // patterns, and with them the lists, are those of one geometry
        products(nb);
        for (Product* p : { &p_fd, &p_sd, &p_scd, &p_sxg, &p_scb, &p_ur, &p_ut, &p_fc, &p_cfc, &p_gi, &p_ib, &p_fci, &p_sch })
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
    lap("block lists");
#ifdef USE_SYCL
    // the lists stay for a geometry, the tiles behind them (S C, C, U) do not: transpose them again
    for (Product* p : { &p_scd, &p_cfc, &p_ur }) p->turned = false;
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
    if (!transfer(X, nb, nullptr, out.X, in.nao, in.no)) return refuse("download failed");
    lap("download");
    if (cudaGetLastError() != cudaSuccess) return refuse("device error");
    return true;
}

} // namespace
} // namespace curcuma::xtb

extern "C" curcuma::xtb::LocalCgDevice* curcuma_cuda_create_xtb_local_cg()
{
    return new curcuma::xtb::LocalCgCuda();
}
