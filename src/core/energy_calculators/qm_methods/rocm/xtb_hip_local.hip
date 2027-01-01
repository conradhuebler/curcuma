/*
 * < Native GFN1/GFN2, localised orbitals: conjugate-gradient steps on an AMD GPU >
 * Copyright (C) 2027 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Jan 2027). HIP port of cuda/xtb_gpu_local.cu: the residual and the loop of
 * LocalDensity::Impl::rotate (xtb_local_density.cpp), residual(), apply(), precondition() and the vector updates in FP32,
 * all data on the device; S, the orbitals of the pieces and the block lists of a geometry stay on the device.
 * Change it together with cuda/xtb_gpu_local.cu and xtb_local_density.cpp.
 * The tiles are padded with zeros to the largest block (NA functions, NO occupied). The block products are an own
 * kernel by default (one launch per product, one work group per 64-row piece of a result tile, up to 96 columns wide,
 * summing all terms of that tile); CURCUMA_LOCAL_HIP_GEMM=rocblas uses rocblas_sgemm_batched in layers as the CUDA
 * file does cuBLAS (slower on an RX 9060 XT: docs/SQM_LOCAL_DENSITY_2026-12.md).
 * CURCUMA_LOCAL_DEVICE_MAX_MB=<n> refuses allocations above n MB in total (test of the CPU fallback).
 */
#include "../xtb_local_device.h"

#include <hip/hip_runtime.h>
#include <rocblas/rocblas.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <vector>

namespace curcuma::xtb {
namespace {

/// Bytes held by all Buf objects and the cap of CURCUMA_LOCAL_DEVICE_MAX_MB (0: none).
std::size_t g_held = 0;
std::size_t cap_bytes()
{
    static const std::size_t c = [] { const char* e = std::getenv("CURCUMA_LOCAL_DEVICE_MAX_MB"); return e ? static_cast<std::size_t>(std::atof(e) * 1048576.0) : std::size_t(0); }();
    return c;
}
bool g_capped = false;   ///< the last refusal came from the cap, not from hipMalloc

struct Buf {
    void* p = nullptr;
    std::size_t cap = 0;
    ~Buf() { release(); }
    void release()
    {
        if (p) { (void)hipFree(p); g_held -= cap; }
        p = nullptr; cap = 0;
    }
    bool need(std::size_t bytes)
    {
        if (bytes <= cap) return true;
        release();
        const std::size_t want = bytes + bytes / 8;
        if (cap_bytes() && g_held + want > cap_bytes()) { g_capped = true; return false; }
        if (hipMalloc(&p, want) != hipSuccess) { (void)hipGetLastError(); p = nullptr; return false; }
        cap = want;
        g_held += cap;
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

constexpr int kSub = 64;   ///< rows of the result piece of one work group of k_hlocal_gemm (columns: 16 W)
constexpr int kDepth = 16; ///< k per step through the shared memory

/// C[t] += f op(A[j]) B[j] for the terms j = start[t] .. start[t + 1] - 1. op(A) is m x k: A column-major with lda rows
/// (transposed: A is k x m with lda rows). B is k x n with ldb rows, C m x n with m rows. 256 threads, 4 x W results each.
template <int W>
__global__ __launch_bounds__(256) void k_hlocal_gemm(const float* const* A, const float* const* B, float* const* C, const int* start,
    int m, int n, int k, int lda, int ldb, float f, int transposed, int pieces_m)
{
    __shared__ float as[kDepth][kSub + 4];
    __shared__ float bs[kDepth][16 * W + 4];
    const int t = blockIdx.x;
    const int r0 = (blockIdx.y % pieces_m) * kSub, c0 = (blockIdx.y / pieces_m) * 16 * W;
    const int tx = threadIdx.x % 16, ty = threadIdx.x / 16;
    float acc[4][W];
#pragma unroll
    for (int u = 0; u < 4; ++u)
#pragma unroll
        for (int w = 0; w < W; ++w) acc[u][w] = 0.0f;
    for (int j = start[t]; j < start[t + 1]; ++j) {
        const float* a = A[j];
        const float* b = B[j];
        for (int kk = 0; kk < k; kk += kDepth) {
#pragma unroll
            for (int l = 0; l < kDepth * kSub / 256; ++l) {
                const int e = threadIdx.x + 256 * l;
                int q, r;   // element (row r0 + r, depth kk + q) of op(A)
                if (transposed) { q = e % kDepth; r = e / kDepth; }
                else { r = e % kSub; q = e / kSub; }
                const int gi = r0 + r, gq = kk + q;
                float v = 0.0f;
                if (gi < m && gq < k) v = transposed ? a[static_cast<long long>(gi) * lda + gq] : a[static_cast<long long>(gq) * lda + gi];
                as[q][r] = v;
            }
#pragma unroll
            for (int l = 0; l < W; ++l) {
                const int e = threadIdx.x + 256 * l;
                const int q2 = e % kDepth, c = e / kDepth;   // element (depth kk + q2, column c0 + c) of B
                const int gc = c0 + c, gq2 = kk + q2;
                bs[q2][c] = (gc < n && gq2 < k) ? b[static_cast<long long>(gc) * ldb + gq2] : 0.0f;
            }
            __syncthreads();
#pragma unroll
            for (int q = 0; q < kDepth; ++q) {
                float av[4], bv[W];
#pragma unroll
                for (int u = 0; u < 4; ++u) av[u] = as[q][tx + 16 * u];
#pragma unroll
                for (int w = 0; w < W; ++w) bv[w] = bs[q][ty + 16 * w];
#pragma unroll
                for (int u = 0; u < 4; ++u)
#pragma unroll
                    for (int w = 0; w < W; ++w) acc[u][w] += av[u] * bv[w];
            }
            __syncthreads();
        }
    }
    float* c = C[t];
#pragma unroll
    for (int u = 0; u < 4; ++u)
#pragma unroll
        for (int w = 0; w < W; ++w) {
            const int gi = r0 + tx + 16 * u, gc = c0 + ty + 16 * w;
            if (gi < m && gc < n) c[static_cast<long long>(gc) * m + gi] += f * acc[u][w];
        }
}

/// Y += f op(A) B: either rocblas_sgemm_batched in layers (one term per result tile and layer) or k_hlocal_gemm.
struct Product {
    static bool own()
    {
        static const bool o = [] { const char* e = std::getenv("CURCUMA_LOCAL_HIP_GEMM"); return !(e && std::strcmp(e, "rocblas") == 0); }();
        return o;
    }
    struct Batch { int first, count; };
    std::vector<Batch> batches;
    std::vector<const float*> a, b;
    std::vector<float*> c;
    std::vector<int> start;   ///< own kernel: terms of result tile t
    Buf da, db, dc, ds;
    void clear() { batches.clear(); a.clear(); b.clear(); c.clear(); start.assign(1, 0); }
    /// terms: per result tile its (A, B) pairs
    void build(const std::vector<float*>& out, const std::vector<std::vector<std::pair<const float*, const float*>>>& terms)
    {
        clear();
        if (own()) {
            for (std::size_t o = 0; o < terms.size(); ++o) {
                if (terms[o].empty()) continue;
                for (const auto& x : terms[o]) { a.push_back(x.first); b.push_back(x.second); }
                c.push_back(out[o]);
                start.push_back(static_cast<int>(a.size()));
            }
            return;
        }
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
        const std::size_t n = std::max<std::size_t>(1, std::max(a.size(), c.size())) * sizeof(float*);
        if (!da.need(n) || !db.need(n) || !dc.need(n) || !ds.need(start.size() * sizeof(int))) return false;
        if (c.empty()) return true;
        bool ok = hipMemcpy(da.p, a.data(), a.size() * sizeof(float*), hipMemcpyHostToDevice) == hipSuccess;
        ok = ok && hipMemcpy(db.p, b.data(), b.size() * sizeof(float*), hipMemcpyHostToDevice) == hipSuccess;
        ok = ok && hipMemcpy(dc.p, c.data(), c.size() * sizeof(float*), hipMemcpyHostToDevice) == hipSuccess;
        if (own()) ok = ok && hipMemcpy(ds.p, start.data(), start.size() * sizeof(int), hipMemcpyHostToDevice) == hipSuccess;
        return ok;
    }
    bool run(rocblas_handle h, bool transposed, int m, int n, int k, int lda, int ldb, float f) const
    {
        if (c.empty()) return true;
        if (own()) {
            // columns per thread: the whole width in one piece up to 96 columns, else pieces of 64
            const int w = n <= 96 ? std::max(2, (n + 15) / 16) : 4;
            const int pm = (m + kSub - 1) / kSub, pn = (n + 16 * w - 1) / (16 * w);
            const dim3 grid(static_cast<unsigned>(c.size()), static_cast<unsigned>(pm * pn));
            const auto* pa = static_cast<const float* const*>(da.p);
            const auto* pb = static_cast<const float* const*>(db.p);
            auto* pc = static_cast<float* const*>(dc.p);
            const auto* ps = static_cast<const int*>(ds.p);
            const int tr = transposed ? 1 : 0;
            switch (w) {
            case 2: hipLaunchKernelGGL(k_hlocal_gemm<2>, grid, dim3(256), 0, 0, pa, pb, pc, ps, m, n, k, lda, ldb, f, tr, pm); break;
            case 3: hipLaunchKernelGGL(k_hlocal_gemm<3>, grid, dim3(256), 0, 0, pa, pb, pc, ps, m, n, k, lda, ldb, f, tr, pm); break;
            case 4: hipLaunchKernelGGL(k_hlocal_gemm<4>, grid, dim3(256), 0, 0, pa, pb, pc, ps, m, n, k, lda, ldb, f, tr, pm); break;
            case 5: hipLaunchKernelGGL(k_hlocal_gemm<5>, grid, dim3(256), 0, 0, pa, pb, pc, ps, m, n, k, lda, ldb, f, tr, pm); break;
            default: hipLaunchKernelGGL(k_hlocal_gemm<6>, grid, dim3(256), 0, 0, pa, pb, pc, ps, m, n, k, lda, ldb, f, tr, pm); break;
            }
            return hipPeekAtLastError() == hipSuccess;
        }
        const float one = 1.0f;
        for (const Batch& x : batches)
            if (rocblas_sgemm_batched(h, transposed ? rocblas_operation_transpose : rocblas_operation_none, rocblas_operation_none, m, n, k, &f,
                    static_cast<const float* const*>(da.p) + x.first, lda, static_cast<const float* const*>(db.p) + x.first, ldb, &one,
                    static_cast<float* const*>(dc.p) + x.first, m, x.count) != rocblas_status_success)
                return false;
        return true;
    }
};

/// Sum of a[i] b[i] in FP64, one partial sum per block of threads.
__global__ void k_hlocal_dot(const float* a, const float* b, std::size_t n, int parts, double* out)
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

__global__ void k_hlocal_axpy(float* x, const float* d, float* r, const float* ad, float a, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x) {
        x[i] += a * d[i];
        r[i] -= a * ad[i];
    }
}

/// d = z + b d
__global__ void k_hlocal_direction(float* d, const float* z, float b, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        d[i] = z[i] + b * d[i];
}

__global__ void k_hlocal_scale(float* t, const float* s, std::size_t n)
{
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += static_cast<std::size_t>(gridDim.x) * blockDim.x)
        t[i] *= s[i];
}

/// Makes the symmetric matrix from its blocks l <= k: dst = src^T, a diagonal block (dst == src) the mean of both triangles.
struct Mirror { long long dst, src; };

__global__ void k_hlocal_mirror(const Mirror* list, float* m, int n)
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
__global__ void k_hlocal_diag(const long long* at, const float* m, float* out, int n)
{
    for (int j = threadIdx.x; j < n; j += blockDim.x)
        out[static_cast<long long>(blockIdx.x) * n + j] = m[at[blockIdx.x] + j * static_cast<long long>(n) + j];
}

/// A block in the host's block column (packed) and in the padded array.
struct Tile { long long raw, padded; int rows, cols; };

__global__ void k_hlocal_pad(const Tile* tiles, const float* raw, float* padded, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows] = raw[t.raw + e];
}

__global__ void k_hlocal_cut(const Tile* tiles, const float* padded, float* raw, int lead)
{
    const Tile t = tiles[blockIdx.x];
    for (int e = threadIdx.x; e < t.rows * t.cols; e += blockDim.x)
        raw[t.raw + e] = padded[t.padded + static_cast<long long>(e / t.rows) * lead + e % t.rows];
}

class LocalCgHip : public LocalCgDevice {
public:
    ~LocalCgHip() override { if (m_blas) rocblas_destroy_handle(m_blas); }
    bool solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len) override;

private:
    static constexpr int kParts = 256, kThreads = 256;
    rocblas_handle m_blas = nullptr;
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

bool LocalCgHip::transfer(const Mat& m, int nb, const float* const* from, float* const* to, const int* nr, const int* nc)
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
    if (hipMemcpy(m_tiles.p, tiles.data(), tiles.size() * sizeof(Tile), hipMemcpyHostToDevice) != hipSuccess) return false;
    const unsigned ntiles = static_cast<unsigned>(tiles.size());
    if (from) {
        for (int k = 0; k < nb; ++k)
            if (base[k + 1] > base[k]) (void)hipMemcpyAsync(m_raw.f() + base[k], from[k], (base[k + 1] - base[k]) * sizeof(float), hipMemcpyHostToDevice, 0);
        (void)hipMemsetAsync(m.data.p, 0, m.size() * sizeof(float), 0);
        hipLaunchKernelGGL(k_hlocal_pad, dim3(ntiles), dim3(kThreads), 0, 0, static_cast<const Tile*>(m_tiles.p), m_raw.f(), m.data.f(), m.rows);
    } else {
        hipLaunchKernelGGL(k_hlocal_cut, dim3(ntiles), dim3(kThreads), 0, 0, static_cast<const Tile*>(m_tiles.p), m.data.f(), m_raw.f(), m.rows);
        for (int k = 0; k < nb; ++k)
            if (base[k + 1] > base[k]) (void)hipMemcpyAsync(to[k], m_raw.f() + base[k], (base[k + 1] - base[k]) * sizeof(float), hipMemcpyDeviceToHost, 0);
        (void)hipDeviceSynchronize();
    }
    return hipPeekAtLastError() == hipSuccess;
}

/// The block products of apply() and precondition(), once per geometry: patterns as in LocalDensity::Impl::multiply.
void LocalCgHip::products(int nb)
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
bool LocalCgHip::residual(int nb, int na, int no)
{
    for (Mat* m : { &FC, &G, &B, &H, &R }) (void)hipMemsetAsync(m->data.p, 0, m->size() * sizeof(float), 0);
    if (!p_fc.run(m_blas, false, na, no, na, na, na, 1.0f) || !p_cfc.run(m_blas, true, no, no, na, na, na, 1.0f)) return false;
    hipLaunchKernelGGL(k_hlocal_mirror, dim3(static_cast<unsigned>(m_mirrors)), dim3(kThreads), 0, 0, static_cast<const Mirror*>(m_mirror.p), G.data.f(), no);
    hipLaunchKernelGGL(k_hlocal_diag, dim3(static_cast<unsigned>(nb)), dim3(kThreads), 0, 0, static_cast<const long long*>(m_diag.p), G.data.f(), static_cast<float*>(m_g.p), no);
    m_gdiag.resize(static_cast<std::size_t>(nb) * no);
    if (hipMemcpy(m_gdiag.data(), m_g.p, m_gdiag.size() * sizeof(float), hipMemcpyDeviceToHost) != hipSuccess) return false;
    return p_gi.run(m_blas, false, no, no, no, no, no, 1.0f)
        && p_ib.run(m_blas, false, no, no, no, no, no, 1.0f)
        && p_fci.run(m_blas, false, na, no, no, na, no, -1.0f)
        && p_sch.run(m_blas, false, na, no, no, na, no, 1.0f);
}

bool LocalCgHip::apply(int na, int no)
{
    (void)hipMemsetAsync(AD.data.p, 0, AD.size() * sizeof(float), 0);
    (void)hipMemsetAsync(SX.data.p, 0, SX.size() * sizeof(float), 0);
    (void)hipMemsetAsync(B.data.p, 0, B.size() * sizeof(float), 0);
    return p_fd.run(m_blas, false, na, no, na, na, na, 1.0f)
        && p_sd.run(m_blas, false, na, no, na, na, na, 1.0f)
        && p_scd.run(m_blas, true, no, no, na, na, na, 1.0f)
        && p_sxg.run(m_blas, false, na, no, no, na, no, -1.0f)
        && p_scb.run(m_blas, false, na, no, no, na, no, static_cast<float>(m_shift));
}

bool LocalCgHip::precondition(int na, int no)
{
    (void)hipMemsetAsync(T.data.p, 0, T.size() * sizeof(float), 0);
    (void)hipMemsetAsync(Z.data.p, 0, Z.size() * sizeof(float), 0);
    if (!p_ur.run(m_blas, true, na, no, na, na, na, 1.0f)) return false;
    hipLaunchKernelGGL(k_hlocal_scale, dim3(grid(T.size())), dim3(kThreads), 0, 0, T.data.f(), inv.data.f(), T.size());
    return p_ut.run(m_blas, false, na, no, na, na, na, 1.0f);
}

double LocalCgHip::dot(const Mat& a, const Mat& b)
{
    hipLaunchKernelGGL(k_hlocal_dot, dim3(kParts), dim3(kThreads), 0, 0, a.data.f(), b.data.f(), a.size(), kParts, static_cast<double*>(m_dot.p));
    m_sum.resize(kParts);
    (void)hipMemcpy(m_sum.data(), m_dot.p, kParts * sizeof(double), hipMemcpyDeviceToHost);
    double s = 0.0;
    for (double v : m_sum) s += v;
    return s;
}

bool LocalCgHip::solve(const LocalCgInput& in, LocalCgOutput& out, char* why, int why_len)
{
    auto refuse = [&](const char* what) {
        const hipError_t e = hipGetLastError();
        if (g_capped) std::snprintf(why, why_len, "%s (above CURCUMA_LOCAL_DEVICE_MAX_MB)", what);
        else std::snprintf(why, why_len, "%s (%s)", what, hipGetErrorString(e));
        g_capped = false;
        m_S_id = m_U_id = 0;
        return false;
    };
    if (!m_blas && rocblas_create_handle(&m_blas) != rocblas_status_success) { m_blas = nullptr; return refuse("no rocBLAS handle"); }
    const int nb = in.nb;
    int na = 1, no = 1;
    for (int k = 0; k < nb; ++k) { na = std::max(na, in.nao[k]); no = std::max(no, in.no[k]); }
    m_shift = in.shift;
    static const bool trace = std::getenv("CURCUMA_LOCAL_TRACE") != nullptr;
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) {
        if (!trace) return;
        (void)hipDeviceSynchronize();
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
    if (trace) std::fprintf(stderr, "LOCALDEV nb %d, NA %d, NO %d, %.1f MB on the device (%s)\n", nb, na, no, g_held / 1048576.0,
        Product::own() ? "own kernel" : "rocBLAS");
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
            if (!m_mirror.need(std::max<std::size_t>(1, mirror.size()) * sizeof(Mirror)) || !m_diag.need(nb * sizeof(long long)))
                return refuse("not enough device memory for the block lists");
            (void)hipMemcpy(m_mirror.p, mirror.data(), mirror.size() * sizeof(Mirror), hipMemcpyHostToDevice);
            (void)hipMemcpy(m_diag.p, diag.data(), nb * sizeof(long long), hipMemcpyHostToDevice);
        }
    }
    lap("block lists");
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
    if (hipMemcpy(inv.data.p, m_stage.data(), inv.size() * sizeof(float), hipMemcpyHostToDevice) != hipSuccess) return refuse("upload failed");

    const std::size_t n = X.size();
    (void)hipMemsetAsync(X.data.p, 0, n * sizeof(float), 0);
    if (in.X0) {   // start with the correction of the step before
        if (!apply(na, no)) return refuse("block product failed");
        hipLaunchKernelGGL(k_hlocal_axpy, dim3(grid(n)), dim3(kThreads), 0, 0, X.data.f(), D.data.f(), R.data.f(), AD.data.f(), 1.0f, n);
    }
    if (!precondition(na, no)) return refuse("block product failed");
    (void)hipMemcpyAsync(D.data.p, Z.data.p, n * sizeof(float), hipMemcpyDeviceToDevice, 0);
    double rz = dot(R, Z);
    out.r0 = rz;
    out.positive = true;
    int it = 0;
    for (; it < in.max_steps && rz > in.accuracy * in.accuracy * out.r0 && rz > in.floor; ++it) {
        if (!apply(na, no)) return refuse("block product failed");
        const double dad = dot(D, AD);
        if (!(dad > 0.0)) { out.positive = false; break; }
        hipLaunchKernelGGL(k_hlocal_axpy, dim3(grid(n)), dim3(kThreads), 0, 0, X.data.f(), D.data.f(), R.data.f(), AD.data.f(), static_cast<float>(rz / dad), n);
        if (!precondition(na, no)) return refuse("block product failed");
        const double next = dot(R, Z);
        hipLaunchKernelGGL(k_hlocal_direction, dim3(grid(n)), dim3(kThreads), 0, 0, D.data.f(), Z.data.f(), static_cast<float>(next / rz), n);
        rz = next;
    }
    lap("steps");
    out.steps = it;
    out.rz = rz;
    if (!transfer(X, nb, nullptr, out.X, in.nao, in.no)) return refuse("download failed");
    lap("download");
    if (hipGetLastError() != hipSuccess) return refuse("device error");
    return true;
}

} // namespace
} // namespace curcuma::xtb

extern "C" curcuma::xtb::LocalCgDevice* curcuma_rocm_create_xtb_local_cg()
{
    return new curcuma::xtb::LocalCgHip();
}
