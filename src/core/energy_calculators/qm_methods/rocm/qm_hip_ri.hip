/*
 * < HIP density-fitting (RI-J / RI-JK) contractions of the native QM engine (WP10) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Nov 2026, QM ROCm WP6, docs/QM_ROCM_WP.md): HIP mirror of cuda/qm_gpu_ri.cu.
// Kernel, launch shape, chunking and the order of the library calls are the CUDA ones. Changed: hip* runtime
// names, cuBLAS -> rocBLAS through the qmhip wrappers of qm_hip_common.hiph (createBlas: default math mode,
// atomics off), device name "rocm:<device> (rocBLAS FP64)", namespace qmhip. No __d*_rn, shuffles or atomics
// in the CUDA file. File names in the original description below refer to the CUDA originals.
// Dec 2026 (Claude Generated): also the second entry curcuma_rocm_create_qm_ri_v2 (packed tensor with options and the
// column-compact tensor QmGpuRiCompactHip); -qm.gpu_ri_emulation runs native FP64 here (no rocBLAS FP64 emulation).
//
// Original (CUDA) description, Claude Generated (Oct 2026, WP10). AI-generated, machine-tested.
//
// The fitted 3-index tensor T (nfit x np, np = n(n+1)/2, built on the host by qmri::RIJK::setup) is
// uploaded once per geometry. Row Q of the row-major host array is the PACKED lower triangle of the
// symmetric n x n block T_Q (column m(m+1)/2 + k for m >= k; packed since Oct 2026, half the memory and
// PCIe traffic of the former n^2 layout). As a column-major array the same memory is
// Mp = [T_0, T_1, ...] (np x nfit). The contractions of one J/K build:
//
//   g = Mp^T w                             Dgemv (T)   w = packed weights of P (P_mm, P_mk + P_km)
//   J_p = Mp c                             Dgemv (N)   (c = g for B, J^-1 g in mode j; host unpacks J)
//   K = sum_Q (T_Q V+)(T_Q V+)^T - (T_Q V-)(T_Q V-)^T, per chunk of nq rows:
//       U = full blocks [T_Q0 .. T_Q0+nq-1] (n x nq n)  unpackPairs kernel
//       Y = U^T V (row block q = T_q V)    Dgemm (T)
//       K += X X^T                         Dsyrk (lower), +1 for V+, -1 for V-
//
// V (n x r, column-major) are the eigenvectors of P scaled by sqrt|lambda| or sqrt(2) C_occ. FP64 only.

#include "qm_hip_common.hiph"

#include "../qm_gpu_ri_backend.h"

#include <hip/hip_runtime.h>

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace qmhip {
namespace {

/// U[q][i][j] = T_{Q0+q}[max(i,j)][min(i,j)] from the packed rows (blocks are symmetric, so row- and
/// column-major are the same). One thread per output element, grid-stride. Claude Generated (Oct 2026).
__global__ void unpackPairs(const double* __restrict__ Tp, double* __restrict__ U, int n, long long np, int nq)
{
    const long long n2 = (long long)n * n, total = (long long)nq * n2;
    for (long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x; idx < total; idx += (long long)gridDim.x * blockDim.x) {
        const long long q = idx / n2, rem = idx - q * n2;
        const int i = (int)(rem / n), j = (int)(rem - (long long)i * n);
        const int a = i > j ? i : j, b = i > j ? j : i;
        U[idx] = Tp[q * np + (long long)a * (a + 1) / 2 + b];
    }
}

/// -qm.gpu_ri_emulation on ROCm (Claude Generated, Dec 2026): the cuBLAS FP64 fixed-point emulation of the CUDA path
/// has no rocBLAS counterpart, so every request runs native FP64 (DGEMM/DSYRK). The note names the request the way the
/// CUDA path names a device without emulation support (decideEmulation in cuda/qm_gpu_emulation.cuh).
std::string emulationNote(int request)
{
    if (request == 1) return "native FP64 (FP64 emulation not available on ROCm)";
    if (request == 2) return "native FP64 (auto: FP64 emulation not available on ROCm)";
    return "native FP64";
}

class QmGpuRiHip : public qmint::QMGpuRI {
public:
    /// -qm.gpu_ri_emulation request of the v2 entry: recorded in the name only, the arithmetic stays native FP64.
    /// Claude Generated (Dec 2026).
    void setEmulationRequest(int request) { m_name += ", " + emulationNote(request); }
    ~QmGpuRiHip() override
    {
        for (void* p : m_owned) (void)hipFree(p);
        destroyBlas(m_blas);
    }

    bool init(const double* T, int nfit, int n, int device, std::string& err)
    {
        m_nfit = nfit;
        m_n = n;
        m_np = (long long)n * (n + 1) / 2;
        m_device = device;
        const size_t n2 = (size_t)n * n, np = (size_t)m_np;
        size_t free_b = 0, total_b = 0;
        if (!memInfo(free_b, total_b)) { err = "hipMemGetInfo failed"; return false; }
        const size_t tensor_b = np * (size_t)nfit * sizeof(double);
        // chunk buffers for X and the unpacked blocks U: each at most 512 MB or a fifth of what is left, at least
        // one block (n x n, r <= n); plus 64 MB slack for rocBLAS and the small arrays
        const size_t blk_b = n2 * sizeof(double);
        if (tensor_b + 2 * blk_b + (size_t)64 * 1024 * 1024 > free_b) {
            char b[256];
            std::snprintf(b, sizeof b, "RI tensor %.1f MB (packed) does not fit into %.1f MB free device memory", tensor_b / 1e6,
                          free_b / 1e6);
            err = b;
            return false;
        }
        const size_t left = free_b - tensor_b - (size_t)64 * 1024 * 1024;
        m_xbuf_b = std::max(std::min<size_t>((size_t)512 * 1024 * 1024, left / 5), blk_b);
        m_ubuf_b = m_xbuf_b;
        if (createBlas(m_blas) != rocblas_status_success) { err = "rocblas_create_handle failed"; return false; }
        if (!alloc(&m_T, np * nfit) || !alloc(&m_P, np) || !alloc(&m_J, np) || !alloc(&m_K, n2) || !alloc(&m_g, nfit)
            || !alloc(&m_V, n2) || !alloc(&m_X, m_xbuf_b / sizeof(double)) || !alloc(&m_U, m_ubuf_b / sizeof(double))) {
            err = "device allocation failed";
            return false;
        }
        if (hipMemcpy(m_T, T, tensor_b, hipMemcpyHostToDevice) != hipSuccess) { err = "tensor upload failed"; return false; }
        char b[128];
        std::snprintf(b, sizeof b, "rocm:%d (rocBLAS FP64)", device);
        m_name = b;
        return true;
    }

    std::string name() const override { return m_name; }

    bool contract(const double* w, double* g) override
    {
        const int np = (int)m_np;
        const double one = 1.0, zero = 0.0;
        if (hipMemcpy(m_P, w, sizeof(double) * np, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (gemv(m_blas, OP_T, np, m_nfit, &one, m_T, np, m_P, 1, &zero, m_g, 1) != rocblas_status_success) return false;
        return hipMemcpy(g, m_g, sizeof(double) * m_nfit, hipMemcpyDeviceToHost) == hipSuccess;
    }

    bool coulomb(const double* c, double* J) override
    {
        const int np = (int)m_np;
        const double one = 1.0, zero = 0.0;
        if (hipMemcpy(m_g, c, sizeof(double) * m_nfit, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (gemv(m_blas, OP_N, np, m_nfit, &one, m_T, np, m_g, 1, &zero, m_J, 1) != rocblas_status_success) return false;
        return hipMemcpy(J, m_J, sizeof(double) * np, hipMemcpyDeviceToHost) == hipSuccess;
    }

    bool exchange(const double* V, int r, int npos, double* K) override
    {
        const int n = m_n;
        const size_t n2 = (size_t)n * n;
        if (r > n || r < 0 || npos < 0 || npos > r) return false;
        if (hipMemcpy(m_V, V, sizeof(double) * (size_t)n * r, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (hipMemset(m_K, 0, sizeof(double) * n2) != hipSuccess) return false;
        const double one = 1.0, zero = 0.0;
        // per chunk: unpack the rows once, then the positive columns with +1 and the negative ones with -1
        const int maxcols = std::max(1, std::max(npos, r - npos));
        const int chunk = (int)std::max<size_t>(
            1, std::min({ (size_t)m_nfit, m_xbuf_b / sizeof(double) / ((size_t)n * maxcols), m_ubuf_b / sizeof(double) / n2 }));
        for (int Q0 = 0; Q0 < m_nfit; Q0 += chunk) {
            const int nq = std::min(chunk, m_nfit - Q0);
            const long long total = (long long)nq * (long long)n2;
            const int threads = 256;
            const int blocks = (int)std::min<long long>((total + threads - 1) / threads, 65535LL * 8);
            unpackPairs<<<blocks, threads>>>(m_T + (size_t)Q0 * (size_t)m_np, m_U, n, m_np, nq);
            if (hipGetLastError() != hipSuccess) return false;
            for (int pass = 0; pass < 2; ++pass) {
                const int cols = pass == 0 ? npos : r - npos;
                if (cols == 0) continue;
                const double* Vp = m_V + (size_t)(pass == 0 ? 0 : npos) * n;
                const double alpha = pass == 0 ? 1.0 : -1.0;
                // Y = U^T V (nq n x cols), U = [T_Q0, ...] (n x nq n, column-major, blocks symmetric): row block q
                // of Y is X_q = T_q V. Read as column-major n x (nq cols) the same memory is X = [.. (X_q)_{:,k} ..].
                if (gemm(m_blas, OP_T, OP_N, nq * n, cols, n, &one, m_U, n, Vp, n, &zero, m_X, nq * n) != rocblas_status_success)
                    return false;
                // K += alpha X X^T, X (n x nq*cols)
                if (syrk(m_blas, FILL_LOWER, OP_N, n, nq * cols, &alpha, m_X, n, &one, m_K, n) != rocblas_status_success)
                    return false;
            }
        }
        std::vector<double> Kc(n2);
        if (hipMemcpy(Kc.data(), m_K, sizeof(double) * n2, hipMemcpyDeviceToHost) != hipSuccess) return false;
        // column-major lower triangle -> full symmetric row-major
        for (int j = 0; j < n; ++j)
            for (int i = j; i < n; ++i) {
                const double v = Kc[(size_t)j * n + i];
                K[(size_t)i * n + j] = v;
                K[(size_t)j * n + i] = v;
            }
        return true;
    }

private:
    bool alloc(double** p, size_t count)
    {
        void* q = nullptr;
        if (hipMalloc(&q, sizeof(double) * std::max<size_t>(1, count)) != hipSuccess) return false;
        m_owned.push_back(q);
        *p = static_cast<double*>(q);
        return true;
    }

    int m_nfit = 0, m_n = 0, m_device = 0;
    long long m_np = 0;
    size_t m_xbuf_b = 0, m_ubuf_b = 0;
    rocblas_handle m_blas = nullptr;
    std::vector<void*> m_owned;
    double *m_T = nullptr, *m_P = nullptr, *m_J = nullptr, *m_K = nullptr, *m_g = nullptr, *m_V = nullptr, *m_X = nullptr, *m_U = nullptr;
    std::string m_name = "rocm";
};

// ---------------------------------------------------------------------------------------------------------------------
// Column-compact tensor on the device (Claude Generated, Dec 2026; HIP mirror of QmGpuRiCompactCuda in
// cuda/qm_gpu_ri.cu, -qm.gpu_ri_kernel compact, docs/QM_RI_GPU_2026-11.md). Kernels, block layout, chunking and the
// order of the library calls are the CUDA ones; the rank update is always DSYRK (no FP64 emulation on ROCm).
// The uploaded tensor holds only the stored (non-zero) columns of RIJK's compact tensor, in its kernel order.
//   g = Tc w_c, J_c = Tc^T c        on the stored columns (the host gathers w_c and scatters J_c)
//   K, per chunk of nq fit rows and per row block I = kernel rows [m0, m0 + w) with band columns [lo, lo + k):
//     A_I  (k x nq w)     = B^q(lo + kk, m0 + a)          stageBand (symmetric map kernel pair -> stored column, -1 = 0)
//     Y_I  (nq w x cols)  = A_I^T Vk[lo : lo + k, :]       one DGEMM
//     X(m0 + a, q cols + i) = Y_I(q w + a, i)              scatterBand
//   K += alpha X X^T (dense rank update, DSYRK lower)
// Vk = V in kernel order (permuted on the host per call); K is returned in the caller order (lower triangle read).
// ---------------------------------------------------------------------------------------------------------------------
__global__ void stageBand(const double* __restrict__ Tc, long long nnz, const int* __restrict__ map, int n, int m0, int w,
                          int lo, int k, int nq, double* __restrict__ A)
{
    const long long total = (long long)nq * w * k;
    for (long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x; idx < total; idx += (long long)gridDim.x * blockDim.x) {
        const long long col = idx / k;
        const int kk = (int)(idx - col * k);
        const int q = (int)(col / w), a = (int)(col - (long long)q * w);
        const int c = map[(size_t)(m0 + a) * n + lo + kk];
        A[idx] = c >= 0 ? Tc[(size_t)q * nnz + c] : 0.0;
    }
}

__global__ void scatterBand(const double* __restrict__ Y, double* __restrict__ X, int n, int m0, int w, int nq, int cols)
{
    const long long total = (long long)nq * w * cols;
    for (long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x; idx < total; idx += (long long)gridDim.x * blockDim.x) {
        const int a = (int)(idx % w);
        const long long t = idx / w;
        const int q = (int)(t % nq), i = (int)(t / nq);
        X[(size_t)(m0 + a) + ((size_t)q * cols + i) * (size_t)n] = Y[(size_t)(q * w + a) + (size_t)i * nq * w];
    }
}

int gridFor(long long total)
{
    return (int)std::max<long long>(1, std::min<long long>((total + 255) / 256, 65535LL * 8));
}

class QmGpuRiCompactHip : public qmint::QMGpuRI {
public:
    ~QmGpuRiCompactHip() override
    {
        for (void* p : m_owned) (void)hipFree(p);
        destroyBlas(m_blas);
    }

    bool init(const qmint::QMGpuRISetup& s, int device, std::string& err)
    {
        m_nfit = s.nfit;
        m_n = s.n;
        m_nnz = s.ncols;
        m_device = device;
        const int n = m_n;
        const size_t n2 = (size_t)n * n;
        // symmetric map (kernel order) and the band of every kernel row, both triangles
        std::vector<int> map(n2, -1), lo(n, n), hi(n, 0);
        for (long long c = 0; c < m_nnz; ++c) {
            const int mu = s.col_mu[c], ka = s.col_kappa[c];
            if (mu < 0 || ka < 0 || mu >= n || ka >= n || ka > mu) { err = "invalid compact column table"; return false; }
            map[(size_t)mu * n + ka] = (int)c;
            map[(size_t)ka * n + mu] = (int)c;
            lo[mu] = std::min(lo[mu], ka);
            hi[mu] = std::max(hi[mu], ka + 1);
            lo[ka] = std::min(lo[ka], mu);
            hi[ka] = std::max(hi[ka], mu + 1);
        }
        m_perm.assign(s.perm, s.perm + n);
        m_iperm.assign(n, -1);
        for (int m = 0; m < n; ++m) {
            if (m_perm[m] < 0 || m_perm[m] >= n || m_iperm[m_perm[m]] >= 0) { err = "invalid kernel permutation"; return false; }
            m_iperm[m_perm[m]] = m;
        }
        // rows per band block: default 16 as on CUDA (measured there, not on a ROCm device)
        int w = s.block_rows > 0 ? s.block_rows : 16;
        if (const char* e = std::getenv("CURCUMA_QM_GPU_RI_BLOCK"); e && std::atoi(e) > 0) w = std::atoi(e);  // diagnostic
        double band = 0.0;
        m_max_wk = 1;
        for (int m0 = 0; m0 < n; m0 += w) {
            Block b;
            b.m0 = m0;
            b.w = std::min(w, n - m0);
            int l = n, h = 0;
            for (int mu = m0; mu < m0 + b.w; ++mu) {
                l = std::min(l, lo[mu]);
                h = std::max(h, hi[mu]);
            }
            b.lo = h > l ? l : 0;
            b.k = h > l ? h - l : 0;
            if (b.k == 0) m_has_empty = true;
            band += (double)b.w * b.k;
            m_max_wk = std::max<long long>(m_max_wk, (long long)b.w * b.k);
            m_max_w = std::max(m_max_w, b.w);
            m_blocks.push_back(b);
        }
        m_band = band / (double)n2;
        size_t free_b = 0, total_b = 0;
        if (!memInfo(free_b, total_b)) { err = "hipMemGetInfo failed"; return false; }
        const size_t tensor_b = (size_t)m_nnz * (size_t)m_nfit * sizeof(double);
        const size_t fixed_b = tensor_b + n2 * sizeof(int) + 2 * n2 * sizeof(double) + (size_t)(m_nnz + m_nfit) * sizeof(double) * 2
            + (size_t)256 * 1024 * 1024;  // slack for rocBLAS
        if (fixed_b + ((size_t)m_max_wk + (size_t)n * 2) * sizeof(double) * 4 > free_b) {
            char b[256];
            std::snprintf(b, sizeof b, "RI tensor %.1f MB (column-compact) does not fit into %.1f MB free device memory", tensor_b / 1e6,
                          free_b / 1e6);
            err = b;
            return false;
        }
        m_work_b = std::min<size_t>((size_t)3 << 30, (free_b - fixed_b) / 2);
        if (createBlas(m_blas) != rocblas_status_success) { err = "rocblas_create_handle failed"; return false; }
        if (!alloc((void**)&m_T, tensor_b) || !alloc((void**)&m_map, n2 * sizeof(int)) || !alloc((void**)&m_V, n2 * sizeof(double))
            || !alloc((void**)&m_K, n2 * sizeof(double)) || !alloc((void**)&m_w, (size_t)m_nnz * sizeof(double))
            || !alloc((void**)&m_g, (size_t)m_nfit * sizeof(double)) || !alloc((void**)&m_work, m_work_b)) {
            err = "device allocation failed";
            return false;
        }
        if (hipMemcpy(m_T, s.T, tensor_b, hipMemcpyHostToDevice) != hipSuccess
            || hipMemcpy(m_map, map.data(), n2 * sizeof(int), hipMemcpyHostToDevice) != hipSuccess) {
            err = "tensor upload failed";
            return false;
        }
        char b[256];
        std::snprintf(b, sizeof b, "rocm:%d (rocBLAS, column-compact %.1f %% of the pairs, band %.1f %% of n^2 in %zu blocks of %d rows, %s)",
                      device, 100.0 * (double)m_nnz / ((double)n * (n + 1) / 2.0), 100.0 * m_band, m_blocks.size(), w,
                      emulationNote(s.emulation).c_str());
        m_name = b;
        return true;
    }

    std::string name() const override { return m_name; }

    bool contract(const double* w, double* g) override
    {
        const double one = 1.0, zero = 0.0;
        if (hipMemcpy(m_w, w, sizeof(double) * (size_t)m_nnz, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (gemv(m_blas, OP_T, (int)m_nnz, m_nfit, &one, m_T, (int)m_nnz, m_w, 1, &zero, m_g, 1) != rocblas_status_success) return false;
        return hipMemcpy(g, m_g, sizeof(double) * m_nfit, hipMemcpyDeviceToHost) == hipSuccess;
    }

    bool coulomb(const double* c, double* J) override
    {
        const double one = 1.0, zero = 0.0;
        if (hipMemcpy(m_g, c, sizeof(double) * m_nfit, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (gemv(m_blas, OP_N, (int)m_nnz, m_nfit, &one, m_T, (int)m_nnz, m_g, 1, &zero, m_w, 1) != rocblas_status_success) return false;
        return hipMemcpy(J, m_w, sizeof(double) * (size_t)m_nnz, hipMemcpyDeviceToHost) == hipSuccess;
    }

    bool exchange(const double* V, int r, int npos, double* K) override
    {
        const int n = m_n;
        const size_t n2 = (size_t)n * n;
        if (r > n || r < 0 || npos < 0 || npos > r) return false;
        // V (caller order, n x r column-major) -> kernel order
        std::vector<double> Vk((size_t)n * r);
        for (int i = 0; i < r; ++i)
            for (int mu = 0; mu < n; ++mu) Vk[(size_t)i * n + mu] = V[(size_t)i * n + m_iperm[mu]];
        if (hipMemcpy(m_V, Vk.data(), sizeof(double) * (size_t)n * r, hipMemcpyHostToDevice) != hipSuccess) return false;
        if (hipMemset(m_K, 0, sizeof(double) * n2) != hipSuccess) return false;
        const int maxcols = std::max(1, std::max(npos, r - npos));
        // work arena per fit row: A (max w k), Y (max w cols), X (n cols)
        const size_t per_row = ((size_t)m_max_wk + (size_t)m_max_w * maxcols + (size_t)n * maxcols) * sizeof(double);
        if (per_row > m_work_b) return false;  // not even one fit row fits the work arena: CPU fallback (counted by the caller)
        const int chunk = (int)std::max<size_t>(1, std::min<size_t>((size_t)m_nfit, m_work_b / per_row));
        double* A = static_cast<double*>(m_work);
        double* Y = A + (size_t)chunk * m_max_wk;
        double* X = Y + (size_t)chunk * m_max_w * maxcols;
        const double one = 1.0, zero = 0.0;
        bool ok = true;
        for (int Q0 = 0; ok && Q0 < m_nfit; Q0 += chunk) {
            const int nq = std::min(chunk, m_nfit - Q0);
            const double* Tq = m_T + (size_t)Q0 * (size_t)m_nnz;
            for (int pass = 0; ok && pass < 2; ++pass) {
                const int cols = pass == 0 ? npos : r - npos;
                if (cols == 0) continue;
                const double* Vp = m_V + (size_t)(pass == 0 ? 0 : npos) * n;
                const double alpha = pass == 0 ? 1.0 : -1.0;
                if (m_has_empty && hipMemset(X, 0, sizeof(double) * (size_t)n * nq * cols) != hipSuccess) ok = false;
                for (size_t bi = 0; ok && bi < m_blocks.size(); ++bi) {
                    const Block& b = m_blocks[bi];
                    if (b.k == 0) continue;
                    const long long tot = (long long)nq * b.w * b.k;
                    stageBand<<<gridFor(tot), 256>>>(Tq, m_nnz, m_map, n, b.m0, b.w, b.lo, b.k, nq, A);
                    if (hipGetLastError() != hipSuccess) { ok = false; break; }
                    if (gemm(m_blas, OP_T, OP_N, nq * b.w, cols, b.k, &one, A, b.k, Vp + b.lo, n, &zero, Y, nq * b.w)
                        != rocblas_status_success) { ok = false; break; }
                    const long long tot2 = (long long)nq * b.w * cols;
                    scatterBand<<<gridFor(tot2), 256>>>(Y, X, n, b.m0, b.w, nq, cols);
                    if (hipGetLastError() != hipSuccess) ok = false;
                }
                if (ok) ok = syrk(m_blas, FILL_LOWER, OP_N, n, nq * cols, &alpha, X, n, &one, m_K, n) == rocblas_status_success;
            }
        }
        if (!ok) return false;
        std::vector<double> Kc(n2);
        if (hipMemcpy(Kc.data(), m_K, sizeof(double) * n2, hipMemcpyDeviceToHost) != hipSuccess) return false;
        // kernel-order lower triangle (column-major) -> caller order, full, row-major
        for (int m = 0; m < n; ++m)
            for (int k = 0; k <= m; ++k) {
                const int a = m_perm[m], c = m_perm[k];
                const double v = a >= c ? Kc[(size_t)c * n + a] : Kc[(size_t)a * n + c];
                K[(size_t)m * n + k] = v;
                K[(size_t)k * n + m] = v;
            }
        return true;
    }

private:
    struct Block {
        int m0 = 0, w = 0, lo = 0, k = 0;
    };
    bool alloc(void** p, size_t bytes)
    {
        void* q = nullptr;
        if (hipMalloc(&q, std::max<size_t>(8, bytes)) != hipSuccess) return false;
        m_owned.push_back(q);
        *p = q;
        return true;
    }

    int m_nfit = 0, m_n = 0, m_device = 0, m_max_w = 1;
    long long m_nnz = 0, m_max_wk = 1;
    bool m_has_empty = false;
    double m_band = 0.0;
    size_t m_work_b = 0;
    std::vector<Block> m_blocks;
    std::vector<int> m_perm, m_iperm;
    rocblas_handle m_blas = nullptr;
    std::vector<void*> m_owned;
    double *m_T = nullptr, *m_V = nullptr, *m_K = nullptr, *m_w = nullptr, *m_g = nullptr;
    int* m_map = nullptr;
    void* m_work = nullptr;
    std::string m_name = "rocm";
};

void setWhyRi(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

} // namespace
} // namespace qmhip

// Device RI contractions for the fitted tensor T (nfit x n(n+1)/2 packed, row-major host array), or nullptr
// with a reason. Claude Generated (Oct 2026, WP10; packed layout and entry name since Oct 2026).
// HIP (Nov 2026, WP6): same signature as curcuma_cuda_create_qm_ri_packed.
extern "C" void* curcuma_rocm_create_qm_ri_packed(const double* T, int nfit, int n, int device, char* why, int whylen)
{
    if (!T || nfit <= 0 || n <= 0) { qmhip::setWhyRi(why, whylen, "empty RI tensor"); return nullptr; }
    if (device >= 0 && hipSetDevice(device) != hipSuccess) { qmhip::setWhyRi(why, whylen, "hipSetDevice failed"); return nullptr; }
    auto s = std::make_unique<qmhip::QmGpuRiHip>();
    std::string err;
    if (!s->init(T, nfit, n, device, err)) {
        (void)hipGetLastError();
        qmhip::setWhyRi(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmint::QMGpuRI*>(s.release());
}

// Second RI entry point (Claude Generated, Dec 2026; HIP mirror of curcuma_cuda_create_qm_ri_v2, docs/QM_RI_GPU_2026-11.md):
// packed tensor with options or the column-compact tensor (-qm.gpu_ri_kernel compact), see qmint::QMGpuRISetup. The setup
// is passed with its size so that a plugin built against another layout refuses it. emulation 0/1/2 all run native FP64
// (rocBLAS has no FP64 emulation); the device name says so. nullptr with a reason.
extern "C" void* curcuma_rocm_create_qm_ri_v2(const qmint::QMGpuRISetup* s, int setup_size, int device, char* why, int whylen)
{
    if (!s || setup_size != (int)sizeof(qmint::QMGpuRISetup)) { qmhip::setWhyRi(why, whylen, "RI setup layout differs from the plugin's"); return nullptr; }
    if (!s->T || s->nfit <= 0 || s->n <= 0 || s->ncols <= 0) { qmhip::setWhyRi(why, whylen, "empty RI tensor"); return nullptr; }
    if (device >= 0 && hipSetDevice(device) != hipSuccess) { qmhip::setWhyRi(why, whylen, "hipSetDevice failed"); return nullptr; }
    std::string err;
    if (!s->col_mu) {
        if (s->ncols != (long long)s->n * (s->n + 1) / 2) { qmhip::setWhyRi(why, whylen, "packed RI tensor with a wrong column count"); return nullptr; }
        auto p = std::make_unique<qmhip::QmGpuRiHip>();
        if (!p->init(s->T, s->nfit, s->n, device, err)) {
            (void)hipGetLastError();
            qmhip::setWhyRi(why, whylen, err);
            return nullptr;
        }
        p->setEmulationRequest(s->emulation);
        return static_cast<qmint::QMGpuRI*>(p.release());
    }
    if (!s->col_kappa || !s->perm || s->ncols >= (long long)INT_MAX) { qmhip::setWhyRi(why, whylen, "incomplete compact RI tensor tables"); return nullptr; }
    auto p = std::make_unique<qmhip::QmGpuRiCompactHip>();
    if (!p->init(*s, device, err)) {
        (void)hipGetLastError();
        qmhip::setWhyRi(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmint::QMGpuRI*>(p.release());
}
