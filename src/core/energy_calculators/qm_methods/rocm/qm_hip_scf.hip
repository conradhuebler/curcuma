/*
 * < HIP device-resident RHF/RKS SCF state of the native QM engine (Q-G4) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Nov 2026, QM ROCm WP3, docs/QM_ROCM_WP.md): HIP mirror of cuda/qm_gpu_scf.cu.
// Kernels, launch shapes, reduction order and the sequence of library calls are the CUDA ones. Changed:
//   - hip* runtime names; device name via qmhip::deviceName ("rocm:<name>");
//   - cuBLAS/cuSOLVER -> rocBLAS/rocSOLVER through the wrappers of qm_hip_common.hiph (one rocblas_handle,
//     rocSOLVER has no handle of its own); cusolverDnDsyevd -> rocsolver_dsyevd, which needs a second
//     device array E (n doubles, off-diagonal of the tridiagonal form) and takes its workspace from the
//     handle: init() measures the workspace of every gemm/syrk/syevd call of this class in one size query
//     and hands one user-owned buffer to the handle (qmhip::startWorkspaceQuery ... setWorkspace), so no
//     call allocates inside the loop;
//   - __dadd_rn/__dsub_rn/__dmul_rn -> dadd_rn/dsub_rn/dmul_rn below (same arguments): clang's versions
//     (__clang_hip_math.h, without OCML_BASIC_ROUNDED_OPERATIONS) are plain +, -, * and hipcc contracts by
//     default (-ffp-contract=fast-honor-pragmas), so __dadd_rn(a, __dmul_rn(b, c)) became an FMA (5 v_fma_f64
//     in the gfx1200 ISA of this file). A pragma or macro in this file cannot change that: hipcc includes the
//     header implicitly before the first line. The local helpers are compiled under
//     `#pragma clang fp contract(off)`: 0 v_fma_f64, the "no FMA contraction" of the CUDA kernels;
//   - the handle is destroyed before the device memory (its workspace is one of the buffers).
// The J/K builder is the qmint::QMGpuJK passed to buildFock (WP1/WP2 objects of this plugin, chosen by
// QMEngine::gpuScfJK); V_xc comes from a qmint::QMGpuXC of the same backend (WP5; until then QMEngine runs
// Kohn-Sham in the host loop). Namespace: anonymous (internal linkage, no symbol shared with libcurcuma_cuda.so).
//
// Original (CUDA) description, Claude Generated (Oct 2026, Q-G4 of docs/QM_GPU_ROADMAP.md).
//
// Device side of the resident closed-shell RHF SCF loop. The loop itself (iteration control,
// convergence test, DIIS/ADIIS coefficient solve, incremental-Fock cadence) stays in
// QMEngine::runSCF (qm_scf.cpp), so host and device loop share one driver; this class owns
// the n x n matrices on the device and performs the steps of one iteration on them:
//
//   Fock      F = H + J - 1/2 K              J, K from the device J/K builder (Q-G1..Q-G3),
//                                            full or incremental on P - P_ref
//             KS: F = H + J + V_xc - kx/2 K  V_xc from the device XC object (cuda/qm_gpu_xc.cu), full P (Oct 2026)
//   DIIS      e = X^T (F P S - S P F) X     commutator in the orthonormal basis (Pulay 1982);
//                                            Gram matrix B_ij = <e_i, e_j> and the ADIIS model
//                                            (Hu, Yang, J. Chem. Phys. 132, 054109 (2010)) are
//                                            reduced on the device, solved on the host (m <= 8)
//   eigen     F' = X^T F X,  F' C' = C' eps  rocsolver_dsyevd (CUDA: cusolverDnDsyevd)
//             C = X C'
//   density   P_new = 2 C_occ C_occ^T       rocblas_dsyrk + mirror (exactly symmetric)
//   scalars   ||P_new - P||_F, E = 1/2 Tr(P_new (H + F)), max|e|
//
// rocBLAS works column-major (as cuBLAS). H, S, P, F, J, K are symmetric, so row- and column-major storage
// coincide; X is uploaded transposed (column-major) and C is returned row-major. All
// reductions use a fixed two-stage order (deterministic for a given n). FP64 throughout.

#include "../qm_gpu_scf_backend.h"
#include "qm_hip_common.hiph"

#include <hip/hip_runtime.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kRedBlocks = 120;   // stage-1 blocks per reduction
constexpr int kRedThreads = 256;

// Round-to-nearest FP64 operations that are never fused into an FMA (CUDA: __dadd_rn, __dsub_rn, __dmul_rn).
// The pragma applies to the operations written in this region, including after inlining. Claude Generated (Nov 2026).
#pragma clang fp contract(off)
__device__ inline double dadd_rn(double x, double y) { return x + y; }
__device__ inline double dsub_rn(double x, double y) { return x - y; }
__device__ inline double dmul_rn(double x, double y) { return x * y; }
#pragma clang fp contract(fast)

/// F = (H + J) - 0.5 K and HF = H + F, element-wise; explicit rounding (no FMA contraction),
/// the expression of the host loop (m_H + J_acc - 0.5 * K_acc).
__global__ void fockKernel(const double* __restrict__ H, const double* __restrict__ J, const double* __restrict__ K,
                           double* __restrict__ F, double* __restrict__ HF, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= nn) return;
    const double f = dsub_rn(dadd_rn(H[k], J[k]), dmul_rn(0.5, K[k]));
    F[k] = f;
    HF[k] = dadd_rn(H[k], f);
}

/// Kohn-Sham Fock matrix (Claude Generated, Oct 2026): F = ((H + J) + V) - (kx/2) K (no K term for kx = 0), HF = H + F;
/// the expression of QMEngine::composeFock (m_H + J + V_xc, then F -= (0.5 a_x) K), explicit rounding.
__global__ void fockKSKernel(const double* __restrict__ H, const double* __restrict__ J, const double* __restrict__ K,
                             const double* __restrict__ V, double kx, double* __restrict__ F, double* __restrict__ HF, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= nn) return;
    double f = dadd_rn(dadd_rn(H[k], J[k]), V[k]);
    if (kx != 0.0) f = dsub_rn(f, dmul_rn(0.5 * kx, K[k]));
    F[k] = f;
    HF[k] = dadd_rn(H[k], f);
}

/// C = A - B
__global__ void subKernel(const double* __restrict__ A, const double* __restrict__ B, double* __restrict__ C, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < nn) C[k] = dsub_rn(A[k], B[k]);
}

/// A += B
__global__ void addKernel(double* __restrict__ A, const double* __restrict__ B, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < nn) A[k] = dadd_rn(A[k], B[k]);
}

/// D = T - T^T (column-major n x n)
__global__ void antisymKernel(const double* __restrict__ T, double* __restrict__ D, int n)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)n * n) return;
    const size_t i = k % n, j = k / n;
    D[k] = dsub_rn(T[k], T[i * n + j]);
}

/// Copy the lower triangle (column-major, as written by syrk) to the upper one.
__global__ void mirrorLowerKernel(double* __restrict__ A, int n)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)n * n) return;
    const size_t i = k % n, j = k / n;
    if (i < j) A[k] = A[j + i * n];
}

/// out = sum_i c_i hist[slot_i], summed in the host order (0 + c_0 F_0 + c_1 F_1 + ...).
__global__ void combineKernel(const double* __restrict__ hist, const int* __restrict__ slots,
                              const double* __restrict__ c, int m, double* __restrict__ out, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= nn) return;
    double acc = 0.0;
    for (int i = 0; i < m; ++i) acc = dadd_rn(acc, dmul_rn(c[i], hist[(size_t)slots[i] * nn + k]));
    out[k] = acc;
}

/// P = d P + (1 - d) Pn
__global__ void dampKernel(double* __restrict__ P, const double* __restrict__ Pn, double d, size_t nn)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < nn) P[k] = dadd_rn(dmul_rn(d, P[k]), dmul_rn(1.0 - d, Pn[k]));
}

/// One reduction term: sum_k (A - Aref)_k (B - Bref)_k; a null ref counts as zero.
struct PairSpec {
    const double* A;
    const double* Aref;
    const double* B;
    const double* Bref;
};

__device__ inline void blockSum(double* sh, double v)
{
    sh[threadIdx.x] = v;
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o) sh[threadIdx.x] += sh[threadIdx.x + o];
        __syncthreads();
    }
}

/// Stage 1: partial[p * gridDim.x + b] for pair p = blockIdx.y.
__global__ void pairDotStage1(const PairSpec* __restrict__ specs, size_t nn, double* __restrict__ partial)
{
    __shared__ double sh[kRedThreads];
    const PairSpec s = specs[blockIdx.y];
    double acc = 0.0;
    for (size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x; k < nn; k += (size_t)gridDim.x * blockDim.x) {
        const double a = s.Aref ? dsub_rn(s.A[k], s.Aref[k]) : s.A[k];
        const double b = s.Bref ? dsub_rn(s.B[k], s.Bref[k]) : s.B[k];
        acc = dadd_rn(acc, dmul_rn(a, b));
    }
    blockSum(sh, acc);
    if (threadIdx.x == 0) partial[(size_t)blockIdx.y * gridDim.x + blockIdx.x] = sh[0];
}

/// Stage 2: one block per pair sums its nb partials (fixed order).
__global__ void pairDotStage2(const double* __restrict__ partial, int nb, double* __restrict__ out)
{
    __shared__ double sh[kRedThreads];
    double acc = 0.0;
    for (int b = threadIdx.x; b < nb; b += blockDim.x) acc += partial[(size_t)blockIdx.x * nb + b];
    blockSum(sh, acc);
    if (threadIdx.x == 0) out[blockIdx.x] = sh[0];
}

/// max |A| (two stages; max is order-independent).
__global__ void maxAbsStage1(const double* __restrict__ A, size_t nn, double* __restrict__ partial)
{
    __shared__ double sh[kRedThreads];
    double m = 0.0;
    for (size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x; k < nn; k += (size_t)gridDim.x * blockDim.x)
        m = fmax(m, fabs(A[k]));
    sh[threadIdx.x] = m;
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o) sh[threadIdx.x] = fmax(sh[threadIdx.x], sh[threadIdx.x + o]);
        __syncthreads();
    }
    if (threadIdx.x == 0) partial[blockIdx.x] = sh[0];
}

__global__ void maxStage2(const double* __restrict__ partial, int nb, double* __restrict__ out)
{
    __shared__ double sh[kRedThreads];
    double m = 0.0;
    for (int b = threadIdx.x; b < nb; b += blockDim.x) m = fmax(m, partial[b]);
    sh[threadIdx.x] = m;
    __syncthreads();
    for (int o = blockDim.x / 2; o > 0; o >>= 1) {
        if (threadIdx.x < o) sh[threadIdx.x] = fmax(sh[threadIdx.x], sh[threadIdx.x + o]);
        __syncthreads();
    }
    if (threadIdx.x == 0) out[0] = sh[0];
}

/// A = identity (column-major n x n); used once to warm up rocSOLVER/rocBLAS.
__global__ void identityKernel(double* __restrict__ A, int n)
{
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k < (size_t)n * n) A[k] = (k % n == k / n) ? 1.0 : 0.0;
}

inline unsigned grid1(size_t nn) { return (unsigned)((nn + 255) / 256); }

class QmGpuScfHip final : public qmint::QMGpuSCF {
public:
    ~QmGpuScfHip() override
    {
        qmhip::destroyBlas(m_blas);  // before release(): the handle's workspace is one of the owned buffers
        release();
        for (auto& e : m_ev)
            if (e) (void)hipEventDestroy(e);
    }

    bool init(int n, int device, std::string& why)
    {
        m_n = n;
        if (qmhip::createBlas(m_blas) != rocblas_status_success) { why = "rocblas_create_handle failed"; return false; }
        for (auto& e : m_ev)
            if (hipEventCreate(&e) != hipSuccess) { why = "hipEventCreate failed"; return false; }
        const size_t nn = (size_t)n * n;
        bool ok = alloc(&m_H, nn) && alloc(&m_S, nn) && alloc(&m_X, nn) && alloc(&m_P, nn) && alloc(&m_Pn, nn)
            && alloc(&m_Pref, nn) && alloc(&m_dP, nn) && alloc(&m_J, nn) && alloc(&m_K, nn) && alloc(&m_dJ, nn)
            && alloc(&m_dK, nn) && alloc(&m_F, nn) && alloc(&m_HF, nn) && alloc(&m_Fuse, nn) && alloc(&m_T1, nn)
            && alloc(&m_T2, nn) && alloc(&m_C, nn) && alloc(&m_eps, (size_t)n) && alloc(&m_partial, (size_t)kRedBlocks * 1024)
            && alloc(&m_out, 1024) && alloc(&m_coef, 64) && alloc(&m_info, 1) && alloc(&m_slots, 64)
            && alloc(&m_specs, 1024) && alloc(&m_V, nn) && alloc(&m_E, (size_t)n);
        if (!ok) { why = "device allocation for the resident SCF failed"; return false; }
        // Workspace (CUDA: cusolverDnDsyevd_bufferSize): one size query over every library call of this class,
        // since a user-owned workspace serves all of them (qm_hip_common.hiph, WP3 note).
        {
            const double one = 1.0, two = 2.0, zero = 0.0;
            if (qmhip::startWorkspaceQuery(m_blas) != rocblas_status_success) {
                why = "rocBLAS workspace query failed";
                return false;
            }
            bool q = qmhip::queryOk(qmhip::gemm(m_blas, qmhip::OP_T, qmhip::OP_N, n, n, n, &one, m_X, n, m_T1, n, &zero, m_T2, n))
                && qmhip::queryOk(qmhip::gemm(m_blas, qmhip::OP_N, qmhip::OP_N, n, n, n, &one, m_T2, n, m_X, n, &zero, m_C, n))
                && qmhip::queryOk(qmhip::syrk(m_blas, qmhip::FILL_LOWER, qmhip::OP_N, n, n, &two, m_C, n, &zero, m_Pn, n))
                && qmhip::queryOk(qmhip::syevd(m_blas, qmhip::EIG_VECTOR, qmhip::FILL_LOWER, n, m_T1, n, m_eps, m_E, m_info));
            size_t bytes = 0;
            const bool stopped = qmhip::stopWorkspaceQuery(m_blas, bytes) == rocblas_status_success;
            if (!q || !stopped) { why = "rocBLAS/rocSOLVER workspace query failed"; return false; }
            if (!alloc(&m_work, bytes > 0 ? bytes : 1)) { why = "syevd workspace allocation failed"; return false; }
            m_work_bytes = bytes > 0 ? bytes : 1;
            if (qmhip::setWorkspace(m_blas, m_work, m_work_bytes) != rocblas_status_success) {
                why = "rocblas_set_workspace failed";
                return false;
            }
        }
        // Warm-up: the first rocSOLVER/rocBLAS calls load their kernels lazily; do it here once, so it is
        // accounted as setup, not as SCF time (CUDA: measured ~65 ms for n = 114 on an RTX 5090).
        const size_t nn0 = (size_t)n * n;
        identityKernel<<<grid1(nn0), 256>>>(m_T1, n);
        identityKernel<<<grid1(nn0), 256>>>(m_X, n);
        if (!gemm(qmhip::OP_T, qmhip::OP_N, m_X, m_T1, m_T2) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T2, m_X, m_C)
            || qmhip::syevd(m_blas, qmhip::EIG_VECTOR, qmhip::FILL_LOWER, n, m_T1, n, m_eps, m_E, m_info)
                != rocblas_status_success) {
            why = "rocSOLVER/rocBLAS warm-up failed";
            return false;
        }
        const double two = 2.0, zero = 0.0;
        (void)qmhip::syrk(m_blas, qmhip::FILL_LOWER, qmhip::OP_N, n, n, &two, m_C, n, &zero, m_Pn, n);
        if (hipDeviceSynchronize() != hipSuccess) { why = "warm-up synchronisation failed"; return false; }
        m_name = qmhip::deviceName(device);
        return hipGetLastError() == hipSuccess;
    }

    std::string name() const override { return m_name; }
    int n() const override { return m_n; }

    bool setup(const double* H, const double* S, const double* X, int n_occ, int nslots) override
    {
        const int n = m_n;
        const size_t nn = (size_t)n * n;
        if (n_occ < 0 || n_occ > n || nslots < 1 || nslots > 32) return false;
        m_nocc = n_occ;
        if (nslots != m_nslots) {
            (void)hipFree(m_histF); (void)hipFree(m_histP); (void)hipFree(m_histE);
            m_histF = m_histP = m_histE = nullptr;
            if (hipMalloc(&m_histF, nslots * nn * sizeof(double)) != hipSuccess
                || hipMalloc(&m_histP, nslots * nn * sizeof(double)) != hipSuccess
                || hipMalloc(&m_histE, nslots * nn * sizeof(double)) != hipSuccess) {
                m_nslots = 0;
                return false;
            }
            m_nslots = nslots;
        }
        std::vector<double> Xc(nn);  // row-major host X -> column-major device X
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) Xc[(size_t)j * n + i] = X[(size_t)i * n + j];
        m_t_fock = m_t_diis = m_t_eig = m_t_dens = 0.0;
        m_iters = 0;
        m_nxc = 0;
        return hipMemcpy(m_H, H, nn * sizeof(double), hipMemcpyHostToDevice) == hipSuccess
            && hipMemcpy(m_S, S, nn * sizeof(double), hipMemcpyHostToDevice) == hipSuccess
            && hipMemcpy(m_X, Xc.data(), nn * sizeof(double), hipMemcpyHostToDevice) == hipSuccess;
    }

    bool setKohnSham(qmint::QMGpuXC* xc, double kx) override
    {
        if (xc && xc->nbf() != m_n) return false;
        m_xc = xc;
        m_kx = kx;
        m_exc = 0.0;
        return true;
    }
    double lastExc() const override { return m_exc; }

    bool setDensity(const double* P) override
    {
        m_factor_ok = false;
        return hipMemcpy(m_P, P, (size_t)m_n * m_n * sizeof(double), hipMemcpyHostToDevice) == hipSuccess;
    }

    bool buildFock(qmint::QMGpuJK* jk, bool full) override
    {
        if (!jk || jk->n() != m_n) return false;
        const size_t nn = (size_t)m_n * m_n;
        const auto t0 = std::chrono::steady_clock::now();
        if (full) {
            if (!jk->buildDevice(m_P, m_J, m_K)) return false;
        } else {
            subKernel<<<grid1(nn), 256>>>(m_P, m_Pref, m_dP, nn);
            if (hipGetLastError() != hipSuccess || !jk->buildDevice(m_dP, m_dJ, m_dK)) return false;
            addKernel<<<grid1(nn), 256>>>(m_J, m_dJ, nn);
            addKernel<<<grid1(nn), 256>>>(m_K, m_dK, nn);
        }
        if (hipMemcpyAsync(m_Pref, m_P, nn * sizeof(double), hipMemcpyDeviceToDevice, 0) != hipSuccess) return false;
        if (m_xc) {
            // Kohn-Sham: V_xc always from the full current density (not incremental), as the host loop
            qmint::QMGpuXCScalars sc;
            // Claude Generated (Jan 2027, port of cuda/qm_gpu_scf.cu): m_P = 2 C_occ C_occ^T; the XC object takes the factor
            // only with CURCUMA_QM_GPU_XC_ORB=1 (rocm/qm_hip_xc.hip, default off)
            if (m_factor_ok) m_xc->setOrbitalFactor(m_C, m_nocc, std::sqrt(2.0));
            if (!m_xc->vxcDevice(m_P, m_V, sc)) return false;
            m_exc = sc.ex + sc.ec;
            ++m_nxc;
            fockKSKernel<<<grid1(nn), 256>>>(m_H, m_J, m_K, m_V, m_kx, m_F, m_HF, nn);
        } else {
            fockKernel<<<grid1(nn), 256>>>(m_H, m_J, m_K, m_F, m_HF, nn);
        }
        // J/K builders are synchronous; the few element-wise kernels after them are included
        // in the next synchronising call's time instead of forcing a sync here.
        m_t_fock += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return hipGetLastError() == hipSuccess;
    }

    bool diisPush(int slot, double& max_err) override
    {
        if (slot < 0 || slot >= m_nslots) return false;
        const int n = m_n;
        const size_t nn = (size_t)n * n;
        (void)hipEventRecord(m_ev[0]);
        double* Fs = m_histF + slot * nn;
        double* Ps = m_histP + slot * nn;
        double* Es = m_histE + slot * nn;
        if (hipMemcpyAsync(Fs, m_F, nn * sizeof(double), hipMemcpyDeviceToDevice, 0) != hipSuccess
            || hipMemcpyAsync(Ps, m_P, nn * sizeof(double), hipMemcpyDeviceToDevice, 0) != hipSuccess)
            return false;
        // (F P) S, as the host's F * P * S
        if (!gemm(qmhip::OP_N, qmhip::OP_N, m_F, m_P, m_T1) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T1, m_S, m_T2))
            return false;
        antisymKernel<<<grid1(nn), 256>>>(m_T2, m_T1, n);  // T1 = FPS - (FPS)^T
        // (X^T D) X
        if (!gemm(qmhip::OP_T, qmhip::OP_N, m_X, m_T1, m_T2) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T2, m_X, Es))
            return false;
        maxAbsStage1<<<kRedBlocks, kRedThreads>>>(Es, nn, m_partial);
        maxStage2<<<1, kRedThreads>>>(m_partial, kRedBlocks, m_out);
        (void)hipEventRecord(m_ev[1]);
        if (hipMemcpy(&max_err, m_out, sizeof(double), hipMemcpyDeviceToHost) != hipSuccess) return false;
        accumulate(m_t_diis, 0, 1);
        return hipGetLastError() == hipSuccess;
    }

    bool diisErrorGram(const int* slots, int m, double* B) override
    {
        const size_t nn = (size_t)m_n * m_n;
        std::vector<PairSpec> specs;
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
                specs.push_back({ m_histE + slots[i] * nn, nullptr, m_histE + slots[j] * nn, nullptr });
        std::vector<double> out;
        if (!reducePairs(specs, out, m_t_diis)) return false;
        for (int k = 0; k < m * m; ++k) B[k] = out[k];
        return true;
    }

    bool adiisData(const int* slots, int m, double* a, double* M) override
    {
        const size_t nn = (size_t)m_n * m_n;
        const double* Pn = m_histP + slots[m - 1] * nn;
        const double* Fn = m_histF + slots[m - 1] * nn;
        std::vector<PairSpec> specs;
        for (int i = 0; i < m; ++i) specs.push_back({ m_histP + slots[i] * nn, Pn, Fn, nullptr });
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) specs.push_back({ m_histP + slots[i] * nn, Pn, m_histF + slots[j] * nn, Fn });
        std::vector<double> out;
        if (!reducePairs(specs, out, m_t_diis)) return false;
        for (int i = 0; i < m; ++i) a[i] = out[i];
        for (int k = 0; k < m * m; ++k) M[k] = out[m + k];
        return true;
    }

    bool selectFock(const int* slots, const double* c, int m) override
    {
        const size_t nn = (size_t)m_n * m_n;
        if (m <= 0) return hipMemcpyAsync(m_Fuse, m_F, nn * sizeof(double), hipMemcpyDeviceToDevice, 0) == hipSuccess;
        if (m > 64) return false;
        (void)hipEventRecord(m_ev[0]);
        if (hipMemcpy(m_slots, slots, m * sizeof(int), hipMemcpyHostToDevice) != hipSuccess
            || hipMemcpy(m_coef, c, m * sizeof(double), hipMemcpyHostToDevice) != hipSuccess)
            return false;
        combineKernel<<<grid1(nn), 256>>>(m_histF, m_slots, m_coef, m, m_Fuse, nn);
        (void)hipEventRecord(m_ev[1]);
        m_pending_diis = true;
        return hipGetLastError() == hipSuccess;
    }

    bool solveAndDensity(double& delta_P, double& e_elec) override
    {
        const int n = m_n;
        const size_t nn = (size_t)n * n;
        (void)hipEventRecord(m_ev[2]);
        // F' = (X^T F) X  -> T1 (overwritten by the eigenvectors C')
        if (!gemm(qmhip::OP_T, qmhip::OP_N, m_X, m_Fuse, m_T2) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T2, m_X, m_T1))
            return false;
        (void)hipEventRecord(m_ev[3]);
        if (qmhip::syevd(m_blas, qmhip::EIG_VECTOR, qmhip::FILL_LOWER, n, m_T1, n, m_eps, m_E, m_info)
            != rocblas_status_success)
            return false;
        (void)hipEventRecord(m_ev[4]);
        // C = X C'
        if (!gemm(qmhip::OP_N, qmhip::OP_N, m_X, m_T1, m_C)) return false;
        // P_new = 2 C_occ C_occ^T (lower) + mirror
        (void)hipMemsetAsync(m_Pn, 0, nn * sizeof(double), 0);
        if (m_nocc > 0) {
            const double two = 2.0, zero = 0.0;
            if (qmhip::syrk(m_blas, qmhip::FILL_LOWER, qmhip::OP_N, n, m_nocc, &two, m_C, n, &zero, m_Pn, n)
                != rocblas_status_success)
                return false;
        }
        mirrorLowerKernel<<<grid1(nn), 256>>>(m_Pn, n);
        (void)hipEventRecord(m_ev[5]);
        // ||P_new - P||^2 and Tr(P_new (H + F))
        std::vector<PairSpec> specs = { { m_Pn, m_P, m_Pn, m_P }, { m_Pn, nullptr, m_HF, nullptr } };
        std::vector<double> out;
        double dummy = 0.0;
        if (!reducePairs(specs, out, dummy, /*info=*/true)) return false;
        if (m_last_info != 0) return false;  // syevd did not converge / illegal value
        delta_P = std::sqrt(out[0]);
        e_elec = 0.5 * out[1];
        // all events of this iteration are complete now
        if (m_pending_diis) { accumulate(m_t_diis, 0, 1); m_pending_diis = false; }
        accumulate(m_t_eig, 2, 4);
        accumulate(m_t_dens, 4, 5);
        ++m_iters;
        return true;
    }

    // Claude Generated (Oct 25 2026): E(P) = 1/2 Tr(P (H + F)) and ||e||_F for the convergence test.
    bool scfMeasures(int slot, double& e_elec, double& err_norm) override
    {
        const int n = m_n;
        const size_t nn = (size_t)n * n;
        const double* Es = nullptr;
        if (slot >= 0) {
            if (slot >= m_nslots) return false;
            Es = m_histE + slot * nn;
        } else {
            // no DIIS entry for this build: e = X^T (F P S - S P F) X in T2 (as diisPush)
            if (!gemm(qmhip::OP_N, qmhip::OP_N, m_F, m_P, m_T1) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T1, m_S, m_T2))
                return false;
            antisymKernel<<<grid1(nn), 256>>>(m_T2, m_T1, n);
            if (!gemm(qmhip::OP_T, qmhip::OP_N, m_X, m_T1, m_T2) || !gemm(qmhip::OP_N, qmhip::OP_N, m_T2, m_X, m_T1))
                return false;
            Es = m_T1;
        }
        std::vector<PairSpec> specs = { { m_P, nullptr, m_HF, nullptr }, { Es, nullptr, Es, nullptr } };
        if (m_xc) specs.push_back({ m_P, nullptr, m_V, nullptr });  // Kohn-Sham: Tr(P V_xc)
        std::vector<double> out;
        if (!reducePairs(specs, out, m_t_diis)) return false;
        e_elec = 0.5 * out[0];
        if (m_xc) e_elec = e_elec - 0.5 * out[2] + m_exc;  // QMEngine::scfEnergy
        err_norm = std::sqrt(out[1]);
        return true;
    }

    bool acceptDensity(double damping) override
    {
        const size_t nn = (size_t)m_n * m_n;
        dampKernel<<<grid1(nn), 256>>>(m_P, m_Pn, damping, nn);
        m_factor_ok = damping == 0.0 && m_nocc > 0;   // a damped density is not the product of the current orbitals
        return hipGetLastError() == hipSuccess;
    }

    bool downloadDensity(bool newest, double* P) const override
    {
        return hipMemcpy(P, newest ? m_Pn : m_P, (size_t)m_n * m_n * sizeof(double), hipMemcpyDeviceToHost)
            == hipSuccess;
    }

    bool downloadJK(double* J, double* K) const override
    {
        // J and K are symmetric: the device layout (column-major) equals the host row-major one
        const size_t bytes = (size_t)m_n * m_n * sizeof(double);
        return hipMemcpy(J, m_J, bytes, hipMemcpyDeviceToHost) == hipSuccess
            && hipMemcpy(K, m_K, bytes, hipMemcpyDeviceToHost) == hipSuccess;
    }

    bool downloadOrbitals(double* C, double* eps) const override
    {
        const int n = m_n;
        std::vector<double> Cc((size_t)n * n);
        if (hipMemcpy(Cc.data(), m_C, Cc.size() * sizeof(double), hipMemcpyDeviceToHost) != hipSuccess
            || hipMemcpy(eps, m_eps, (size_t)n * sizeof(double), hipMemcpyDeviceToHost) != hipSuccess)
            return false;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) C[(size_t)i * n + j] = Cc[(size_t)j * n + i];
        return true;
    }

    std::string stats() const override
    {
        char buf[320];
        std::snprintf(buf, sizeof buf,
                      "%d resident iterations: Fock (J/K) %.1f ms, DIIS %.1f ms, eigensolve (F'=X^T F X + syevd) %.1f ms, "
                      "C = X C' + density %.1f ms",
                      m_iters, m_t_fock, m_t_diis, m_t_eig, m_t_dens);
        if (m_xc) return std::string(buf) + ", Fock incl. " + std::to_string(m_nxc) + " device V_xc builds (" + m_xc->name() + ")";
        return buf;
    }

private:
    template <typename T>
    bool alloc(T** p, size_t count)
    {
        if (hipMalloc(p, count * sizeof(T)) != hipSuccess) { *p = nullptr; return false; }
        m_owned.push_back(*p);
        return true;
    }

    void release()
    {
        for (void* p : m_owned) (void)hipFree(p);
        m_owned.clear();
        (void)hipFree(m_histF); (void)hipFree(m_histP); (void)hipFree(m_histE);
        m_histF = m_histP = m_histE = nullptr;
    }

    /// C = op(A) op(B), n x n column-major.
    bool gemm(rocblas_operation ta, rocblas_operation tb, const double* A, const double* B, double* C)
    {
        const double one = 1.0, zero = 0.0;
        return qmhip::gemm(m_blas, ta, tb, m_n, m_n, m_n, &one, A, m_n, B, m_n, &zero, C, m_n)
            == rocblas_status_success;
    }

    void accumulate(double& bucket, int e0, int e1)
    {
        float ms = 0.0f;
        if (hipEventElapsedTime(&ms, m_ev[e0], m_ev[e1]) == hipSuccess) bucket += ms;
    }

    /// Deterministic two-stage reductions for every spec; synchronous download of the results
    /// (and of the syevd info word when info = true).
    bool reducePairs(const std::vector<PairSpec>& specs, std::vector<double>& out, double& bucket, bool info = false)
    {
        const int np = (int)specs.size();
        if (np == 0 || np > 1024) return false;
        const auto t0 = std::chrono::steady_clock::now();
        if (hipMemcpy(m_specs, specs.data(), np * sizeof(PairSpec), hipMemcpyHostToDevice) != hipSuccess) return false;
        const size_t nn = (size_t)m_n * m_n;
        pairDotStage1<<<dim3(kRedBlocks, np), kRedThreads>>>(m_specs, nn, m_partial);
        pairDotStage2<<<np, kRedThreads>>>(m_partial, kRedBlocks, m_out);
        if (hipGetLastError() != hipSuccess) return false;
        out.resize(np);
        if (hipMemcpy(out.data(), m_out, np * sizeof(double), hipMemcpyDeviceToHost) != hipSuccess) return false;
        if (info && hipMemcpy(&m_last_info, m_info, sizeof(int), hipMemcpyDeviceToHost) != hipSuccess) return false;
        bucket += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return true;
    }

    int m_n = 0, m_nocc = 0, m_nslots = 0, m_iters = 0, m_last_info = 0;
    bool m_factor_ok = false;   // m_P = 2 C_occ C_occ^T with the orbitals in m_C (V_xc orbital products)
    size_t m_work_bytes = 0;
    rocblas_handle m_blas = nullptr;  // rocBLAS and rocSOLVER (CUDA: cublasHandle_t + cusolverDnHandle_t)
    hipEvent_t m_ev[6] = {};
    std::vector<void*> m_owned;
    double *m_H = nullptr, *m_S = nullptr, *m_X = nullptr, *m_P = nullptr, *m_Pn = nullptr, *m_Pref = nullptr,
           *m_dP = nullptr, *m_J = nullptr, *m_K = nullptr, *m_dJ = nullptr, *m_dK = nullptr, *m_F = nullptr,
           *m_HF = nullptr, *m_Fuse = nullptr, *m_T1 = nullptr, *m_T2 = nullptr, *m_C = nullptr, *m_eps = nullptr,
           *m_partial = nullptr, *m_out = nullptr, *m_coef = nullptr;
    double* m_E = nullptr;            // rocsolver_dsyevd: off-diagonal of the tridiagonal form (n), no cuSOLVER counterpart
    unsigned char* m_work = nullptr;  // handle workspace in bytes (CUDA: cuSOLVER work array of m_lwork doubles)
    double *m_histF = nullptr, *m_histP = nullptr, *m_histE = nullptr;
    rocblas_int* m_info = nullptr;
    int* m_slots = nullptr;
    PairSpec* m_specs = nullptr;
    bool m_pending_diis = false;
    qmint::QMGpuXC* m_xc = nullptr;  // Kohn-Sham (not owned; QMEngine keeps it alive during the SCF)
    double m_kx = 1.0, m_exc = 0.0;
    double* m_V = nullptr;
    int m_nxc = 0;
    double m_t_fock = 0.0, m_t_diis = 0.0, m_t_eig = 0.0, m_t_dens = 0.0;
    std::string m_name = "rocm";
};

void setWhyScf(char* why, int whylen, const std::string& s)
{
    if (why && whylen > 0) std::snprintf(why, (size_t)whylen, "%s", s.c_str());
}

} // namespace

// Resident SCF state for n basis functions on `device` (QMGpuSCF*), or nullptr with a reason.
// Claude Generated (Nov 2026, QM ROCm WP3): mirror of curcuma_cuda_create_qm_scf_ks (same signature).
extern "C" void* curcuma_rocm_create_qm_scf_ks(int n, int device, char* why, int whylen)
{
    if (n <= 0) { setWhyScf(why, whylen, "empty basis"); return nullptr; }
    if (device >= 0 && hipSetDevice(device) != hipSuccess) { setWhyScf(why, whylen, "hipSetDevice failed"); return nullptr; }
    auto s = std::make_unique<QmGpuScfHip>();
    std::string err;
    if (!s->init(n, device, err)) {
        (void)hipGetLastError();
        setWhyScf(why, whylen, err);
        return nullptr;
    }
    return static_cast<qmint::QMGpuSCF*>(s.release());
}
