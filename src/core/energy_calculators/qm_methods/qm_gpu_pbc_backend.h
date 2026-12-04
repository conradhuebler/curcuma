/*
 * < Device seam of the periodic native QM engine (QM_PERIODIC GPU) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

#pragma once

// Claude Generated (Dec 2026, QM_PERIODIC GPU; docs/QM_PERIODIC_2026-11.md section GPU). Own header (pattern of
// qm_gpu_ri_backend.h): only cuda/qm_gpu_pbc.cu and qm_periodic.cpp see it. AI-generated, machine-tested on one
// RTX 5090 only.
//
// Reciprocal-space part of the periodic gradient (qmpbc::buildGradient, packed or dense) per home orbital shell a.
// Rows r = (i in a, j in a partner shell), m = nA nj (the rows of Ga in buildGradient). The device evaluates
//   Fp = Ga ra - dcv rn                                   (field on the pairs, GEMM)
//   rp(r, G) = sum_dist FT(dist)(G)                       (pair Fourier transforms, kernel)
//   gb6(b, d) = sum_G w_G Re( FT(dd_{r,d})(G) conj(Fp(r, G)) )  (derivative FTs of the pair block b, kernel)
//   R = Ga^T rp, SD = rp^T dcv                            (GEMM)
//   faux(P, k) = -sum_G w_G G_k (R_im ra_re - R_re ra_im)(P, G)      (aux phases)
//   fnuc(C, k) =  Z_C sum_G w_G G_k (SD_im n_re - SD_re n_im)(C, G)  (nuclear phases)
// i.e. the quantities the CPU shell loop accumulates (aux/nuclear phases and pair FT + contraction), and (nash > 0) the
// real-space 3-centre derivatives sum_c sum_Tk sum_(x, y) Gamma (dd_x | erfc | aux_y(Tk)) of every pair image. Every sum over G
// and over distributions runs in a fixed order (no atomics): the result does not depend on scheduling or threads.
// FP64; the two GEMMs optionally with the cuBLAS FP64 fixed-point emulation (FP64 accuracy, not bitwise).

#include <string>

namespace qmpbc {

/// One primitive distribution in Hermite form (coefficients h[hoff + c * nh(L) + k], component c, simplex entry k).
struct GpuPbcDist {
    double p = 0.0;
    double P[3] = { 0.0, 0.0, 0.0 };
    int L = 0;
    int nc = 0;
    long long hoff = 0;
};

/// One auxiliary shell (real-space part): centre, smallest exponent, cartesian offset, atom and its primitive
/// distributions aux_d[d0 .. d1) (one per primitive, coefficients in aux_h).
struct GpuPbcAuxShell {
    double x = 0.0, y = 0.0, z = 0.0, amin = 0.0;
    int L = 0, nc = 0, ao = 0, atom = 0, d0 = 0, d1 = 0;
};

/// One home-shell pair image (a, b + T) of the real-space part: midpoint M, half distance, smallest pair exponent,
/// partner block b (index into the job's b arrays) and its derivative distributions dd[dd0 .. dd1).
struct GpuPbcPairImage {
    double M[3] = { 0.0, 0.0, 0.0 };
    double half = 0.0, pmin = 0.0;
    int b = 0, dd0 = 0, dd1 = 0;
};

/// Per-gradient tables (passed with its sizeof). ra and rnA in the host layout of buildGradient (row-major, curcuma's
/// Matrix): column g = Re,
/// column ng + g = Im of reciprocal vector g.
struct GpuPbcRecipSetup {
    int nac = 0;                 ///< cartesian aux functions
    int ng = 0;                  ///< reciprocal vectors (half space)
    int natoms = 0;
    const double* ra = nullptr;  ///< nac x 2ng aux Fourier transforms
    const double* rn = nullptr;  ///< 2ng: sum_A Z_A e^{-iGR_A}
    const double* rnA = nullptr; ///< natoms x 2ng: e^{-iGR_A}
    const double* Z = nullptr;   ///< natoms core charges
    const double* Gv = nullptr;  ///< ng x 3 (row-major)
    const double* wt = nullptr;  ///< ng weights 2 * 4 pi / (V G^2) exp(-G^2 / 4 omega^2)
    int max_rows = 0;            ///< largest m of a job
    int max_l = 0;               ///< largest L of a (derivative) distribution
    int emulation = 0;           ///< 0 native FP64 GEMM, 1 cuBLAS FP64 emulation, 2 auto
    double max_device_mb = 0.0;  ///< > 0: assume at most this much free device memory (tests)
    // real-space 3-centre derivatives (erfc kernel over the aux images); nash = 0 = reciprocal part only
    int nash = 0;
    const GpuPbcAuxShell* aux = nullptr;
    int naux_d = 0;
    const GpuPbcDist* aux_d = nullptr;
    const double* aux_h = nullptr;
    long long aux_nh = 0;
    double cell[3] = { 0.0, 0.0, 0.0 };  ///< orthorhombic edges (Bohr)
    double omega = 0.0;                  ///< Ewald split (Bohr^-1)
    double lnp = 0.0;                    ///< ln(1 / precision): image reach sqrt((lnp + 8) / a) as on the CPU
};

/// One home shell. Inputs are read during run(); outputs written before it returns.
struct GpuPbcShellJob {
    int m = 0, nj = 0, nA = 0;
    const double* Ga = nullptr;  ///< m x nac, row-major
    const double* dcv = nullptr; ///< m: D(i, j) of the rows
    int nb = 0;                  ///< partner blocks b
    const int* b_row0 = nullptr; ///< nb: compact column of the first function of b (rows ca * nj + row0 + cb)
    const int* b_nB = nullptr;   ///< nb: cartesian functions of b
    const int* d_off = nullptr;  ///< nb + 1: distributions of b (all images) in d
    const int* dd_off = nullptr; ///< nb + 1: derivative distributions of b in dd
    int nd = 0, ndd = 0;
    const GpuPbcDist* d = nullptr;
    const GpuPbcDist* dd = nullptr;
    const double* h = nullptr;   ///< coefficient pool of d and dd
    long long nh = 0;
    double* gb6 = nullptr;       ///< out nb x 6: derivative contraction (0-2 centre A, 3-5 centre B)
    double* faux = nullptr;      ///< out nac x 3: aux phases
    double* fnuc = nullptr;      ///< out natoms x 3: nuclear phases
    // real-space part (only with GpuPbcRecipSetup::nash > 0)
    int nsp = 0;
    const GpuPbcPairImage* sp = nullptr;
    int ntask = 0;               ///< (pair image, aux shell) pairs with at least one aux image within reach
    const int* task = nullptr;   ///< ntask x 2: pair image index, aux shell index
    double* gtask = nullptr;     ///< out ntask x 6: sum over the aux images (0-2 centre A, 3-5 centre B; the aux
                                 ///< centre gets minus their sum, translational invariance)
};

/// Device object of one gradient. run() is serialised internally (callable from OpenMP threads); false with a reason
/// on a device error (the caller reports it, no partial results are used).
class QMGpuPbcRecip {
public:
    virtual ~QMGpuPbcRecip() = default;
    virtual std::string note() const = 0;  ///< arithmetic and chunking, for the log
    virtual bool run(const GpuPbcShellJob& job, std::string& why) = 0;
    virtual double deviceMs() const = 0;   ///< accumulated device-side wall of run() (serialised)
};

// ---------------------------------------------------------------------------------------------------------------------
// J and factorised exchange of the SCF (qmpbc::buildJKPacked / buildKFactorised, -qm.pbc_k_screen > 0) on the device
// (Claude Generated, Dec 2026):  jv = B^T (B w),  K = sum_Q (B^Q L)(B^Q L)^T
// with the stored columns of the packed tensor B (naux x ncol, row-major host array, column c = pair (col_i, col_j),
// i >= j) streamed in row chunks of nq aux functions per build (the tensor stays on the host; it is registered as pinned
// memory when possible). Per chunk: unpack to dense symmetric B^Q (stacked, (nq n) x n), X = [B^Q] L (one GEMM), and
// K += Y Y^T with Y = X read as an n x (nq r) matrix (one GEMM). The CPU skips shell blocks with max|B| max|L| < t; the
// device uses every stored column (the same L, truncated alike), so the two differ by that screening only.
struct GpuPbcExchangeSetup {
    int n = 0, naux = 0;
    long long ncol = 0;
    const int* col_i = nullptr;  ///< ncol: row function of the stored column (i >= j)
    const int* col_j = nullptr;
    const double* B = nullptr;   ///< naux x ncol row-major (host, must stay valid while the object lives)
    int emulation = 0;           ///< 0 native, 1 emulated GEMMs, 2 auto
    double max_device_mb = 0.0;
};

class QMGpuPbcExchange {
public:
    virtual ~QMGpuPbcExchange() = default;
    virtual std::string note() const = 0;
    /// One J/K build: jv (ncol) = B^T (B w) for the packed contraction weights w (ncol), and K (n x n, overwritten)
    /// = sum_Q (B^Q L)(B^Q L)^T for L (n x r, row-major host array); B streamed once.
    virtual bool build(const double* w, const double* L, int r, double* jv, double* K, std::string& why) = 0;
};

// ---------------------------------------------------------------------------------------------------------------------
// Fit of the packed tensor setup (qmpbc::buildSystemPacked, S2 batches) on the device (Claude Generated, Dec 2026):
//   B_batch = A_rec RP^T + fit J3 - g0 f0 s^T
// for a batch of active pair columns (RP: reciprocal pair transforms, J3: real-space aux integrals, s: overlaps).
// A_rec (nkept x 2ng) and fit (nkept x naux, L^-1 or the eigen fit) stay resident; the batch is uploaded, the result
// returned transposed (row q of B contiguous per batch) so the caller stores it by row segments.
struct GpuPbcFitSetup {
    int nkept = 0, naux = 0, ng2 = 0;  ///< fitted aux functions, active aux functions, 2 x reciprocal vectors
    const double* Arec = nullptr;      ///< nkept x ng2 row-major
    const double* fit = nullptr;       ///< nkept x naux row-major
    const double* f0 = nullptr;        ///< nkept: g0 f_0 (the G = 0 column of the fit, scaled)
    int max_cols = 0;                  ///< batch width (columns of RP and J3)
    int emulation = 0;
    double max_device_mb = 0.0;
};

class QMGpuPbcFit {
public:
    virtual ~QMGpuPbcFit() = default;
    virtual std::string note() const = 0;
    /// RP (ng2 x ld row-major), J3 (naux x ld row-major), s (ncol): the first ncol columns are used. Out: Bt (nkept x ncol
    /// row-major, i.e. column k of the batch contiguous per aux row q: Bt[q * ncol + k]). Thread-safe (serialised).
    virtual bool flush(const double* RP, const double* J3, int ld, const double* s, int ncol, double* Bt, std::string& why) = 0;
    virtual double deviceMs() const = 0;
};

// ---------------------------------------------------------------------------------------------------------------------
// Densities of the factorised periodic gradient (qmpbc::buildGradient, S1 branch) on the device (Claude Generated, Dec 2026):
//   g    = B w                                  (nkept; the caller forms c = fit^T g)
//   Cfit = fit^T B                              (naux x ncol, written to the caller's host array)
//   W_s^P = L_s^T C^P L_s,  Z^P = xs sum_s L_s W_s^P L_s^T   (C^P = row P of Cfit unpacked; Z^P packed into row P of Zk)
//   Wm(P, woff_s + i r_s + k) = sx W_s^P(i, k)
// One function call (entry curcuma_<backend>_qm_pbc_densities), B and Cfit streamed in chunks.
struct GpuPbcDensityJob {
    int n = 0, naux = 0, nkept = 0;
    long long ncol = 0;
    const int* col_i = nullptr;   ///< ncol: stored column -> (i, j), i >= j
    const int* col_j = nullptr;
    const double* B = nullptr;    ///< nkept x ncol row-major
    const double* fit = nullptr;  ///< nkept x naux row-major
    const double* w = nullptr;    ///< ncol contraction weights of D (packed: 2 off the diagonal)
    int nfac = 0;                 ///< 1 (closed shell) or 2 (alpha, beta)
    const double* L[2] = { nullptr, nullptr };  ///< n x r_s row-major Cholesky factors
    int r[2] = { 0, 0 };
    double xs = 1.0, sx = 1.0;
    double* g = nullptr;          ///< out nkept
    double* Cfit = nullptr;       ///< out naux x ncol row-major (host scratch of the caller)
    double* Zk = nullptr;         ///< out naux x ncol row-major
    double* Wm = nullptr;         ///< out naux x (r_0^2 + r_1^2) row-major
    int emulation = 0;
    double max_device_mb = 0.0;
};

} // namespace qmpbc
